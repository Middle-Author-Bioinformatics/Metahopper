#!/usr/bin/env python3
"""Build a self-contained interactive HTML report from one MetaHopper output directory.

    metahopper_report.py -i metahop_out -o report.html
    metahopper_report.py -i metahop_out --apply-split manual_bins.tsv

Point ``-i`` at a MetaHopper run directory. Everything the report needs is discovered
inside it; nothing has to be pre-summarised. Files that a given run did not produce are
simply omitted from the report, so contigs-only runs, ``--skip-reassembly`` runs, and
full two-pass runs all work.

Files read (all optional)
-------------------------
    binarena/binarena_input.tsv        or final/binarena/binarena_input.tsv
    classification/contig_classification.tsv   or final/classification/...
    classification/bin_refinement.tsv          or final/classification/...
    bins/<rank>/summary.tsv                    or final/bins/<rank>/summary.tsv
    bins/<rank>/bin_membership.tsv             or final/bins/<rank>/...
    bins/<rank>/reassembly_summary.tsv
    final/assembly/contig_provenance.tsv

The BinaRena tab is an interactive canvas scatter. Choose any two numeric columns as
axes (GC, coverage, and every k-mer PCA/t-SNE/UMAP axis) and colour by bin, taxonomy
or source. Size markers by length, GC, coverage or coding density; then lasso contigs and assign the selection to a named sub-bin.

    Axis scaling   Each axis has an independent scale: cube root, square root, linear,
                   square, cube, or log10. Powers are applied as sign(v)*|v|^p so that
                   ordination axes, which straddle zero, transform symmetrically rather
                   than folding. log10 keeps only positive values and reports how many
                   points it hid. Tick labels always read in the column's original
                   units; only the positions are transformed.

    Search         Substring match over the contig name and every categorical column.
                   Comma-separated terms are OR'd ("Wolbachia, Symbiopectobacterium")
                   and a leading '-' excludes ("-Unclassified"). It filters rather than
                   highlights, so a lasso only ever picks up what is currently visible.

Sub-bins can be exported two ways. "Download manual_bins.tsv" writes the assignment
table, which this same script turns back into FASTA on the server:

    metahopper_report.py -i metahop_out --apply-split manual_bins.tsv

Or select the run's contig FASTA in the report and "Write FASTA per sub-bin" produces
the sequences directly in the browser -- one .fasta for a single sub-bin, a .zip for
several. The file is read locally with the File API in 8 MB chunks and never uploaded,
so a multi-GB assembly streams without being held in memory. Sequences are deliberately
not embedded in the HTML, which is what keeps the report small. Record names are matched
on the first whitespace-delimited token, so MEGAHIT- and Unicycler-decorated headers work
unchanged; note that a final/ run renames contigs, so it needs
final/assembly/consolidated_contigs.fasta. Gzipped FASTA cannot be read in the browser --
use --apply-split for that.

Only the Python standard library is used, and the HTML has no external dependencies, so
the report works offline and on an air-gapped cluster.
"""

from __future__ import annotations

# Allow direct execution from any working directory.
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))

import argparse
import csv
import gzip
import html
import json
import math
import re
import sys
import hashlib
from urllib.parse import quote
from helper_script.metahopper_graph import build_catalog, VIEWER_HTML, VIEWER_JS
from helper_script._internal.metahopper_annotation_view import bin_button, collect_features, render_browser
from helper_script._internal.metahopper_report_figures import DOWNLOAD_LAYOUT_CSS, render_bin_figures, json_script, assembly_context
from helper_script._internal.metahopper_report_controls import CONTROL_CSS, CONTROL_JS
from helper_script._internal.metahopper_run_info import run_files
from helper_script._internal.metahopper_report_theme import THEME_CSS, THEME_SCRIPT
from helper_script._internal.metahopper_taxonomy import is_unbinned, taxonomy_summary, assembly_partition
from helper_script._internal.metahopper_pathway_view import collect_pathways, render_pathways, render_annotation_sections
from datetime import datetime
from pathlib import Path

RANK_ORDER = {
    "domain": 0, "superkingdom": 1, "kingdom": 2, "phylum": 3,
    "class": 4, "order": 5, "family": 6, "genus": 7, "species": 8,
}

# Columns treated as categorical (colour/filter) rather than numeric (axes), regardless
# of whether their values happen to parse as numbers.
FORCED_CATEGORICAL = {
    "bin", "triage", "refinement_status", "gc_outlier", "coverage_outlier",
    "joint_outlier", "retained", "source_type", "source_bin",
}

PREFERRED_X = ["4PC1", "5PC1", "6PC1", "GC", "4tsne1", "4UM1", "length"]
PREFERRED_Y = ["4PC2", "5PC2", "6PC2", "coverage", "4tsne2", "4UM2", "GC"]


# ------------------------------------------------------------------ small helpers

def rank_key(rank: str):
    return (RANK_ORDER.get(rank.lower(), 99), rank.lower())


def read_tsv(path: Path):
    """Read a TSV into a list of dicts, tolerating the trailing \\r our writers emit."""
    if not path or not path.is_file():
        return []
    with open(path, newline="") as fh:
        rows = []
        for row in csv.DictReader(fh, delimiter="\t"):
            rows.append({
                (k.strip() if k else k): (v.strip() if isinstance(v, str) else v)
                for k, v in row.items()
            })
        return rows


def to_float(value):
    if value is None:
        return None
    text = str(value).strip()
    if text == "" or text.upper() in ("NA", "NAN", "NONE", "-"):
        return None
    try:
        result = float(text)
    except ValueError:
        return None
    if result != result or result in (float("inf"), float("-inf")):
        return None
    return result


def open_fasta(path: Path):
    return gzip.open(path, "rt") if str(path).lower().endswith(".gz") else open(path)


def iter_fasta(path: Path):
    name, chunks = None, []
    with open_fasta(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            elif name is not None:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def human_bp(value):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return "NA"
    for unit, size in (("Gb", 1e9), ("Mb", 1e6), ("kb", 1e3)):
        if abs(value) >= size:
            return f"{value / size:.2f} {unit}"
    return f"{value:.0f} bp"


# ------------------------------------------------------------------ discovery

class RunLayout:
    """Locate the files a MetaHopper run produced, preferring final/ when present."""

    def __init__(self, root: Path, prefer: str = "auto"):
        self.root = root.resolve()
        self.has_final = (self.root / "final" / "bins").is_dir()
        self.has_reassembly = (self.root / "reassembly").is_dir()
        if prefer == "final" and not self.has_final:
            raise SystemExit(
                f"--bin-set final was requested but {self.root/'final'/'bins'} does not "
                "exist. Use --bin-set preliminary for preliminary outputs."
            )
        self.stage = "final" if (prefer == "auto" and self.has_final) or prefer == "final" \
            else "preliminary"
        base = self.root / "final" if self.stage == "final" else self.root
        self.base = base
        self.bins_dir = base / "bins"
        self.binarena = self._first(base / "binarena" / "binarena_input.tsv")
        self.classification = self._first(
            base / "classification" / "contig_classification.tsv")
        self.refinement = self._first(base / "classification" / "bin_refinement.tsv")
        self.provenance = self._first(self.root / "final" / "assembly" / "contig_provenance.tsv")
        self.consolidated = self._first(
            self.root / "final" / "assembly" / "consolidated_contigs.fasta") or self._first(
            self.root / "final" / "assembly" / "contigs.fasta")
        self.megahit = self._first(self.root / "megahit" / "final.contigs.fa")

    @staticmethod
    def _first(path: Path):
        return path if path.is_file() else None

    def ranks(self):
        if not self.bins_dir.is_dir():
            return []
        return sorted(
            (p.name for p in self.bins_dir.iterdir() if p.is_dir()), key=rank_key,
        )

    def default_contigs(self):
        if self.stage == 'final':
            return self.consolidated or self.megahit
        return self._first(self.root / 'assembly' / 'preliminary_contigs.fasta') or self.megahit

    def bin_fasta_partition(self):
        """One rank's bin FASTAs, which together contain every binned contig once.

        Used as a contig source for --apply-split when neither a consolidated assembly
        nor a MEGAHIT assembly is present, i.e. when contigs were supplied with -i from
        somewhere outside the run directory.
        """
        for rank in self.ranks():
            fastas = sorted((self.bins_dir / rank).glob("*.fasta"))
            if fastas:
                return fastas
        return []


# ------------------------------------------------------------------ bin metrics

def fasta_stats(path: Path):
    lengths, gc = [], 0
    for _name, seq in iter_fasta(path):
        seq = seq.upper()
        lengths.append(len(seq))
        gc += seq.count("G") + seq.count("C")
    lengths.sort(reverse=True)
    total = sum(lengths)
    n50 = l50 = 0
    cumulative = 0
    for i, length in enumerate(lengths, 1):
        cumulative += length
        if cumulative >= total / 2:
            n50, l50 = length, i
            break
    return {
        "num_contigs": len(lengths),
        "total_length_bp": total,
        "largest_contig_bp": lengths[0] if lengths else 0,
        "N50": n50, "L50": l50,
        "GC_percent": round(100.0 * gc / total, 2) if total else 0.0,
    }


def collect_bins(layout: RunLayout, compute_missing: bool):
    """Per-bin rows, from summary.tsv where available and the FASTA otherwise."""
    rows = []
    raw_checkm = {r.get('Bin Id') or r.get('bin') or r.get('Bin'): r for r in read_tsv(layout.base / 'checkm.tsv')}
    name_counts = {}
    for rank in layout.ranks():
        for path in (layout.bins_dir / rank).glob('*.fasta'):
            name_counts[path.stem] = name_counts.get(path.stem, 0) + 1
    provenance = {r.get('final_contig'): r for r in read_tsv(layout.provenance)} if layout.stage == 'final' else {}
    for rank in layout.ranks():
        rank_dir = layout.bins_dir / rank
        summary = {r.get("bin"): r for r in read_tsv(rank_dir / "summary.tsv")}
        preliminary = {r.get('bin'): r for r in read_tsv(layout.root / 'bins' / rank / 'summary.tsv')}
        reassembly = {r.get("bin"): r for r in read_tsv(layout.root / "bins" / rank / "reassembly_summary.tsv")}
        membership = {}
        for row in read_tsv(rank_dir / 'bin_membership.tsv'):
            membership.setdefault(row.get('bin'), []).append(row.get('contig'))
        for fasta in sorted(rank_dir.glob("*.fasta")):
            name = fasta.stem
            record = {
                "rank": rank, "bin": name,
                "unclassified": is_unbinned(name),
                "stage": layout.stage,
                "fasta_asset": fasta.relative_to(layout.root).as_posix(),
            }
            src = summary.get(name)
            if src:
                for field in ("num_contigs", "total_length_bp", "largest_contig_bp",
                              "N50", "L50", "GC_percent", "completeness_percent",
                              "contamination_percent", "strain_heterogeneity_percent"):
                    record[field] = to_float(src.get(field))
                record["marker_lineage"] = src.get("marker_lineage") or "NA"
            if record.get("total_length_bp") in (None, 0) and compute_missing:
                record.update(fasta_stats(fasta))
            record.setdefault("completeness_percent", None)
            record.setdefault("contamination_percent", None)
            quality = raw_checkm.get(rank + '__' + name) or (raw_checkm.get(name) if name_counts.get(name) == 1 else None)
            if quality:
                for field, key in [('completeness_percent', 'Completeness'), ('contamination_percent', 'Contamination'),
                                   ('strain_heterogeneity_percent', 'Strain heterogeneity')]:
                    if record.get(field) is None:
                        record[field] = to_float(quality.get(key, quality.get(field)))
                if record.get('marker_lineage') in (None, '', 'NA'):
                    record['marker_lineage'] = quality.get('Marker lineage') or quality.get('marker_lineage') or 'NA'
            reas = reassembly.get(name)
            if reas:
                record["reassembly_outcome"] = reas.get("outcome") or "NA"
                record["recovered_fraction"] = to_float(reas.get("recovered_fraction"))
                record["contigs_before"] = to_float(reas.get("contigs_before"))
                record["total_length_before_bp"] = to_float(reas.get("total_length_before_bp"))
                record["N50_before"] = to_float(reas.get("N50_before"))
            before = preliminary.get(name, {})
            for target, field in [('contigs_before','num_contigs'), ('total_length_before_bp','total_length_bp'), ('N50_before','N50')]:
                if record.get(target) is None:
                    record[target] = to_float(before.get(field))
            members = membership.get(name, [])
            if provenance and members and all(cid in provenance for cid in members):
                record['reassembled_contigs'] = sum(provenance[cid].get('source_type') == 'reassembled' for cid in members)
                record['original_contigs'] = len(members) - record['reassembled_contigs']
            total = record.get("total_length_bp") or 0
            contigs = record.get("num_contigs") or 0
            record["contigs_per_Mbp"] = round(contigs / (total / 1e6), 2) if total else 0.0
            rows.append(record)
    rows.sort(key=lambda r: (rank_key(r["rank"]), r["unclassified"],
                             -(r.get("total_length_bp") or 0)))
    return rows


def rank_totals(bin_rows):
    grouped = {}
    for row in bin_rows:
        grouped.setdefault(row["rank"], []).append(row)
    out = []
    for rank in sorted(grouped, key=rank_key):
        rows = grouped[rank]
        classified = [r for r in rows if not r["unclassified"]]
        total_bp = sum(r.get("total_length_bp") or 0 for r in rows)
        cls_bp = sum(r.get("total_length_bp") or 0 for r in classified)
        out.append({
            "rank": rank,
            "num_bins": len(rows),
            "num_classified_bins": len(classified),
            "total_bp": total_bp,
            "classified_bp": cls_bp,
            "unclassified_bp": total_bp - cls_bp,
            "classified_fraction": round(cls_bp / total_bp, 4) if total_bp else 0.0,
            "total_contigs": sum(r.get("num_contigs") or 0 for r in rows),
            "largest_bin": classified[0]["bin"] if classified else "NA",
            "largest_bin_bp": classified[0].get("total_length_bp") if classified else 0,
        })
    return out


# ------------------------------------------------------------------ scatter dataset

def build_scatter(layout: RunLayout, min_length: int, max_points: int,
                  require_coords: bool):
    """Columnar dataset for the BinaRena tab.

    Categorical columns are dictionary-encoded and numeric columns are emitted as plain
    arrays, which keeps the embedded JSON an order of magnitude smaller than a list of
    per-contig objects. Contigs are prioritised by length so that trimming to
    ``max_points`` keeps the sequence that matters.
    """
    if not layout.binarena:
        return None
    rows = read_tsv(layout.binarena)
    if not rows:
        return None

    header = list(rows[0].keys())
    id_col = header[0]
    coord_cols = [c for c in header if any(
        c.endswith(suffix) for suffix in ("PC1", "PC2", "tsne1", "tsne2", "UM1", "UM2"))]

    kept = []
    n_total = len(rows)
    for row in rows:
        length = to_float(row.get("length")) or 0
        if length < min_length:
            continue
        if require_coords and coord_cols and not any(
                to_float(row.get(c)) is not None for c in coord_cols):
            continue
        kept.append((length, row))
    n_eligible = len(kept)
    kept.sort(key=lambda item: -item[0])
    trimmed = n_eligible > max_points
    kept = kept[:max_points]
    rows = [row for _length, row in kept]

    numeric, categorical = {}, {}
    for col in header:
        if col == id_col:
            continue
        values = [row.get(col) for row in rows]
        is_taxon_label = col.startswith("taxon_") and col != "taxon_support"
        if col in FORCED_CATEGORICAL or is_taxon_label:
            categorical[col] = values
            continue
        floats = [to_float(v) for v in values]
        if sum(1 for f in floats if f is not None) >= max(1, 0.5 * len(floats)):
            numeric[col] = floats
        else:
            categorical[col] = values

    cat_encoded = {}
    for col, values in categorical.items():
        levels, codes = [], []
        index = {}
        for value in values:
            value = value if value not in (None, "") else "NA"
            if value not in index:
                index[value] = len(levels)
                levels.append(value)
            codes.append(index[value])
        cat_encoded[col] = {"levels": levels, "codes": codes}

    numeric_names = sorted(numeric)
    def pick(preferred, fallback_index):
        for name in preferred:
            if name in numeric:
                return name
        return numeric_names[min(fallback_index, len(numeric_names) - 1)] \
            if numeric_names else None

    return {
        "ids": [row.get(id_col, "") for row in rows],
        "numeric": numeric,
        "categorical": cat_encoded,
        "numericNames": numeric_names,
        "categoricalNames": sorted(cat_encoded),
        "defaultX": pick(PREFERRED_X, 0),
        "defaultY": pick(PREFERRED_Y, 1),
        "defaultColor": "bin" if "bin" in cat_encoded else (
            sorted(cat_encoded)[0] if cat_encoded else None),
        "nTotal": n_total,
        "nEligible": n_eligible,
        "nShown": len(rows),
        "trimmed": trimmed,
        "minLength": min_length,
        "source": str(layout.binarena),
        "fastaHint": fasta_hint(layout),
    }


def fasta_hint(layout: RunLayout) -> str:
    """The contig FASTA whose record names match the BinaRena table's IDs.

    A final/ run renames every contig to MH_<origin>_<bin>_<n>, so only the consolidated
    assembly matches; a preliminary run's IDs are the assembler's own names.
    """
    default = layout.default_contigs()
    if default:
        return str(default)
    partition = layout.bin_fasta_partition()
    if partition:
        return f"the bin FASTAs under {layout.bins_dir} (select them all)"
    return ""


# ------------------------------------------------------------------ split application

def apply_split(layout: RunLayout, split_tsv: Path, contigs: Path, outdir: Path):
    rows = read_tsv(split_tsv)
    if not rows:
        raise SystemExit(f"No rows found in {split_tsv}")
    key = "contig" if "contig" in rows[0] else list(rows[0].keys())[0]
    label_key = None
    for candidate in ("manual_bin", "sub_bin", "label", "bin"):
        if candidate in rows[0]:
            label_key = candidate
            break
    if label_key is None:
        raise SystemExit(
            f"{split_tsv} needs a 'manual_bin' column (found: {list(rows[0])})")

    wanted = {}
    for row in rows:
        contig = (row.get(key) or "").strip()
        label = (row.get(label_key) or "").strip()
        if contig and label:
            wanted[contig] = label
    if not wanted:
        raise SystemExit(f"{split_tsv} contained no usable contig/label pairs")

    sources = []
    if contigs is not None:
        if not Path(contigs).is_file():
            raise SystemExit(f"--contigs not found: {contigs}")
        sources = [Path(contigs)]
    else:
        default = layout.default_contigs()
        if default:
            sources = [default]
        else:
            # No assembly FASTA inside the run directory (contigs were supplied with -i
            # from elsewhere). One rank's bin FASTAs partition every binned contig.
            sources = layout.bin_fasta_partition()
            if sources:
                print(f"No assembly FASTA in the run directory; reading contigs from "
                      f"{len(sources)} bin FASTA(s) under {layout.bins_dir}.",
                      file=sys.stderr)
    if not sources:
        raise SystemExit(
            "Could not find any contig source. Pass --contigs explicitly; expected "
            "final/assembly/consolidated_contigs.fasta, megahit/final.contigs.fa, or "
            "bin FASTAs under bins/<rank>/."
        )

    outdir.mkdir(parents=True, exist_ok=True)
    handles, counts, lengths = {}, {}, {}
    found = 0
    seen = set()
    for source in sources:
        for name, seq in iter_fasta(Path(source)):
            label = wanted.get(name)
            if label is None or name in seen:
                continue
            seen.add(name)
            found += 1
            safe = "".join(c if (c.isalnum() or c in "._-") else "_" for c in label)
            if safe not in handles:
                handles[safe] = open(outdir / f"{safe}.fasta", "w")
                counts[safe] = 0
                lengths[safe] = 0
            handles[safe].write(f">{name}\n")
            for i in range(0, len(seq), 70):
                handles[safe].write(seq[i:i + 70] + "\n")
            counts[safe] += 1
            lengths[safe] += len(seq)
    for handle in handles.values():
        handle.close()

    print(f"Source contigs : {', '.join(str(x) for x in sources[:3])}"
          + (f" (+{len(sources)-3} more)" if len(sources) > 3 else ""),
          file=sys.stderr)
    print(f"Assignments    : {len(wanted)} contig(s) in {split_tsv}", file=sys.stderr)
    print(f"Matched        : {found}", file=sys.stderr)
    missing = len(wanted) - found
    if missing:
        print(
            f"WARNING        : {missing} assigned contig(s) were not found in the FASTA. "
            "If the report was built from final/, split against "
            "final/assembly/consolidated_contigs.fasta, whose records are renamed "
            "MH_<type>_<bin>_<n>.",
            file=sys.stderr,
        )
    for safe in sorted(handles):
        print(f"  {outdir/(safe + '.fasta')}: {counts[safe]} contigs, "
              f"{lengths[safe]} bp", file=sys.stderr)
    return 0


# ------------------------------------------------------------------ HTML template

HTML = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title>
<style>
:root{--bg:#f5f7f8;--card:#fff;--ink:#16222b;--mut:#63757f;--line:#dae3e7;
--acc:#136b78;--accs:#e2f0f2;--warn:#b4453a;--ok:#2f7a44;}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);line-height:1.45;
font-family:Inter,ui-sans-serif,system-ui,-apple-system,"Segoe UI",sans-serif}
.wrap{max-width:1500px;margin:0 auto;padding:22px}
h1{margin:0;font-size:1.6rem;font-weight:660}
h2{margin:0 0 12px;font-size:1rem;font-weight:660}
.sub{color:var(--mut);margin:6px 0 0;font-size:.92rem}
.card{background:var(--card);border:1px solid var(--line);border-radius:11px;padding:16px;margin-bottom:16px}
.tabs{display:flex;gap:6px;margin:18px 0 14px;flex-wrap:wrap}
.tab{padding:8px 15px;border:1px solid var(--line);border-radius:8px;background:var(--card);
cursor:pointer;font-size:.92rem;font-weight:560;color:var(--mut)}
.tab.on{background:var(--acc);border-color:var(--acc);color:#fff}
.pane{display:none}.pane.on{display:block}
table{border-collapse:collapse;width:100%;font-size:.86rem}
th,td{padding:6px 9px;border-bottom:1px solid var(--line);text-align:right;white-space:nowrap}
th:first-child,td:first-child,th.l,td.l{text-align:left}
th{background:var(--accs);font-weight:620;cursor:pointer;position:sticky;top:0}
tbody tr:hover{background:#f0f6f7}
.scroll{max-height:62vh;overflow:auto;border:1px solid var(--line);border-radius:8px}
.stats{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:12px;margin-bottom:16px}
.stat{background:var(--card);border:1px solid var(--line);border-radius:11px;padding:13px}
.stat .k{color:var(--mut);font-size:.78rem;text-transform:uppercase;letter-spacing:.05em}
.stat .v{font-size:1.3rem;font-weight:660;margin-top:3px}
label{display:block;font-size:.78rem;color:var(--mut);margin-bottom:3px;font-weight:560}
select,input,button{font:inherit;padding:6px 8px;border:1px solid var(--line);
border-radius:7px;background:var(--card);color:var(--ink);width:100%}
button{cursor:pointer;font-weight:580;width:auto}
button.p{background:var(--acc);border-color:var(--acc);color:#fff}
button.d{background:#fff;border-color:var(--warn);color:var(--warn)}
button:disabled{opacity:.45;cursor:not-allowed}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:11px}
.row{display:flex;gap:9px;align-items:flex-end;flex-wrap:wrap}
.plotwrap{display:grid;grid-template-columns:1fr 310px;gap:15px}
@media(max-width:1100px){.plotwrap{grid-template-columns:1fr}}
canvas{border:1px solid var(--line);border-radius:8px;background:#fff;cursor:crosshair;
display:block;width:100%;height:520px;touch-action:none}
.legend{display:flex;flex-wrap:wrap;gap:5px 12px;margin-top:9px;font-size:.78rem;color:var(--mut)}
.legend{max-height:220px;overflow:auto}.legend button{font-size:.78rem;padding:2px 6px}
.legend i{width:9px;height:9px;border-radius:50%;display:inline-block;margin-right:4px}
.note{color:var(--mut);font-size:.84rem}
.warn{color:var(--warn);font-weight:560}
.pill{display:inline-block;padding:1px 7px;border-radius:9px;font-size:.75rem;font-weight:600}
.pill.ok{background:#e4f2e8;color:var(--ok)}.pill.no{background:#fbeceb;color:var(--warn)}
.sb{display:flex;align-items:center;gap:7px;padding:6px 0;border-bottom:1px solid var(--line);font-size:.85rem}
.sb i{width:11px;height:11px;border-radius:3px;flex:0 0 auto}
.sb span{flex:1;overflow:hidden;text-overflow:ellipsis}
code{background:var(--accs);padding:1px 5px;border-radius:4px;font-size:.85em}
.tip{position:fixed;pointer-events:none;background:#16222b;color:#fff;padding:7px 10px;
border-radius:7px;font-size:.78rem;display:none;z-index:9999;max-width:380px;max-height:70vh;overflow:auto;line-height:1.4}
dialog.graph-dialog{width:min(1200px,96vw);max-height:94vh;border:1px solid var(--line);border-radius:12px;padding:18px;color:var(--ink)}
dialog.graph-dialog::backdrop{background:rgba(15,23,42,.45)}
.graph-stage{height:540px;border:1px solid var(--line);border-radius:8px;background:#fff;overflow:hidden;margin:12px 0;touch-action:none}
.graph-stage svg{width:100%;height:100%;display:block;cursor:grab}
.graph-stage svg:active{cursor:grabbing}.graph-detail{white-space:pre-wrap;overflow-wrap:anywhere}
.graph-stage .graph-node{cursor:pointer}
.graph-stage .graph-node:focus{outline:none}
.graph-stage .graph-node:focus rect:first-child{stroke:#E8873A;stroke-width:3}
.graph-tooltip{white-space:pre-wrap;overflow-wrap:anywhere}
#scatter-zoom[aria-pressed="true"]{background:var(--acc);color:#fff}
__DOWNLOAD_LAYOUT_CSS__
__THEME_CSS__
__CONTROL_CSS__
</style><script>__THEME_SCRIPT__</script></head><body><div class="wrap">
<header><h1>__TITLE__</h1>
<p class="sub">__SUBTITLE__</p></header>
<div class="tabs" id="tabs"></div>
<div id="pane-bins" class="pane on">__BINS__</div>
<div id="pane-binarena" class="pane">__BINARENA__</div>
<div id="pane-annotation" class="pane">__ANNOTATION__</div>
</div>
<div class="tip" id="tip"></div>
__GRAPH_UI__
<script>
var DATA = __DATA__;
/* ---------------- tabs ---------------- */
(function(){
  var names = __TABS__;
  var host = document.getElementById('tabs');
  names.forEach(function(n, i){
    var b = document.createElement('button');
    b.className = 'tab' + (i === 0 ? ' on' : '');
    b.textContent = n.label; b.dataset.id = n.id;
    b.onclick = function(){
      Array.prototype.forEach.call(document.querySelectorAll('.tab'), function(t){
        t.classList.toggle('on', t === b); });
      Array.prototype.forEach.call(document.querySelectorAll('.pane'), function(p){
        p.classList.toggle('on', p.id === 'pane-' + n.id); });
      if (n.id === 'binarena' && window.__draw) window.__draw();
    };
    host.appendChild(b);
  });
})();
/* ---------------- sortable tables ---------------- */
Array.prototype.forEach.call(document.querySelectorAll('table.sortable'), function(tb){
  Array.prototype.forEach.call(tb.querySelectorAll('th'), function(th, idx){
    var dir = 1;
    th.onclick = function(){
      var body = tb.tBodies[0];
      var rows = Array.prototype.slice.call(body.rows);
      rows.sort(function(a, b){
        var x = a.cells[idx].dataset.v, y = b.cells[idx].dataset.v;
        var nx = parseFloat(x), ny = parseFloat(y);
        if (!isNaN(nx) && !isNaN(ny)) return (nx - ny) * dir;
        return String(x || '').localeCompare(String(y || '')) * dir;
      });
      dir = -dir;
      rows.forEach(function(r){ body.appendChild(r); });
    };
  });
});
/* ---------------- bins tab rank filter and taxonomic-name search ---------------- */
(function(){
  var sel = document.getElementById('rank-filter');
  if (!sel) return;
  var search = document.getElementById('bin-search');
  var clear = document.getElementById('bin-search-clear');
  var status = document.getElementById('bin-search-status');
  var empty = document.getElementById('bin-search-empty');
  function normalise(value){
    return String(value || '').toLowerCase().replace(/[_\s]+/g, ' ').trim();
  }
  function apply(){
    var query = normalise(search.value), count = 0, ranks = new Set();
    clear.disabled = search.value.length === 0;
    Array.prototype.forEach.call(document.querySelectorAll('#bin-table tbody tr'), function(tr){
      var show = tr.dataset.rank === sel.value && (!query || normalise(tr.dataset.binName).indexOf(query) !== -1);
      tr.style.display = show ? '' : 'none';
      if (show){ count++; ranks.add(tr.dataset.rank); }
    });
    status.textContent = query
      ? count + ' matching bin' + (count === 1 ? '' : 's') + ' at the ' + sel.value + ' rank.'
      : count + ' bin' + (count === 1 ? '' : 's') + ' at the ' + sel.value + ' rank.';
    empty.hidden = count !== 0;
    empty.textContent = query ? 'No bins match this taxonomic name. Try a shorter name.' : 'No bins are available at this rank.';
    document.dispatchEvent(new CustomEvent('metahopper:bins-filter'));
  }
  sel.onchange = apply;
  search.addEventListener('input', apply);
  search.addEventListener('search', apply);
  search.addEventListener('keydown', function(event){
    if (event.key === 'Escape'){ search.value = ''; apply(); }
  });
  clear.onclick = function(){
    search.value = ''; apply(); search.focus();
  };
  apply();
})();
/* ---------------- BinaRena scatter ---------------- */
(function(){
  if (!DATA.scatter) return;
  var S = DATA.scatter, N = S.ids.length;
  var cv = document.getElementById('cv'), ctx = cv.getContext('2d');
  var tip = document.getElementById('tip');
  var plotWidth = 1, plotHeight = 520;
  function cloudManifest(){
    var element=document.getElementById('metahopper-portable-assets')||document.getElementById('metahopper-assets');
    try{return element?JSON.parse(element.textContent):null;}catch(error){return null;}
  }
  var assets=cloudManifest();
  function hasCloudAsset(path){assets=cloudManifest()||assets;return !!(assets&&assets.files&&assets.files[path]&&(typeof window.metahopperPortableLoadAsset==='function'||typeof window.metahopperLoadAsset==='function'));}
  function cloudAsset(path){
    if(!hasCloudAsset(path))return Promise.reject(Error('This asset has not been published for this sample.'));
    return typeof window.metahopperPortableLoadAsset==='function'?window.metahopperPortableLoadAsset(path):window.metahopperLoadAsset(path);
  }
  var cloudFasta=assets&&assets.fasta?assets.fasta:(DATA.assemblyGraphs&&DATA.assemblyGraphs.stage==='preliminary'?'megahit/final.contigs.fa':'final/assembly/consolidated_contigs.fasta');

  // One label -> one opaque colour, shared by dots, swatches and graph nodes.
  // Normalising underscores also keeps bin filenames and taxonomy labels aligned.
  var colourMap = Object.create(null), usedHues = Object.create(null), legendExpanded = false;
  function colourKey(label){ return String(label).replace(/_/g, ' ').trim().toLowerCase(); }
  function hashLabel(label){
    var h=2166136261; for(var i=0;i<label.length;i++){h^=label.charCodeAt(i);h=Math.imul(h,16777619);}
    return h>>>0;
  }
  function hueHex(h){
    var s=.64,l=.43,c=(1-Math.abs(2*l-1))*s,x=c*(1-Math.abs((h/60)%2-1)),m=l-c/2;
    var v=h<60?[c,x,0]:h<120?[x,c,0]:h<180?[0,c,x]:h<240?[0,x,c]:h<300?[x,0,c]:[c,0,x];
    return '#'+v.map(function(n){return Math.round((n+m)*255).toString(16).padStart(2,'0');}).join('');
  }
  function colourFor(label){
    var key=colourKey(label);
    if(['unclassified','na','not evaluated','unassigned',''].indexOf(key)>=0)return '#94a3b8';
    if(colourMap[key])return colourMap[key];
    var hue=hashLabel(key)%36000,hex=hueHex(hue/100),tries=0;
    while(usedHues[hex] && usedHues[hex]!==key && tries++<36000){hue=(hue+13751)%36000;hex=hueHex(hue/100);}
    usedHues[hex]=key;colourMap[key]=hex;return hex;
  }
  var allLabels=[];
  S.categoricalNames.forEach(function(field){allLabels=allLabels.concat(S.categorical[field].levels);});
  Array.from(new Set(allLabels.map(colourKey))).sort().forEach(colourFor);
  function escapeText(value){return String(value).replace(/[&<>"']/g,function(c){return {'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c];});}
  function pointColour(index){var cat=catOf(el('c').value);return cat?colourFor(cat.levels[cat.codes[index]]):'#2e75b6';}

  var sub = Object.create(null), order = [], selected = new Set(), lasso = null, view = [], manualCategoryCache = null;
  var IDX = Object.create(null);
  for (var _i = 0; _i < N; _i++) IDX[S.ids[_i]] = _i;   // O(1) id -> row lookup
  var el = function(id){ return document.getElementById(id); };

  function opts(sel, list, cur){
    sel.innerHTML = '';
    list.forEach(function(n){
      var o = document.createElement('option'); o.value = n; o.textContent = n;
      if (n === cur) o.selected = true; sel.appendChild(o);
    });
  }
  // BinaRena-style axis scaling: signed powers from a cube root up to a cube, plus log.
  // Powers are applied as sign(v)*|v|^p so that ordination axes, which are centred on
  // zero and half negative, transform symmetrically instead of collapsing.
  var SCALES = [['cbrt', 'cube root', 1 / 3, 'cube root'],
                ['sqrt', 'square root', 0.5, 'sqrt'],
                ['lin', 'linear', 1, ''],
                ['sq', 'square', 2, 'squared'],
                ['cube', 'cube', 3, 'cubed'],
                ['log', 'log10 (positive only)', 0, 'log10']];
  function scaleOf(id){
    var v = el(id).value;
    for (var k = 0; k < SCALES.length; k++) if (SCALES[k][0] === v) return SCALES[k];
    return SCALES[2];
  }
  function tf(v, sc){
    if (v === null) return null;
    if (sc[0] === 'log') return v > 0 ? Math.log(v) / Math.LN10 : null;
    if (sc[2] === 1) return v;
    return (v < 0 ? -1 : 1) * Math.pow(Math.abs(v), sc[2]);
  }
  function inv(t, sc){
    if (sc[0] === 'log') return Math.pow(10, t);
    if (sc[2] === 1) return t;
    return (t < 0 ? -1 : 1) * Math.pow(Math.abs(t), 1 / sc[2]);
  }
  function scaleOpts(sel){
    sel.innerHTML = '';
    SCALES.forEach(function(sc){
      var o = document.createElement('option');
      o.value = sc[0]; o.textContent = sc[1];
      if (sc[0] === 'lin') o.selected = true;
      sel.appendChild(o);
    });
  }
  scaleOpts(el('xs')); scaleOpts(el('ys'));

  opts(el('x'), S.numericNames, S.defaultX);
  opts(el('y'), S.numericNames, S.defaultY);
  opts(el('c'), S.categoricalNames.filter(function(name){ return name === 'bin' || name.indexOf('taxon_') === 0 || name === 'source_type' || name === 'source_bin'; }).concat(['Manual sub-bin']), S.defaultColor);
  opts(el('size-by'), ['uniform'].concat(['length','GC','coverage','coding_density'].filter(function(name){ return S.numericNames.indexOf(name) >= 0; })), 'length');
  scaleOpts(el('size-scale')); el('size-scale').value = 'sqrt';
  Array.from(el('size-scale').options).forEach(function(option){if(option.value === 'log')option.textContent = 'log(1+value)';});
  var binLevels = S.categorical.bin ? S.categorical.bin.levels : [];
  opts(el('bf'), ['*'].concat(binLevels), '*');
  el('bf').options[0].textContent = 'all bins';

  function num(name){ return S.numeric[name] || []; }
  function catOf(name){
    if(name !== 'Manual sub-bin')return S.categorical[name];
    if(manualCategoryCache)return manualCategoryCache;
    var levels=['Unassigned'].concat(order),codes=S.ids.map(function(id){return sub[id]===undefined?0:levels.indexOf(sub[id]);});
    manualCategoryCache={levels:levels,codes:codes};return manualCategoryCache;
  }

  // Lazily built lowercase search key per contig: its id plus every categorical value.
  var HAY = null;
  function haystack(){
    if (HAY) return HAY;
    HAY = new Array(N);
    var cats = S.categoricalNames.map(catOf).filter(Boolean);
    for (var i = 0; i < N; i++){
      var parts = [S.ids[i],sub[S.ids[i]]||''];
      for (var c = 0; c < cats.length; c++) parts.push(cats[c].levels[cats[c].codes[i]]);
      HAY[i] = parts.join(' ').toLowerCase();
    }
    return HAY;
  }
  // "a, b" keeps rows matching a OR b; a leading '-' on a term excludes instead.
  function parseQuery(raw){
    var inc = [], exc = [];
    (raw || '').toLowerCase().split(',').forEach(function(t){
      t = t.trim();
      if (!t) return;
      if (t.charAt(0) === '-'){ if (t.length > 1) exc.push(t.slice(1)); }
      else inc.push(t);
    });
    return (inc.length || exc.length) ? {inc: inc, exc: exc} : null;
  }
  var TX = null, TY = null, nHiddenByScale = 0;
  var zoomMode=false,zoomBounds=null,zoomLevel=1,scatterPan=null;

  function resetScatterZoom(){zoomBounds=null;zoomLevel=1;scatterPan=null;}

  function rebuild(){
    resetScatterZoom();
    var xs = num(el('x').value), ys = num(el('y').value);
    var xsc = scaleOf('xs'), ysc = scaleOf('ys');
    var bf = el('bf').value, bc = catOf('bin');
    var minL = parseFloat(el('ml').value) || 0;
    var lens = num('length');
    var q = parseQuery(el('q').value), hay = q ? haystack() : null;
    TX = new Array(N); TY = new Array(N);
    nHiddenByScale = 0;
    view = [];
    for (var i = 0; i < N; i++){
      if (xs[i] === null || ys[i] === null) continue;
      if (minL && lens.length && lens[i] !== null && lens[i] < minL) continue;
      if (bf !== '*' && bc && bc.levels[bc.codes[i]] !== bf) continue;
      if (q){
        var h = hay[i], ok = q.inc.length === 0, j;
        for (j = 0; j < q.inc.length && !ok; j++) if (h.indexOf(q.inc[j]) >= 0) ok = true;
        if (ok) for (j = 0; j < q.exc.length; j++) if (h.indexOf(q.exc[j]) >= 0){ ok = false; break; }
        if (!ok) continue;
      }
      var tx = tf(xs[i], xsc), ty = tf(ys[i], ysc);
      if (tx === null || ty === null){ nHiddenByScale++; continue; }   // log of <= 0
      TX[i] = tx; TY[i] = ty;
      view.push(i);
    }
    draw();
  }

  function extent(arr, idx){
    var lo = Infinity, hi = -Infinity;
    for (var k = 0; k < idx.length; k++){
      var v = arr[idx[k]];
      if (v === null) continue;
      if (v < lo) lo = v; if (v > hi) hi = v;
    }
    if (lo === Infinity){ lo = 0; hi = 1; }
    if (lo === hi){ lo -= 0.5; hi += 0.5; }
    var pad = (hi - lo) * 0.05;
    return [lo - pad, hi + pad];
  }

  var M = {l: 70, r: 16, t: 14, b: 46}, sx, sy, ex, ey;

  function draw(){
    var w = cv.clientWidth, h = 520, dpr = window.devicePixelRatio || 1;
    if(!w)return;
    plotWidth=w;plotHeight=h;
    cv.width = w * dpr; cv.height = h * dpr;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    var xsc = scaleOf('xs'), ysc = scaleOf('ys');
    ex = zoomBounds?zoomBounds.x:extent(TX, view); ey = zoomBounds?zoomBounds.y:extent(TY, view);
    var pw = w - M.l - M.r, ph = h - M.t - M.b;
    sx = function(v){ return M.l + (v - ex[0]) / (ex[1] - ex[0]) * pw; };
    sy = function(v){ return M.t + ph - (v - ey[0]) / (ey[1] - ey[0]) * ph; };
    // axes
    var palette=getComputedStyle(document.documentElement),ink=palette.getPropertyValue('--ink').trim(),mut=palette.getPropertyValue('--mut').trim(),grid=palette.getPropertyValue('--grid').trim();
    ctx.strokeStyle = grid; ctx.lineWidth = 1; ctx.fillStyle = mut;
    ctx.font = '11px system-ui'; ctx.beginPath();
    ctx.moveTo(M.l, M.t); ctx.lineTo(M.l, M.t + ph); ctx.lineTo(M.l + pw, M.t + ph);
    ctx.stroke();
    for (var g = 0; g <= 4; g++){
      var vx = ex[0] + (ex[1] - ex[0]) * g / 4, vy = ey[0] + (ey[1] - ey[0]) * g / 4;
      ctx.strokeStyle = grid; ctx.beginPath();
      ctx.moveTo(sx(vx), M.t); ctx.lineTo(sx(vx), M.t + ph); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(M.l, sy(vy)); ctx.lineTo(M.l + pw, sy(vy)); ctx.stroke();
      ctx.fillStyle = mut; ctx.textAlign = 'center';
      ctx.fillText(fmt(inv(vx, xsc)), sx(vx), M.t + ph + 15);
      ctx.textAlign = 'right'; ctx.fillText(fmt(inv(vy, ysc)), M.l - 6, sy(vy) + 3);
    }
    ctx.textAlign = 'center'; ctx.fillStyle = ink; ctx.font = '600 12px system-ui';
    var xlab = el('x').value + (xsc[3] ? '  [' + xsc[3] + ']' : '');
    var ylab = el('y').value + (ysc[3] ? '  [' + ysc[3] + ']' : '');
    ctx.fillText(xlab, M.l + pw / 2, h - 8);
    ctx.save(); ctx.translate(17, M.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.fillText(ylab, 0, 0); ctx.restore();
    // points
    ctx.save();ctx.beginPath();ctx.rect(M.l,M.t,pw,ph);ctx.clip();
    var cat = catOf(el('c').value), lens = num(el('size-by').value), sizeScale = scaleOf('size-scale');
    var maxL = 1;
    for (var k = 0; k < view.length; k++){
      var L = lens.length ? lens[view[k]] : 1; if (L > maxL) maxL = L;
    }
    for (var k = 0; k < view.length; k++){
      var i = view[k], id = S.ids[i];
      var L = lens.length && Number.isFinite(lens[i]) ? Math.max(0, lens[i]) : 0;
      var fraction = sizeScale[0] === 'log' ? Math.log1p(L) / Math.log1p(maxL) : Math.pow(Math.min(1,L / maxL), sizeScale[2]);
      var r = el('size-by').value === 'uniform' ? 4.5 : 2.2 + 5.5 * fraction;
      var col = cat ? colourFor(cat.levels[cat.codes[i]]) : '#2e75b6';
      ctx.beginPath(); ctx.arc(sx(TX[i]), sy(TY[i]), r, 0, 6.2832);
      ctx.fillStyle = col; ctx.globalAlpha = 1; ctx.fill();
      if (selected.has(id)){
        ctx.globalAlpha = 1; ctx.strokeStyle = ink; ctx.lineWidth = 1.8; ctx.stroke();
      }
    }
    ctx.globalAlpha = 1;
    ctx.restore();
    if (lasso && lasso.length > 1){
      ctx.beginPath(); ctx.moveTo(lasso[0][0], lasso[0][1]);
      for (var k = 1; k < lasso.length; k++) ctx.lineTo(lasso[k][0], lasso[k][1]);
      ctx.closePath(); ctx.strokeStyle = '#E8873A'; ctx.lineWidth = 1.8;
      ctx.setLineDash([5, 4]); ctx.stroke(); ctx.setLineDash([]);
    }
    legend(cat); status();
  }
  window.__draw = draw;
  document.addEventListener('metahopper:portable-ready',function(){assets=cloudManifest();if(assets&&assets.fasta)cloudFasta=assets.fasta;draw();});

  function fmt(v){
    var a = Math.abs(v);
    if (a >= 1e6) return (v / 1e6).toFixed(1) + 'M';
    if (a >= 1e3) return (v / 1e3).toFixed(1) + 'k';
    if (a >= 10) return v.toFixed(0);
    return v.toFixed(2);
  }

  function legend(cat){
    var host=el('lg');host.innerHTML='';if(!cat)return;
    var counts=Object.create(null);
    for(var k=0;k<view.length;k++){var code=cat.codes[view[k]];counts[code]=(counts[code]||0)+1;}
    var keys=Object.keys(counts).sort(function(a,b){return counts[b]-counts[a];});
    (legendExpanded?keys:keys.slice(0,14)).forEach(function(code){
      var label=cat.levels[code],span=document.createElement('span'),swatch=document.createElement('i');
      swatch.style.background=colourFor(label);span.dataset.label=label;span.dataset.colour=colourFor(label);
      span.appendChild(swatch);span.appendChild(document.createTextNode(label+' ('+counts[code]+')'));host.appendChild(span);
    });
    if(keys.length>14){var button=document.createElement('button');button.type='button';
      button.textContent=legendExpanded?'Show fewer colours':'Show all '+keys.length+' colours';
      button.onclick=function(){legendExpanded=!legendExpanded;legend(cat);};host.appendChild(button);}
  }

  function status(){
    var lens = num('length'), gc = num('GC'), cov = num('coverage');
    var bp = 0, n = 0, gsum = 0, gn = 0, csum = 0, cn = 0;
    selected.forEach(function(id){
      var i = IDX[id]; if (i === undefined) return; n++;
      if (lens.length && lens[i] !== null) bp += lens[i];
      if (gc.length && gc[i] !== null){ gsum += gc[i]; gn++; }
      if (cov.length && cov[i] !== null){ csum += cov[i]; cn++; }
    });
    el('shown').textContent = view.length + ' of ' + S.nShown + ' plotted contigs' +
      (nHiddenByScale ? ' (' + nHiddenByScale + ' hidden: not positive on a log axis)' : '');
    el('selinfo').innerHTML = n === 0 ? '<span class="note">0 contigs selected</span>'
      : '<b>' + n + '</b> selected &middot; ' + (bp / 1e6).toFixed(3) + ' Mb' +
        (gn ? ' &middot; GC ' + (gsum / gn).toFixed(1) + '%' : '') +
        (cn ? ' &middot; cov ' + (csum / cn).toFixed(1) + '&times;' : '');
    el('assign').disabled = n === 0;
    el('graph-open').disabled = n === 0;
    var host = el('sblist'); host.innerHTML = '';
    if (!order.length){ host.innerHTML = '<p class="note">No sub-bins yet.</p>'; }
    var agg = Object.create(null);
    Object.keys(sub).forEach(function(id){
      var label = sub[id];
      if (!agg[label]) agg[label] = [0, 0];
      agg[label][0] += 1;
      var i = IDX[id];
      if (i !== undefined && lens.length && lens[i] !== null) agg[label][1] += lens[i];
    });
    order.forEach(function(label, li){
      var cnt = (agg[label] || [0, 0])[0], tot = (agg[label] || [0, 0])[1];
      var d = document.createElement('div'); d.className = 'sb';
      d.innerHTML = '<i style="background:' + colourFor(label) + '"></i>' +
        '<span>' + escapeText(label) + '</span><span style="flex:0 0 auto;color:#63757f">' + cnt +
        ' &middot; ' + (tot / 1e6).toFixed(2) + ' Mb</span>';
      var x = document.createElement('button'); x.className = 'd'; x.textContent = '\u00d7';
      x.style.padding = '1px 7px';
      x.onclick = function(){
        Object.keys(sub).forEach(function(id){ if (sub[id] === label) delete sub[id]; });
        order.splice(order.indexOf(label), 1); HAY=null; manualCategoryCache=null; draw();
      };
      d.appendChild(x); host.appendChild(d);
    });
    el('exp').disabled = !order.length;
    var faSel = el('fa') && el('fa').files && el('fa').files.length;
    if (el('expfa')) el('expfa').disabled = !(order.length && (faSel || hasCloudAsset(cloudFasta)));
  }

  function inPoly(px, py, poly){
    var hit = false;
    for (var i = 0, j = poly.length - 1; i < poly.length; j = i++){
      var xi = poly[i][0], yi = poly[i][1], xj = poly[j][0], yj = poly[j][1];
      if (((yi > py) !== (yj > py)) && (px < (xj - xi) * (py - yi) / (yj - yi) + xi)) hit = !hit;
    }
    return hit;
  }

  var drag = false;
  function pos(e){
    var r = cv.getBoundingClientRect();
    return [(e.clientX-r.left)*plotWidth/Math.max(1,r.width),
            (e.clientY-r.top)*plotHeight/Math.max(1,r.height)];
  }
  function beginLasso(e){
    if(e.button!==undefined&&e.button!==0)return;
    if(zoomMode){
      var p=pos(e);scatterPan={x:p[0],y:p[1]};tip.style.display='none';
      if(e.pointerId!==undefined&&cv.setPointerCapture)cv.setPointerCapture(e.pointerId);return;
    }
    drag = true; lasso = [pos(e)];tip.style.display='none';
    if(e.pointerId!==undefined&&cv.setPointerCapture)cv.setPointerCapture(e.pointerId);
  }
  function movePointer(e){
    if(scatterPan){
      var p=pos(e),dx=(p[0]-scatterPan.x)/(plotWidth-M.l-M.r)*(ex[1]-ex[0]),dy=(p[1]-scatterPan.y)/(plotHeight-M.t-M.b)*(ey[1]-ey[0]);
      zoomBounds={x:[ex[0]-dx,ex[1]-dx],y:[ey[0]+dy,ey[1]+dy]};scatterPan={x:p[0],y:p[1]};draw();return;
    }
    if (drag){ lasso.push(pos(e)); draw(); return; }
    var p = pos(e), best = -1, bd = 81;
    if(p[0]<M.l||p[0]>plotWidth-M.r||p[1]<M.t||p[1]>plotHeight-M.b){tip.style.display='none';return;}
    for (var k = 0; k < view.length; k++){
      var i = view[k],px=sx(TX[i]),py=sy(TY[i]);
      if(px<M.l||px>plotWidth-M.r||py<M.t||py>plotHeight-M.b)continue;
      var dx = px - p[0], dy = py - p[1], d = dx * dx + dy * dy;
      if (d < bd){ bd = d; best = i; }
    }
    if (best < 0){ tip.style.display = 'none'; return; }
    var lines = ['<b>' + escapeText(S.ids[best]) + '</b>'];
    ['length','GC','coverage','coding_density'].forEach(function(f){
      var a = num(f); if (a.length && a[best] !== null) lines.push(f + ': ' + a[best]);
    });
    S.categoricalNames.forEach(function(f){
      var c = catOf(f); if (c) lines.push(escapeText(f) + ': ' + escapeText(c.levels[c.codes[best]]));
    });
    if(sub[S.ids[best]]!==undefined)lines.push('Manual sub-bin: '+escapeText(sub[S.ids[best]]));
    tip.innerHTML = lines.join('<br>');
    tip.style.display = 'block';
    var width=tip.offsetWidth||320,height=tip.offsetHeight||180;
    tip.style.left = Math.max(4,Math.min(e.clientX+14,(window.innerWidth||1200)-width-8))+'px';
    tip.style.top = Math.max(4,Math.min(e.clientY+12,(window.innerHeight||800)-height-8))+'px';
  }
  function finishLasso(e){
    if(scatterPan){scatterPan=null;return;}
    if (!drag) return;
    drag = false;
    if (lasso && lasso.length > 2){
      if (!e.shiftKey) selected.clear();
      for (var k = 0; k < view.length; k++){
        var i = view[k];
        var px=sx(TX[i]),py=sy(TY[i]);
        if (px>=M.l&&px<=plotWidth-M.r&&py>=M.t&&py<=plotHeight-M.b&&inPoly(px,py,lasso)) selected.add(S.ids[i]);
      }
    }
    lasso = null; draw();
    if(e.pointerId!==undefined&&cv.hasPointerCapture&&cv.hasPointerCapture(e.pointerId))cv.releasePointerCapture(e.pointerId);
  }
  function cancelLasso(){drag=false;lasso=null;scatterPan=null;tip.style.display='none';}
  el('scatter-zoom').onclick=function(){
    cancelLasso();zoomMode=!zoomMode;this.setAttribute('aria-pressed',String(zoomMode));
    cv.style.cursor=zoomMode?'grab':'crosshair';
    el('scatter-mode').textContent=zoomMode?'Zoom mode: scroll to zoom at the cursor; drag to pan.':'Selection mode: draw a lasso; Shift adds to the selection.';
  };
  el('scatter-fit').onclick=function(){resetScatterZoom();draw();};
  function zoomScatter(next,fx,fy){
    if(!view.length)return;
    next=Math.max(1,Math.min(100,next));var factor=zoomLevel/next;
    if(next===zoomLevel)return;
    cancelLasso();
    var ax=ex[0]+fx*(ex[1]-ex[0]),ay=ey[0]+fy*(ey[1]-ey[0]);
    var dx=(ex[1]-ex[0])*factor,dy=(ey[1]-ey[0])*factor;
    zoomBounds={x:[ax-fx*dx,ax+(1-fx)*dx],y:[ay-fy*dy,ay+(1-fy)*dy]};zoomLevel=next;draw();
  }
  el('scatter-zoom-in').onclick=function(){zoomScatter(zoomLevel*1.5,.5,.5);};
  el('scatter-zoom-out').onclick=function(){zoomScatter(zoomLevel/1.5,.5,.5);};
  cv.addEventListener('wheel',function(event){
    if(!zoomMode||!view.length)return;
    var p=pos(event),pw=plotWidth-M.l-M.r,ph=plotHeight-M.t-M.b;
    if(p[0]<M.l||p[0]>plotWidth-M.r||p[1]<M.t||p[1]>plotHeight-M.b)return;
    event.preventDefault();cancelLasso();
    var delta=event.deltaY*(event.deltaMode===1?16:event.deltaMode===2?plotHeight:1);
    var fx=(p[0]-M.l)/pw,fy=1-(p[1]-M.t)/ph;
    zoomScatter(zoomLevel*Math.exp(-delta*.002),fx,fy);
  },{passive:false});
  var usePointers='PointerEvent' in window;
  cv.addEventListener(usePointers?'pointerdown':'mousedown',beginLasso);
  cv.addEventListener(usePointers?'pointermove':'mousemove',movePointer);
  cv.addEventListener('mouseleave',function(){tip.style.display='none';if(!usePointers)cancelLasso();});
  cv.addEventListener('pointercancel',cancelLasso);
  cv.addEventListener('lostpointercapture',cancelLasso);
  window.addEventListener(usePointers?'pointerup':'mouseup',finishLasso);
  window.addEventListener('blur',cancelLasso);

  el('assign').onclick = function(){
    var label = (el('lbl').value || '').trim();
    if (!label){ alert('Give the sub-bin a name first.'); return; }
    if (order.indexOf(label) < 0) order.push(label);
    selected.forEach(function(id){ sub[id] = label; });
    selected.clear(); el('lbl').value = ''; HAY=null; manualCategoryCache=null; draw();
  };
  el('clr').onclick = function(){ cancelLasso(); selected.clear(); draw(); };
  el('exp').onclick = function(){
    var bc = catOf('bin');
    var out = ['contig\tsource_bin\tmanual_bin'];
    Object.keys(sub).forEach(function(id){
      var i = IDX[id];
      var src = (bc && i !== undefined) ? bc.levels[bc.codes[i]] : 'NA';
      out.push(id + '\t' + src + '\t' + sub[id]);
    });
    var blob = new Blob([out.join('\n') + '\n'], {type: 'text/tab-separated-values'});
    var a = document.createElement('a');
    a.href = URL.createObjectURL(blob); a.download = 'manual_bins.tsv';
    document.body.appendChild(a); a.click(); a.remove();
  };
  // ---------------------------------------------------------------- FASTA export
  // Sequences are never embedded in this file -- a whole assembly would be far too
  // large -- so the user points us at the FASTA on disk and we read it locally with
  // the File API. Nothing leaves the machine.
  var CRC = (function(){
    var t = new Int32Array(256);
    for (var n = 0; n < 256; n++){
      var c = n;
      for (var k = 0; k < 8; k++) c = (c & 1) ? (0xEDB88320 ^ (c >>> 1)) : (c >>> 1);
      t[n] = c;
    }
    return function(bytes){
      var c = -1;
      for (var i = 0; i < bytes.length; i++) c = t[(c ^ bytes[i]) & 0xFF] ^ (c >>> 8);
      return (c ^ -1) >>> 0;
    };
  })();

  // Minimal STORE-only ZIP writer, so several FASTA files can come down as one archive
  // without pulling in a compression library.
  function makeZip(files){
    var enc = new TextEncoder(), parts = [], central = [], offset = 0;
    function u16(v){ return [v & 0xFF, (v >>> 8) & 0xFF]; }
    function u32(v){ return [v & 0xFF, (v >>> 8) & 0xFF, (v >>> 16) & 0xFF, (v >>> 24) & 0xFF]; }
    files.forEach(function(f){
      var name = enc.encode(f.name), body = enc.encode(f.text), crc = CRC(body);
      var local = [].concat(u32(0x04034B50), u16(20), u16(0), u16(0), u16(0), u16(0),
                            u32(crc), u32(body.length), u32(body.length),
                            u16(name.length), u16(0));
      parts.push(new Uint8Array(local), name, body);
      central.push([].concat(u32(0x02014B50), u16(20), u16(20), u16(0), u16(0), u16(0),
                             u16(0), u32(crc), u32(body.length), u32(body.length),
                             u16(name.length), u16(0), u16(0), u16(0), u16(0), u32(0),
                             u32(offset)));
      central[central.length - 1].nameBytes = name;
      offset += local.length + name.length + body.length;
    });
    var cdStart = offset, cdSize = 0;
    central.forEach(function(c){
      parts.push(new Uint8Array(c), c.nameBytes);
      cdSize += c.length + c.nameBytes.length;
    });
    parts.push(new Uint8Array([].concat(u32(0x06054B50), u16(0), u16(0),
      u16(files.length), u16(files.length), u32(cdSize), u32(cdStart), u16(0))));
    return new Blob(parts, {type: 'application/zip'});
  }

  function download(blob, name){
    var a = document.createElement('a');
    a.href = URL.createObjectURL(blob); a.download = name;
    document.body.appendChild(a); a.click();
    setTimeout(function(){ URL.revokeObjectURL(a.href); a.remove(); }, 1000);
  }

  // Streams a FASTA in chunks, keeping only the wanted records, so a multi-GB assembly
  // never has to sit in memory at once. Record names are the first whitespace-delimited
  // token, matching how MEGAHIT and Unicycler decorate their headers.
  function readFastaSubset(file, wanted, onSeq, onDone, onErr){
    var CHUNK = 8 << 20, pos = 0, tail = '', keep = false, name = null, buf = [];
    function flush(){
      if (keep && name !== null) onSeq(name, buf.join(''));
      buf = []; keep = false; name = null;
    }
    function handleLine(line){
      if (line.charAt(0) === '>'){
        flush();
        name = line.slice(1).split(/[\s]/)[0];
        keep = wanted.has(name);
      } else if (keep){
        buf.push(line.trim());
      }
    }
    function step(){
      if (pos >= file.size){
        tail.split('\n').forEach(function(l){ if (l !== '') handleLine(l); });
        flush(); onDone(); return;
      }
      var slice = file.slice(pos, Math.min(pos + CHUNK, file.size));
      pos += CHUNK;
      var fr = new FileReader();
      fr.onerror = function(){ onErr('Could not read ' + file.name); };
      fr.onload = function(){
        var text = tail + fr.result, lines = text.split('\n');
        tail = lines.pop();                       // may be a partial line
        for (var i = 0; i < lines.length; i++){
          var l = lines[i];
          if (l !== '' && l !== '\r') handleLine(l.charAt(l.length - 1) === '\r' ? l.slice(0, -1) : l);
        }
        el('fastat').textContent = 'Reading ' + file.name + '... ' +
          Math.min(100, Math.round(100 * pos / file.size)) + '%';
        setTimeout(step, 0);                      // yield so the UI stays responsive
      };
      fr.readAsText(slice);
    }
    step();
  }

  function wrap(seq){
    var out = [];
    for (var i = 0; i < seq.length; i += 70) out.push(seq.slice(i, i + 70));
    return out.join('\n');
  }

  el('fa').onchange = function(){
    el('expfa').disabled = !(order.length && ((this.files && this.files.length) || hasCloudAsset(cloudFasta)));
    el('fastat').textContent = this.files && this.files.length
      ? this.files.length + ' file(s) selected.' : '';
  };

  el('expfa').onclick = async function(){
    var files = Array.prototype.slice.call(el('fa').files || []), cloudSource=false;
    if(!files.length&&typeof window.metahopperPortableFile==='function'){
      var local=window.metahopperPortableFile((cloudManifest()||{}).fasta||cloudFasta);
      if(local){files=[local];cloudSource=true;}
    }
    if(!files.length&&hasCloudAsset(cloudFasta)){
      el('expfa').disabled=true;el('fastat').textContent='Loading this sample’s FASTA…';
      try{var buffer=await cloudAsset(cloudFasta);files=[new File([buffer],'sample_contigs.fasta',{type:'text/plain'})];cloudSource=true;}
      catch(error){el('fastat').textContent='FASTA unavailable: '+error.message;el('expfa').disabled=false;return;}
    }
    if (!files.length){ alert('Choose the contig FASTA first.'); return; }
    if (files.some(function(f){ return /\.gz$/i.test(f.name); })){
      el('fastat').textContent = 'Gzipped FASTA cannot be read in the browser. ' +
        'Decompress it, or use --apply-split on the server.';
      return;
    }
    var wanted = new Set(Object.keys(sub));
    var seqs = {}, found = 0, bytes = 0;
    el('expfa').disabled = true;
    var fi = 0;
    function nextFile(){
      if (fi >= files.length){ finish(); return; }
      var f = files[fi++];
      readFastaSubset(f, wanted, function(name, seq){
        if (seqs[name] === undefined){ seqs[name] = seq; found++; bytes += seq.length; }
      }, nextFile, function(msg){
        el('fastat').textContent = msg; el('expfa').disabled = false;
      });
    }
    function finish(){
      var mismatch=Object.keys(seqs).find(function(id){var expected=num('length')[IDX[id]];return expected!==null&&expected!==undefined&&seqs[id].length!==expected;});
      if(mismatch||(cloudSource&&found!==wanted.size)){
        el('fastat').textContent=mismatch?'FASTA length does not match this report: '+mismatch:'The published FASTA does not contain every assigned contig. Republish this sample.';
        el('expfa').disabled=false;return;
      }
      if (!found){
        el('fastat').innerHTML = '<b>No matching records.</b> None of the ' + wanted.size +
          ' assigned contig names were found in the selected file(s). This usually means ' +
          'the wrong FASTA was chosen &mdash; a <code>final/</code> run needs ' +
          '<code>consolidated_contigs.fasta</code>, whose records are renamed ' +
          '<code>MH_...</code>.';
        el('expfa').disabled = false; return;
      }
      var byBin = {};
      Object.keys(sub).forEach(function(id){
        if (seqs[id] === undefined) return;
        (byBin[sub[id]] = byBin[sub[id]] || []).push(id);
      });
      var out = [];
      order.forEach(function(label){
        var ids = byBin[label];
        if (!ids || !ids.length) return;
        var safe = label.replace(/[^A-Za-z0-9._-]/g, '_');
        var text = ids.map(function(id){ return '>' + id + '\n' + wrap(seqs[id]); }).join('\n') + '\n';
        out.push({name: safe + '.fasta', text: text});
      });
      if (!out.length){ el('fastat').textContent = 'Nothing to write.';
                        el('expfa').disabled = false; return; }
      if (out.length === 1) download(new Blob([out[0].text], {type: 'text/plain'}), out[0].name);
      else download(makeZip(out), 'manual_bins_fasta.zip');
      var missing = wanted.size - found;
      el('fastat').innerHTML = 'Wrote ' + out.length + ' FASTA file(s), ' + found +
        ' contigs, ' + (bytes / 1e6).toFixed(2) + ' Mb.' +
        (missing > 0 ? ' <b>' + missing + ' assigned contig(s) were not found</b> in the ' +
         'selected file(s) and were skipped.' : '');
      el('expfa').disabled = false;
    }
    nextFile();
  };

  ['x','y','bf','ml','xs','ys'].forEach(function(id){ el(id).onchange = rebuild; });
  el('c').onchange=draw;
  el('size-by').onchange=draw; el('size-scale').onchange=draw;
  var qt = null;
  el('q').addEventListener('input', function(){
    clearTimeout(qt); qt = setTimeout(rebuild, 160);   // debounce so typing stays smooth
  });
  window.addEventListener('resize', function(){ if (view.length) draw(); });
  window.MHBinarenaView = {
    capture:function(){return Array.from(selected);},
    restore:function(ids){selected.clear();(ids||[]).forEach(function(id){if(IDX[id]!==undefined)selected.add(id);});draw();},
    reset:function(){selected.clear();rebuild();}
  };
  __GRAPH_JS__
  rebuild();
})();
</script><script>__CONTROL_JS__</script></body></html>
"""


# ------------------------------------------------------------------ rendering

def esc(value):
    return html.escape("NA" if value is None else str(value))


def cell(value, fmt=None, klass=""):
    if value is None or value == "":
        return f'<td class="{klass}" data-v="">NA</td>'
    text = fmt(value) if fmt else esc(value)
    return f'<td class="{klass}" data-v="{esc(value)}">{text}</td>'


def num_fmt(value):
    return f"{value:,.0f}" if abs(value) >= 1000 else f"{value:g}"


def render_overview(layout: RunLayout, bin_rows, ranks, scatter, provenance_counts):
    total_bp = max((r["total_bp"] for r in ranks), default=0)
    n_bins = sum(r["num_classified_bins"] for r in ranks)
    checkm = [r for r in bin_rows if r.get("completeness_percent") is not None]
    good = [r for r in checkm
            if (r["completeness_percent"] or 0) >= 70
            and r.get("contamination_percent") is not None
            and r['contamination_percent'] <= 10]
    stats = [
        ("Bin set shown", layout.stage),
        ("Ranks", str(len(ranks))),
        ("Classified bins", str(n_bins)),
        ("Assembly size", human_bp(total_bp)),
    ]
    if checkm:
        stats.append((">=70% compl, <=10% contam", f"{len(good)} / {len(checkm)}"))
    if scatter:
        stats.append(("Contigs plotted", f"{scatter['nShown']:,}"))

    out = ['<div class="stats">']
    for key, value in stats:
        out.append(f'<div class="stat"><div class="k">{esc(key)}</div>'
                   f'<div class="v">{esc(value)}</div></div>')
    out.append("</div>")

    out.append('<div class="card"><h2>Per-rank totals</h2><div class="scroll">'
               '<table class="sortable"><thead><tr>'
               '<th class="l">rank</th><th>bins</th><th>classified bins</th>'
               '<th>contigs</th><th>total bp</th><th>classified bp</th>'
               '<th>classified %</th><th class="l">largest bin</th>'
               '<th>largest bin bp</th></tr></thead><tbody>')
    for row in ranks:
        out.append(
            "<tr>"
            + cell(row["rank"], klass="l")
            + cell(row["num_bins"], num_fmt) + cell(row["num_classified_bins"], num_fmt)
            + cell(row["total_contigs"], num_fmt)
            + cell(row["total_bp"], lambda v: human_bp(v))
            + cell(row["classified_bp"], lambda v: human_bp(v))
            + cell(row["classified_fraction"] * 100, lambda v: f"{v:.1f}%")
            + cell(row["largest_bin"], klass="l")
            + cell(row["largest_bin_bp"], lambda v: human_bp(v))
            + "</tr>")
    out.append("</tbody></table></div>")
    out.append('<p class="note" style="margin-top:10px">Bins at different ranks are '
               'nested: the same contig appears in its family, genus and species bin. '
               'Totals are therefore per rank, not additive across ranks.</p></div>')

    if provenance_counts:
        out.append('<div class="card"><h2>Final-assembly provenance</h2>'
                   '<div class="scroll"><table class="sortable"><thead><tr>'
                   '<th class="l">source bin</th><th class="l">source</th>'
                   '<th>contigs</th></tr></thead><tbody>')
        for (bin_name, source_type), count in sorted(
                provenance_counts.items(), key=lambda kv: -kv[1]):
            pill = f'<span class="pill">{esc(source_type)}</span>' 
            out.append("<tr>" + cell(bin_name, klass="l")
                       + f'<td class="l" data-v="{esc(source_type)}">{pill}</td>'
                       + cell(count, num_fmt) + "</tr>")
        out.append("</tbody></table></div></div>")
    return "\n".join(out)


def refinement_cell(row):
    outcome = row.get('reassembly_outcome')
    reassembled = row.get('reassembled_contigs')
    if row.get('stage') == 'preliminary' and outcome == 'accepted':
        label = 'Accepted for final bins'
    elif reassembled is not None:
        if reassembled:
            label = 'Reassembled' if not row.get('original_contigs') else 'Includes reassembled sequence'
        else:
            label = 'Original sequence retained'
    elif outcome == 'accepted':
        label = 'Reassembly accepted'
    elif outcome and (outcome.startswith('rejected') or outcome == 'failed_fallback_original'):
        label = 'Originals retained'
    elif outcome == 'skipped':
        label = 'Reassembly skipped'
    else:
        return '<td class="l" data-v="">&ndash;</td>'
    lines = [esc(label)]
    old, new = row.get('contigs_before'), row.get('num_contigs')
    if old is not None and new is not None:
        diff = int(new - old)
        change = f'{abs(diff):,} fewer' if diff < 0 else f'{diff:,} more' if diff > 0 else 'unchanged'
        lines.append(f'{old:,.0f} &rarr; {new:,.0f} contigs ({change})')
    old, new = row.get('total_length_before_bp'), row.get('total_length_bp')
    if old is not None and new is not None:
        diff = new - old
        if not diff:
            lines.append('Size unchanged')
        else:
            sign = '+' if diff > 0 else '-'
            pct = f'; {100 * diff / old:+.1f}%' if old else ''
            lines.append(f'{human_bp(old)} &rarr; {human_bp(new)} ({sign}{human_bp(abs(diff))}{pct})')
    title = 'Preliminary versus displayed bin totals; final regrouping may change membership.'
    if outcome:
        title += ' Recorded source-bin outcome: ' + outcome + '.'
    klass = 'ok' if reassembled or outcome == 'accepted' else ''
    return '<td class="l refinement-cell" data-v="'+esc(label)+'" title="'+esc(title)+'"><span class="pill '+klass+'">'+lines[0]+'</span>'+''.join('<div class="note">'+line+'</div>' for line in lines[1:])+'</td>'


def render_bins(bin_rows, ranks, scatter=None, annotation_keys=(), partition=None):
    bin_rows = [row for row in bin_rows if not is_unbinned(row['bin'])]
    has_checkm = any(r.get("completeness_percent") is not None or r.get('contamination_percent') is not None for r in bin_rows)
    has_reas = any(r.get("reassembly_outcome") or r.get('reassembled_contigs') is not None for r in bin_rows)
    head = ['<th class="l">rank</th>', '<th class="l">bin</th>', "<th>contigs</th>",
            "<th>total bp</th>", "<th>N50</th>", "<th>largest</th>", "<th>GC %</th>",
            "<th>contigs/Mb</th>"]
    if has_checkm:
        head += ["<th>completeness %</th>", "<th>contamination %</th>", "<th>strain het %</th>"]
    if has_reas:
        head += ['<th class="l">refinement</th>']
    head += ['<th class="l">FASTA</th>']
    order = RANK_ORDER
    ranks = sorted((r for r in ranks if order.get(r['rank'], 99) >= order['phylum']),
                   key=lambda row: order.get(row['rank'], len(order)))
    shown_ranks = {r['rank'] for r in ranks}
    bin_rows = [row for row in bin_rows if row['rank'] in shown_ranks]
    default_rank = next((r['rank'] for r in ranks if r['rank'] == 'phylum'),
                        ranks[0]['rank'] if ranks else '')
    scope, explanation = assembly_context(partition)
    out = ['<p id="assembly-scope-note" class="assembly-scope-note"><strong>' + esc(scope) + '</strong> · '
           + esc(explanation) + '</p>',
           '<div class="card"><div class="row" style="margin-bottom:12px">'
           '<div id="bin-rank-control" style="max-width:220px"><label for="rank-filter">Taxonomic rank</label>'
           '<select id="rank-filter" title="Controls the bin table and both plots">']
    for row in ranks:
        selected = ' selected' if row['rank'] == default_rank else ''
        out.append(f'<option value="{esc(row["rank"])}"{selected}>{esc(row["rank"].capitalize())}</option>')
    out.append('</select></div>'
               '<div style="flex:1;min-width:220px;max-width:640px">'
               '<label for="bin-search">Search taxonomic name</label>'
               '<input id="bin-search" type="search" placeholder="e.g. Sodalis or Wolbachia" '
               'autocomplete="off" spellcheck="false" aria-describedby="bin-search-status"></div>'
               '<button type="button" id="bin-search-clear" disabled>Clear</button></div>'
               '<p id="bin-search-status" class="note" role="status" aria-live="polite"></p>')
    out.append('<div class="scroll"><table class="sortable" id="bin-table"><thead><tr>'
               + "".join(head) + "</tr></thead><tbody>")
    for row in bin_rows:
        hidden = ' style="display:none"' if row['rank'] != default_rank else ''
        name_cell = ('<td class="l" data-v="'+esc(row['bin'])+'">'+bin_button(row['rank'],row['bin'])+'</td>'
                     if (row['rank'], row['bin']) in annotation_keys else cell(row['bin'], klass='l'))
        cells = ["<tr" + f' data-rank="{esc(row["rank"])}" data-bin-name="{esc(row["bin"])}"{hidden}>',
                 cell(row["rank"], klass="l"), name_cell,
                 cell(row.get("num_contigs"), num_fmt),
                 cell(row.get("total_length_bp"), lambda v: human_bp(v)),
                 cell(row.get("N50"), num_fmt),
                 cell(row.get("largest_contig_bp"), num_fmt),
                 cell(row.get("GC_percent"), lambda v: f"{v:.2f}"),
                 cell(row.get("contigs_per_Mbp"), lambda v: f"{v:.1f}")]
        if has_checkm:
            cells += [cell(row.get("completeness_percent"), lambda v: f"{v:.2f}"),
                      cell(row.get("contamination_percent"), lambda v: f"{v:.2f}"),
                      cell(row.get("strain_heterogeneity_percent"), lambda v: f"{v:.2f}")]
        if has_reas:
            cells.append(refinement_cell(row))
        asset = row.get('fasta_asset')
        cells.append('<td class="l"><a href="'+esc(quote(asset,safe='/'))+'" data-sample-asset="'+esc(asset)+'" download>Download</a></td>' if asset else '<td>&ndash;</td>')
        cells.append("</tr>")
        out.append("".join(cells))
    out.append("</tbody></table></div>")
    out.append('<p id="bin-search-empty" class="note" hidden></p>')
    out.append("</div>")
    out.append(render_bin_figures(bin_rows, partition))
    return "\n".join(out)


def render_binarena(scatter):
    if not scatter:
        return ('<div class="card"><h2>No BinaRena table found</h2>'
                '<p class="note">This run has no <code>binarena/binarena_input.tsv</code>. '
                'Build the BinaRena feature table before generating the report.</p></div>')
    warn = ""
    if scatter["trimmed"]:
        warn = (f'<p class="note warn">Showing the {scatter["nShown"]:,} longest of '
                f'{scatter["nEligible"]:,} eligible contigs. Raise '
                f'<code>--max-points</code> or <code>--min-length</code> to change this.</p>')
    return f"""
<div class="card">
  <div class="grid" style="margin-bottom:11px">
    <div><label for="x">X axis</label><select id="x"></select></div>
    <div><label for="xs">X scale</label><select id="xs"></select></div>
    <div><label for="y">Y axis</label><select id="y"></select></div>
    <div><label for="ys">Y scale</label><select id="ys"></select></div>
  </div>
  <div class="grid" style="margin-bottom:13px">
    <div><label for="c">Colour by</label><select id="c"></select></div>
    <div><label for="bf">Restrict to bin</label><select id="bf"></select></div>
    <div><label for="ml">Min contig length</label>
      <input id="ml" type="number" value="{scatter['minLength']}" step="500" min="0"></div>
    <div style="grid-column:span 2"><label for="q">Search</label>
      <input id="q" type="search" placeholder="contig name or taxon; comma-separated = OR; -term excludes"></div>
  </div>
  <div class="grid" style="margin-bottom:13px">
    <div><label for="size-by">Size by</label><select id="size-by"></select></div>
    <div><label for="size-scale">Size scale</label><select id="size-scale"></select></div>
  </div>
  <div class="plotwrap">
    <div>
      <div class="row" style="margin-bottom:8px">
        <button id="scatter-zoom" type="button" aria-pressed="false" title="Toggle scroll zoom and drag to pan"><svg width="16" height="16" viewBox="0 0 24 24" aria-hidden="true"><circle cx="10" cy="10" r="6" fill="none" stroke="currentColor" stroke-width="2"/><path d="m15 15 6 6" stroke="currentColor" stroke-width="2"/></svg> Zoom</button>
        <button id="scatter-fit" type="button">Fit plot</button>
        <button id="scatter-zoom-in" type="button" aria-label="Zoom in">＋ Zoom in</button>
        <button id="scatter-zoom-out" type="button" aria-label="Zoom out">− Zoom out</button>
        <button id="clr" type="button">Clear selection</button>
        <span class="note" id="scatter-mode">Selection mode: draw a lasso; Shift adds to the selection.</span>
      </div>
      <canvas id="cv" height="520"></canvas>
      <div class="legend" id="lg"></div>
      <p class="note" id="shown"></p>
      {warn}
    </div>
    <div>
      <h2>Split a bin</h2>
      <p id="selinfo" class="note" style="margin-bottom:11px"></p>
      <label for="lbl">Sub-bin name</label>
      <input id="lbl" placeholder="e.g. Symbiopectobacterium_cluster_01">
      <div class="row" style="margin:10px 0 14px">
        <button class="p" id="assign" disabled>Assign selection</button>
        <button class="p" id="graph-open" disabled>View assembly graph</button>
      </div>
      <h2>Sub-bins</h2>
      <div id="sblist"></div>
      <div class="row" style="margin-top:12px">
        <button class="p" id="exp" disabled>Download manual_bins.tsv</button>
      </div>
      <h2 style="margin-top:18px">Download FASTA</h2>
      <label for="fa">Local FASTA (offline)</label>
      <input id="fa" type="file" multiple accept=".fasta,.fa,.fna,.fasta.gz,.fa.gz,.txt"
             style="margin-top:8px">
      <div class="row" style="margin-top:10px">
        <button class="p" id="expfa" disabled>Write FASTA per sub-bin</button>
      </div>
      <p class="note" id="fastat" style="margin-top:9px"></p>

    </div>
  </div>
</div>"""


def render_files(layout: RunLayout):
    checks = [
        ("BinaRena table", layout.binarena),
        ("Contig classification", layout.classification),
        ("Bin refinement (step 9)", layout.refinement),
        ("Final-assembly provenance", layout.provenance),
        ("Consolidated contigs", layout.consolidated),
        ("MEGAHIT contigs", layout.megahit),
    ]
    out = ['<div class="card"><h2>Files discovered</h2>'
           '<div class="scroll"><table><thead><tr><th class="l">what</th>'
           '<th class="l">status</th><th class="l">path</th></tr></thead><tbody>']
    for label, path in checks:
        pill = ('<span class="pill ok">found</span>' if path
                else '<span class="pill no">absent</span>')
        out.append(f'<tr><td class="l">{esc(label)}</td><td class="l">{pill}</td>'
                   f'<td class="l">{esc(path) if path else "&ndash;"}</td></tr>')
    for rank in layout.ranks():
        rank_dir = layout.bins_dir / rank
        n = len(list(rank_dir.glob("*.fasta")))
        out.append(f'<tr><td class="l">bins/{esc(rank)}</td>'
                   f'<td class="l"><span class="pill ok">{n} FASTA</span></td>'
                   f'<td class="l">{esc(rank_dir)}</td></tr>')
    out.append("</tbody></table></div>")
    out.append(f'<p class="note" style="margin-top:11px">Run directory: '
               f'<code>{esc(layout.root)}</code>. Seed-and-extension '
               f'{"ran" if layout.has_reassembly else "did not run"}; '
               f'<code>final/</code> {"present" if layout.has_final else "absent"}.</p>')
    out.append("</div>")
    return "\n".join(out)


def render_expansion(layout):
    """Compare source-bin candidates separately from final taxonomically re-binned output."""
    root = layout.root
    tables = sorted((root / "bins").glob("*/reassembly_summary.tsv"))
    if not tables:
        return '<div class="card"><h2>Expansion</h2><p>No expansion comparison is available. A bin-only run does not perform expansion.</p></div>'
    out = ['<div class="card"><h2>Expansion: cost and outcome</h2>',
           '<p>Candidate metrics describe the proposed bin before final reclassification/refinement. '
           'Final metrics describe the final bin of the same name; renamed or split bins need manual review. '
           'A larger bin or higher N50 alone does not establish better genome recovery. '
           'Link mode adds existing contigs and does not join sequence.</p>']
    headers = ['rank', 'bin', 'outcome', 'bin minutes', 'contigs before', 'candidate contigs',
               'final contigs', 'bp before', 'candidate bp', 'final bp', 'N50 before',
               'candidate N50', 'final N50', 'original sequence retained %',
               'completeness before %', 'candidate completeness %', 'final completeness %',
               'contamination before %', 'candidate contamination %', 'final contamination %',
               'marker check', 'rounds', 'seed templates', 'accepted templates',
               'recruitment minutes', 'assembly minutes', 'polish minutes', 'polish outcome', 'reason / stop']
    out.append('<div class="scroll"><table class="sortable"><thead><tr>' +
               ''.join('<th>' + esc(x) + '</th>' for x in headers) + '</tr></thead><tbody>')
    timing_notes = []
    for path in tables:
        rank = path.parent.name
        before = {r.get('bin'): r for r in read_tsv(path.parent / 'summary.tsv')}
        after = {r.get('bin'): r for r in read_tsv(root / 'final' / 'bins' / rank / 'summary.tsv')}
        timing = root / 'reassembly' / rank / 'rank_timing.json'
        if timing.is_file():
            try:
                t = json.loads(timing.read_text())
                timing_notes.append(f"{rank}: {float(t.get('elapsed_seconds', 0)) / 60:.2f} minutes including shared mapping/extraction and candidate quality assessment")
            except (ValueError, TypeError):
                pass
        for row in read_tsv(path):
            b, a = before.get(row.get('bin'), {}), after.get(row.get('bin'), {})
            def n(key):
                return to_float(row.get(key))
            def minutes(key):
                value = n(key)
                return None if value is None else value / 60
            def baseline(key):
                return to_float(row.get(key + '_before')) if to_float(row.get(key + '_before')) is not None else to_float(b.get(key))
            retained = n('original_sequence_retained')
            values = [rank, row.get('bin'), row.get('outcome'), minutes('elapsed_seconds'),
                      n('contigs_before'), n('contigs_after'), to_float(a.get('num_contigs')),
                      n('total_length_before_bp'), n('total_length_after_bp'), to_float(a.get('total_length_bp')),
                      n('N50_before'), n('N50_after'), to_float(a.get('N50')),
                      None if retained is None else retained * 100,
                      baseline('completeness_percent'), n('completeness_percent_candidate'), to_float(a.get('completeness_percent')),
                      baseline('contamination_percent'), n('contamination_percent_candidate'), to_float(a.get('contamination_percent')),
                      row.get('marker_check', 'not evaluated'), n('extension_rounds'), n('seed_templates'), n('accepted_templates'),
                      minutes('recruitment_seconds'), minutes('assembly_seconds'), minutes('polish_seconds'), row.get('polish_outcome'),
                      row.get('reason') or row.get('recruitment_stop')]
            out.append('<tr>' + ''.join(cell(v, (lambda x: f'{x:,.2f}') if isinstance(v, (int, float)) else None) for v in values) + '</tr>')
    out.append('</tbody></table></div>')
    out.append('<p class="note">Per-bin time excludes shared mapping, extraction, and batch CheckM. Missing marker evidence is not a quality pass. Candidate marker scores precede optional polishing.</p>')
    for note in timing_notes:
        out.append('<p>' + esc(note) + '</p>')
    out.append('</div>')
    return '\n'.join(out)


def render_inspection(layout):
    path = layout.root / 'inspection' / 'inspection.json'
    if not path.is_file():
        return '<div class="card"><h2>Inspection</h2><p>No inspection results. Run metahopper_inspect.py on this output directory.</p></div>'
    try:
        data = json.loads(path.read_text())
    except (ValueError, OSError) as exc:
        return '<div class="card"><p>Inspection could not be read: ' + esc(str(exc)) + '</p></div>'
    out = ['<div class="card"><h2>Bin inspection</h2><p>Coverage and junction evidence for inspected classified bins and retained taxonomic candidates.</p>']
    for message in data.get('errors', []):
        out.append('<p class="note">' + esc(message) + '</p>')
    def table(rows, columns):
        text = ['<div class="scroll"><table class="sortable"><thead><tr>']
        text += ['<th>' + esc(label) + '</th>' for key,label in columns]
        text.append('</tr></thead><tbody>')
        for row in rows:
            text.append('<tr>')
            for key,label in columns:
                val=row.get(key)
                text.append(cell(val, (lambda x:f'{x:,.3f}') if isinstance(val,float) else None))
            text.append('</tr>')
        text.append('</tbody></table></div>')
        return ''.join(text)
    out.append(table(data.get('bins',[]), [('label','bin/candidate'),('group','group'),('source','source'),
        ('length_bp','bp'),('contigs','contigs'),('gc_percent','GC %'),('mean_depth','mean depth'),
        ('breadth_1x','covered fraction'),('reference_size_ratio','size / reference median'),
        ('translation_table','tree translation table'),('junctions_supported','supported terminal junctions'),('review_flags','review flags')]))
    out.append('</div><div class="card"><h2>Terminal junction evidence</h2><p>Tests the last-to-first sequence connection, accounting for exact terminal duplication when present. Unique high-quality reads must span the join with at least 25 aligned bases on both sides. Five templates at three distinct alignment starts are required for the supported label. This does not certify circularity or validate internal joins.</p>')
    out.append(table(data.get('junctions',[]), [('contig','contig'),('terminal_overlap_bp','exact overlap bp'),
        ('spanning_templates','spanning templates'),('distinct_alignment_starts','distinct starts'),('bracketing_pairs','bracketing pairs'),('status','status'),('reason','reason')]))
    out.append('</div><div class="card"><h2>Coverage profiles</h2><p>Depth uses MAPQ ≥20 and base quality ≥20, with overlapping mates suppressed. Profiles use 100-bp windows by default. Red bands mark zero-depth windows; low depth in repetitive sequence can reflect ambiguous mapping. Window coordinates are zero-based, end-exclusive.</p>')
    windows={}
    for row in data.get('windows',[]):windows.setdefault(row['contig'],[]).append(row)
    coverage_rows=data.get('coverage',[])
    zero_rows=[row for row in coverage_rows if float(row.get('mean_depth') or 0)==0.0 and float(row.get('breadth_1x') or 0)==0.0]
    if zero_rows:
        zero_bp=sum(int(row.get('length_bp') or 0) for row in zero_rows)
        out.append(f'<p class="note"><b>{len(zero_rows):,}</b> contig(s), totaling <b>{zero_bp:,} bp</b>, had mean depth 0× and breadth 0% and are omitted from the plots below. They remain recorded in <code>inspection/coverage.tsv</code> and <code>inspection.json</code>.</p>')
    for row in coverage_rows:
        if float(row.get('mean_depth') or 0)==0.0 and float(row.get('breadth_1x') or 0)==0.0:
            continue
        cid=row['contig'];w=windows.get(cid,[]);size=int(row.get('length_bp') or 0)
        out.append('<details><summary>'+esc(cid)+f' — {size:,} bp — mean '+f'{row["mean_depth"]:.1f}×; breadth {100*row["breadth_1x"]:.1f}%</summary>')
        if w:
            # Bound SVG size; preserve zero-window flags as separate bands.
            maximum=max(x['mean_depth'] for x in w) or 1
            stride=max(1,math.ceil(len(w)/400))
            points=[]
            for i in range(0,len(w),stride):
                batch=w[i:i+stride];x=40+900*((batch[0]['start']+batch[-1]['end'])/2)/max(1,size)
                y=160-130*sum(v['mean_depth'] for v in batch)/len(batch)/maximum
                points.append(f'{x:.2f},{y:.2f}')
            out.append('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 980 195" style="width:100%;height:auto" role="img" aria-label="Coverage profile">')
            for v in w:
                if v['flag']=='zero_coverage':
                    x=40+900*v['start']/max(1,size);width=max(.8,900*(v['end']-v['start'])/max(1,size))
                    out.append(f'<rect x="{x:.2f}" y="25" width="{width:.2f}" height="135" fill="#fecaca"/>')
            out.append('<path d="M40,25 V160 H940" fill="none" stroke="#64748b"/>')
            out.append('<polyline fill="none" stroke="#2563eb" stroke-width="1.5" points="'+' '.join(points)+'"/>')
            out.append(f'<text x="40" y="15" font-size="12">0–{maximum:.1f}× depth</text><text x="40" y="180" font-size="12">0 bp</text><text x="840" y="180" font-size="12">{size:,} bp</text></svg>')
        out.append('</details>')
    out.append('</div><div class="card"><h2>Reference phylogenies</h2><p>Separate within-group protein trees; unrooted, with arbitrary display orientation. Reference labels/groups come from supplied metadata or filenames. Reciprocal-best-hit markers are exploratory orthology estimates; reduced genomes, strain mixtures and long branches require review. Exact alignments, marker occupancy, commands and Newick trees are saved under inspection/phylogeny/.</p>')
    for tree in data.get('trees',[]):
        out.append('<h3>'+esc(tree.get('group',''))+'</h3><p>'+esc(tree.get('status',''))+' '+esc(tree.get('reason',''))+'</p>')
        if tree.get('status')=='tree_built':
            # Re-render known Newick with escaped labels instead of trusting stored SVG markup.
            out.append('<p>'+esc(tree.get('method',''))+f'; {tree.get("markers",0)} markers, {tree.get("aligned_sites",0):,} sites.</p>')
            svgpath=layout.root/'inspection'/'phylogeny'/re.sub(r'[^A-Za-z0-9_.-]','_',tree['group'])/'genomes.tsv'
            labels={r['id']:r['kind']+': '+r['label'] for r in read_tsv(svgpath)}
            try:
                from helper_script import metahopper_inspect
                out.append(metahopper_inspect.newick_svg(tree['newick'],labels))
            except (ImportError,ValueError,KeyError,IndexError):
                out.append('<pre>'+esc(tree.get('newick',''))+'</pre>')
    if not data.get('trees'):out.append('<p>No reference trees requested or no grouped references available.</p>')
    for issue in data.get('reference_issues',[]):out.append('<p>'+esc(issue.get('file',''))+': '+esc(issue.get('reason',''))+'</p>')
    out.append('</div>')
    return '\n'.join(out)


def current_annotation_row(layout, row):
    """Do not show a previous bin's annotation as current after recomputing bins."""
    if row.get('status') != 'completed':
        return row
    try:
        rank, name = row['rank'], row['bin']
        if Path(rank).name != rank or Path(name).name != name or rank in ('.', '..') or name in ('.', '..'):
            raise ValueError('Invalid annotation key')
        record = json.loads((layout.base / 'annotation' / rank / name / 'result.json').read_text())
        signature = record.get('signature', {})
        checksum = hashlib.sha256()
        with (layout.base / 'bins' / rank / (name + '.fasta')).open('rb') as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b''):
                checksum.update(chunk)
        if record.get('status') == 'completed' and signature.get('input_sha256') == checksum.hexdigest():
            return row
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return dict(rank=row.get('rank'), bin=row.get('bin'), status='stale',
                reason='Annotation does not match the current bin; rerun Bakta')


def collect_annotation_rows(layout):
    directory = layout.base / 'annotation'
    rows = [current_annotation_row(layout, row)
            for path in sorted(directory.glob('*/summary.tsv'))
            for row in read_tsv(path)]
    seen = {(row.get('rank'), row.get('bin')) for row in rows}
    # A stopped annotation run can leave completed per-bin records before the
    # rank summary is written. Recover those records without rerunning Bakta;
    # current_annotation_row still verifies each completed bin's input hash.
    for path in sorted(directory.glob('*/*/result.json')):
        rank, name = path.parent.parent.name, path.parent.name
        if (rank, name) in seen or not path.resolve().is_relative_to(layout.root.resolve()):
            continue
        try:
            record = json.loads(path.read_text())
            row = record.get('summary')
            if (not isinstance(row, dict) or row.get('rank') != rank or row.get('bin') != name
                    or row.get('status') not in ('completed', 'failed', 'skipped')
                    or row.get('status') != record.get('status')):
                continue
            rows.append(current_annotation_row(layout, row))
            seen.add((rank, name))
        except (OSError, ValueError, AttributeError, TypeError):
            continue
    return rows


def render_bakta_annotation(layout, rows=None):
    rows = collect_annotation_rows(layout) if rows is None else rows
    out = ['<div class="card"><h2>Per-bin Bakta annotation</h2>']
    if not rows:
        out.append('<p class="note">No Bakta annotation results available.</p></div>')
        return ''.join(out)
    columns = [('rank','rank'),('bin','bin'),('status','status'),('translation_table','genetic code'),
               ('cds','CDS'),('sorf','sORF'),('trna','tRNA'),('rrna','rRNA'),('reason','reason')]
    out.append('<div class="scroll annotation-summary-scroll"><table class="sortable annotation-summary-table" id="annotation-summary-table"><thead><tr>'+''.join('<th class="l">'+label+'</th>' for _,label in columns)+'<th class="l">outputs</th></tr></thead><tbody>')
    for row in rows:
        out.append('<tr>')
        for key,_ in columns:
            out.append('<td class="l" data-v="'+esc(row['bin'])+'">'+bin_button(row['rank'],row['bin'])+'</td>'
                       if key == 'bin' and row.get('status') == 'completed' else cell(row.get(key) if row.get(key) not in ('NA', 'nan', '') else None,klass='l annotation-reason' if key == 'reason' else 'l'))
        links=[]
        if row.get('status') == 'completed':
            directory = Path(row.get('output_directory',''))
            if not directory.is_absolute() and '..' not in directory.parts:
                for suffix,label in [('.gbff','GenBank'),('.gff3','GFF3'),('.faa','proteins'),('.json','Bakta JSON')]:
                    rel=directory / ('annotation'+suffix)
                    if (layout.root / rel).is_file():
                        links.append('<a class="asset-link" href="'+esc(quote(rel.as_posix(),safe='/'))+'" data-sample-asset="'+esc(rel.as_posix())+'" download>'+('Protein FASTA' if label == 'proteins' else label)+'</a>')
        out.append('<td class="l annotation-path"><div class="asset-links">'+(''.join(links) or '&ndash;')+'</div></td></tr>')
    out.append('</tbody></table></div></div>')
    out.append(render_browser(collect_features(layout, rows)))
    return ''.join(out)


def render_annotation(layout, rows=None):
    rows = collect_annotation_rows(layout) if rows is None else rows
    data, error = None, ''
    try:
        data = collect_pathways(layout, getattr(layout, 'pathways_rank', 'genus'), getattr(layout, 'pathways_dir', None))
    except (OSError, ValueError, KeyError, TypeError) as exc:
        error = 'PathwayGenie results could not be loaded: ' + str(exc)
    return render_annotation_sections(render_bakta_annotation(layout, rows), render_pathways(data, error),
                                      'genes' if rows else 'pathways' if data else 'genes')


def build_report(layout: RunLayout, args) -> str:
    layout.pathways_rank = getattr(args, 'pathways_rank', 'genus')
    directory = getattr(args, 'pathways_dir', None)
    layout.pathways_dir = (directory if directory.is_absolute() else layout.root / directory) if directory is not None else None
    annotation_rows = collect_annotation_rows(layout)
    annotation_keys = {(row.get('rank'), row.get('bin')) for row in annotation_rows if row.get('status') == 'completed'}
    bin_rows = collect_bins(layout, compute_missing=not args.no_fasta_stats)
    ranks = rank_totals(bin_rows)
    partition = assembly_partition(layout, bin_rows, iter_fasta, read_tsv)
    support = run_files(layout.root, layout.stage)
    taxonomy = taxonomy_summary(layout.root.name, layout.stage, bin_rows)
    scatter = build_scatter(layout, args.min_length, args.max_points,
                            not args.include_uncoordinated)
    tabs = [{"id": "bins", "label": "Bins"}, {"id": "binarena", "label": "BinaRena"},
            {"id": "annotation", "label": "Annotation"}]
    title = args.title or f"MetaHopper report \u2014 {layout.root.name}"
    subtitle = (f"{layout.stage} bin set &middot; "
                f"{len(ranks)} rank(s) &middot; built "
                f"{datetime.now().strftime('%Y-%m-%d %H:%M')}")

    graph_data = {"schema":"metahopper-graphs-1","stage":layout.stage,"graphs":[],"contigs":{},"unmapped":{},"warnings":[]}
    if not getattr(args, 'skip_graphs', False):
        try:
            graph_data = build_catalog(layout.root, layout.stage, scatter['ids'] if scatter else [],
                                       getattr(args, 'graph', []), getattr(args, 'graph_max_nodes', 4000000))
            if len(json.dumps(graph_data)) > 32 * 1024 * 1024:
                graph_data = dict(schema='metahopper-graphs-1',stage=layout.stage,graphs=[],contigs={},unmapped={},
                                  warnings=['Graph data exceed the 32 MB report limit. Export a catalogue with metahopper_graph.py and load it in the graph viewer.'])
        except (ValueError, OSError) as exc:
            graph_data['warnings'].append(str(exc))
    from helper_script._internal.metahopper_run_info import file_sha256
    evidence_paths = list(layout.bins_dir.glob('*/*.fasta'))
    if layout.default_contigs(): evidence_paths.append(layout.default_contigs())
    evidence = {path.relative_to(layout.root).as_posix(): file_sha256(path) for path in evidence_paths}
    payload = json.dumps({"scatter": scatter, "assemblyGraphs": graph_data, "runName": layout.root.name, "sequenceEvidence": evidence}, separators=(",", ":"),
                         allow_nan=False, default=str)
    payload = payload.replace("</", "<\\/")

    return (HTML
            .replace("__DOWNLOAD_LAYOUT_CSS__", DOWNLOAD_LAYOUT_CSS)
            .replace("__THEME_CSS__", THEME_CSS)
            .replace("__CONTROL_CSS__", CONTROL_CSS)
            .replace("__CONTROL_JS__", CONTROL_JS)
            .replace("__THEME_SCRIPT__", THEME_SCRIPT)
            .replace("__TITLE__", esc(title))
            .replace("__SUBTITLE__", subtitle + json_script('metahopper-run-downloads', support))
            .replace("__TABS__", json.dumps(tabs))
            .replace("__BINS__", render_bins(bin_rows, ranks, scatter, annotation_keys, partition)
                     + json_script('metahopper-taxonomy-data', taxonomy))
            .replace("__ANNOTATION__", render_annotation(layout, annotation_rows))
            .replace("__BINARENA__", render_binarena(scatter))
            .replace("__GRAPH_UI__", VIEWER_HTML)
            .replace("__GRAPH_JS__", VIEWER_JS)
            .replace("__DATA__", payload))


# ------------------------------------------------------------------ CLI

def parse_args():
    p = argparse.ArgumentParser(
        description="Interactive HTML report for one MetaHopper output directory.")
    p.add_argument("-i", "--input", type=Path, default=Path("."),
                   help="MetaHopper run directory (default: .)")
    p.add_argument("-o", "--output", type=Path, default=None,
                   help="Output HTML file (default: <input>/metahopper_report.html)")
    p.add_argument("--bin-set", choices=("auto", "preliminary", "final"), default="auto",
                   help="Which bin set to report: auto prefers final/ when present.")
    p.add_argument("--title", default=None, help="Report title")
    p.add_argument("--min-length", type=int, default=1000,
                   help="Minimum contig length shown in the BinaRena tab (default 1000)")
    p.add_argument("--max-points", type=int, default=25000,
                   help="Maximum contigs embedded in the scatter, longest first "
                        "(default 25000). Keeps the HTML small enough to open.")
    p.add_argument("--include-uncoordinated", action="store_true",
                   help="Also plot contigs with no k-mer ordination coordinates "
                        "(they can still be placed on GC/coverage axes).")
    p.add_argument('--graph', type=Path, action='append', default=[], help='Additional GFA1 for preliminary contigs')
    p.add_argument('--graph-max-nodes', type=int, default=4000000, help='Maximum segments per input source graph; large graphs use complete two-link display neighbourhoods')
    p.add_argument('--skip-graphs', action='store_true', help='Omit automatic graph discovery; the viewer can load a catalogue JSON')
    p.add_argument('--skip-portable', action='store_true', help='Generate HTML without the default companion ZIP')
    p.add_argument('--pathways-rank', default='genus', help='Rank used by PathwayGenie (default genus)')
    p.add_argument('--pathways-dir', type=Path, help='PathwayGenie output folder inside this sample; relative paths are sample-relative')
    p.add_argument("--no-fasta-stats", action="store_true",
                   help="Do not fall back to reading bin FASTAs when a rank has no "
                        "summary.tsv (faster on very large runs).")
    p.add_argument("--apply-split", type=Path, default=None, metavar="TSV",
                   help="Instead of building a report, read a manual_bins.tsv exported "
                        "from the BinaRena tab and write one FASTA per sub-bin.")
    p.add_argument("--split-outdir", type=Path, default=None,
                   help="Destination for --apply-split (default: <input>/manual_bins)")
    p.add_argument("--contigs", type=Path, default=None,
                   help="Contig FASTA used by --apply-split. Defaults to "
                        "final/assembly/consolidated_contigs.fasta, else "
                        "megahit/final.contigs.fa.")
    return p.parse_args()


def main():
    args = parse_args()
    root = args.input
    if not root.is_dir():
        raise SystemExit(f"Not a directory: {root}")
    layout = RunLayout(root, args.bin_set)

    if args.apply_split:
        outdir = args.split_outdir or (layout.root / "manual_bins")
        return apply_split(layout, args.apply_split, args.contigs, outdir)

    if not layout.bins_dir.is_dir():
        raise SystemExit(
            f"No bins directory under {layout.base}. Point -i at a MetaHopper run "
            "directory (the one containing bins/, classification/, prodigal/)."
        )
    out_path = args.output or (layout.root / "metahopper_report.html")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(build_report(layout, args))
    size_kb = out_path.stat().st_size / 1024
    print(f"Wrote {out_path} ({size_kb:,.0f} kB)", file=sys.stderr)
    if not args.skip_portable:
        from helper_script.metahopper_package import create_package
        try:
            create_package(layout.root, out_path, graph_max_nodes=args.graph_max_nodes,
                           log=lambda message: print(message, file=sys.stderr))
        except (OSError, ValueError, TypeError, KeyError) as exc:
            print('Portable package not created: ' + str(exc), file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


