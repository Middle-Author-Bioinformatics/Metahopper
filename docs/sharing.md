# Share a portable report

MetaHopper 1.225 creates **`RUN/metahopper_portable.zip`** alongside the HTML
report. Recipients extract it and open `metahopper_report.html`; they need no
MetaHopper installation, AWS credentials, account or local web server.

## Create or refresh the ZIP

Normal pipeline report generation creates it automatically. For an existing run,
update the complete checkout and regenerate the report from saved results:

```bash
conda activate metahopper-lean
python "$HOME/bin/MetaHopper/metahopper_report.py" -i /path/to/RUN
```

This refreshes HTML/graph presentation and packages saved results. It does not
rerun QC, assembly, DIAMOND, annotation, pathway searches or model inference.

To package an already current HTML without rebuilding it:

```bash
python "$HOME/bin/MetaHopper/metahopper_package.py" -i /path/to/RUN
```

Use `--skip-portable` with the pipeline/report generator to produce HTML alone.
AWS publication stages HTML separately and skips rebuilding the local ZIP.

## What is included?

| Included | Purpose |
| --- | --- |
| Standalone HTML, embedded annotation/pathway evidence and UI code | Dashboard browsing |
| Matching retained-assembly FASTA | Selected-contig and manual-bin sequence exports |
| Every report bin FASTA at every available rank | Downloadable bins; original run-relative links preserved |
| Graph catalogue and every referenced source GFA | Graph exploration, neighbour-node and selected-segment sequence export |
| Linked annotation files and saved annotation/pathway results | Protein, gene, features, GFF/GenBank and original-result downloads when present |
| Run settings/status, combined saved logs, QC reports/read manifest and inspection summaries | Provenance and review |
| Saved AI summary, when present | Separate measured summary and reviewed model output |
| `portable_manifest.json` and `README.txt` | File sizes/checksums and opening instructions |

Raw/trimmed reads, BAM/SAM files, indexes, databases, environments and analysis
working directories are excluded. Source files in the run are not deleted or
rewritten by compression. Packaging refreshes the small report-support provenance
files and writes `portable_package.json` with the export outcome.

Assembly/bin and source-graph checksums bind the package to the HTML's sequence
provenance. If those files changed after report generation, regenerate the HTML;
the exporter refuses to mix old displayed results with new sequences.

The catalogue contains topology/mappings, not DNA. Full source GFAs are retained;
no graph edges or sequences are silently pruned to meet a size limit. If the run
never had a usable graph or a source stores `S ... *`, packaging cannot invent it.
An externally referenced graph must first be retained inside the run and the
report regenerated; the exporter rejects paths/symlinks outside the run.

## Opening and exporting locally

1. Extract the **whole** ZIP into a folder. Do not open just the HTML from inside
   an archive preview.
2. Open `metahopper_report.html`. Bin FASTA, annotation and log download links
   point to the accompanying relative files.
3. Click **Open companion folder** and choose that extracted folder once to
   enable automatic local graph/sequence exports. Browsers require users to
   grant access to local files; no network upload occurs.
4. Alternatively choose the matching assembly FASTA or source GFA through the
   individual file pickers. Large files are read as local streams for export.

Keep the folder structure intact. The assembly picker currently needs a plain
FASTA; it is compressed during ZIP transfer and extracted ready for use. Gzip
GFA input needs browser `DecompressionStream` support, or prior decompression.

Copy buttons work locally, with a clipboard fallback where supported. **BLASTP**
and **BLASTN** need internet and transfer only the sequence whose button you
clicked to NCBI's editable search form. They do not automatically start a search.
The live dashboard also needs the matching metahopper-live update for its scoped
BLAST bridge; the report iframe retains its network isolation.

## Size limit and compression

The default limit is **1000 MB of compressed ZIP bytes** (1 GB decimal), including
the archive directory. The actual size is measured. An oversized or incomplete
package fails explicitly; bins/graphs are never silently dropped. The HTML and
scientific outputs remain available. Check `portable_package.json` before
sharing; after a failed export an older ZIP may still exist and is labeled as an
earlier successful deliverable.

If a specific delivery needs a different limit, pass `--portable-max-mb 1500`
to the report generator, packager or pipeline. This changes the export ceiling,
not analysis results. For a deliberately larger hosted delivery, use the normal
S3 viewer instead of removing files from a promised complete package.

There is no fixed compression ratio. Source graphs and embedded feature sequences
can dominate. A 100 Mbp assembly is about 100 MB of uncompressed DNA plus headers.
Keeping per-bin downloads for six ranks repeats much of that DNA six times;
ZIP compresses each member independently. The exporter keeps those files because
working bin downloads are part of the deliverable.

This results-only package is not a resumable analysis backup. Keep the full run
on the server under your retention policy. Saved settings/logs can contain
internal paths, so review the intended client-facing provenance.
