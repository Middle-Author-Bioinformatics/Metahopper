# Share a portable report

Recipients do **not** need MetaHopper, Conda, AWS credentials or an Insider app
account to open a standalone `metahopper_report.html`. For sequences and original
files, share a results-only folder with the HTML, then compress that folder for
transfer. Extract the archive before opening the HTML.

## What is the smallest useful package?

| Deliverable | Files to retain | What works offline |
| --- | --- | --- |
| Dashboard only | `metahopper_report.html` | Embedded tables, BinaRena, annotation/pathway evidence and embedded graph topology; not every original-file download |
| Graph and sequence exploration | HTML, matching retained-assembly FASTA, graph catalogue and referenced source GFAs containing segment sequences | Above, plus local catalogue loading, manual-bin FASTA export and selected graph-node FASTA export through file pickers |
| All report-linked downloads | Above, plus per-rank bin FASTAs, linked annotation files and `report_support/`, preserving their run-relative paths | Above, plus existing relative download links for the files included |

The practical minimum for sequence exploration is **one matching assembly FASTA
plus graph topology/mappings and source segment sequences**. The JSON graph
catalogue contains no nucleotide sequences. A source GFA is needed to export
neighbour nodes or multi-segment paths that cannot be recovered from a single
mapped report contig. Missing graphs or `S ... *` sequences cannot be recovered
by packaging.

For the normal final report, use
`final/assembly/consolidated_contigs.fasta`, not the original input FASTA: final
contig identifiers may have changed. For preliminary reports, use the matching
preliminary assembly. Keep every source graph used by the catalogue; graph-local
segment identifiers must stay associated with their own source.

Large graph catalogues may not be embedded in the HTML. Include
`assembly_graphs.final.json` (or the preliminary counterpart) and load it in the
graph dialog. See [graph sources and limits](graphs.md#graph-sources-and-mappings).

## Current offline controls

The browser does not automatically read neighbouring files from disk:

1. Open the extracted `metahopper_report.html`.
2. If graph data were too large to embed, select the matching catalogue in the
   assembly-graph dialog.
3. For BinaRena sequence export, choose the matching assembly under **Local FASTA
   (offline)**. This input currently requires an uncompressed FASTA.
4. For graph-node FASTA export, choose each required source under **Local source
   graph for FASTA export**, using its source dropdown. GFA gzip input is
   supported when the browser provides `DecompressionStream`; otherwise extract
   the GFA first.

Per-bin FASTA and original annotation links use run-relative paths. Keep those
files under the same paths beneath the HTML. Source-GFA download buttons and
automatic sample-asset loading currently use the hosted viewer's AWS bridge;
the offline file pickers are the standalone alternative. Copying an S3 asset
manifest beside an HTML file does not recreate that bridge.

For this reason, a folder/ZIP alone is **not** an automatic portable equivalent
of every hosted download interaction. There is currently no dedicated
`export portable ZIP` command or automatic local asset loader. A future exporter
could generate a manifest, select required assets, validate links and report its
compressed size; that functionality is not implied by this guide.

## Keep the transfer compact

Omit raw/trimmed reads, BAM/SAM mappings and indexes, `work/`, database copies,
Conda environments, DIAMOND search intermediates and unused/rejected reassembly
outputs. Retain a GFA even from a folder you would otherwise omit if the displayed
catalogue actually references it. Retain original annotations/pathway outputs
only when you want to deliver those originals; their displayed evidence is
already embedded in the generated HTML.

For a browsing package, one assembly FASTA avoids duplicating the same sequences
at every taxonomic rank. For **all existing per-bin Download links**, keep the bin
FASTAs for every rank the report includes. Omitting them deliberately saves space
but leaves those particular links unavailable; selecting the consolidated FASTA
does not automatically repair those links.

Use ZIP for a convenient single download, or tar.gz to compress similar files
together. ZIP compresses each member independently, so repeated sequences across
rank-specific FASTAs still add size. Keep the assembly FASTA uncompressed inside
the archive so the extracted file works with the current offline FASTA picker.
GFA can remain gzip-compressed when supported by the recipient's browser.

There is **no reliable fixed package size or compression ratio** without measuring
a run. Sequence count, annotation content and especially retained graph sizes
dominate. A 100 Mbp assembly alone is about 100 MB of uncompressed nucleotide
text, plus headers; each full rank adds another copy if its bin FASTAs are kept.
Compression reduces transfer size but does not eliminate large source graphs.
The HTML can also be substantial when many feature sequences are embedded.

After assembling a results-only folder named `Sample01-delivery` in the current
directory, measure the actual deliverable without modifying the source run:

```bash
du -sh Sample01-delivery
tar -czf Sample01-delivery.tar.gz Sample01-delivery
ls -lh Sample01-delivery.tar.gz
```

This is a delivery package, not a resumable analysis backup. Keep the complete
run on the analysis server according to your retention policy. Include
`report_support/run_info.json` and the saved logs when provenance downloads are
part of the delivery; those records may contain internal paths/settings, so
review the intended client-facing contents before sharing.
