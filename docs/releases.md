# Version history

## Unreleased — helper scripts in one directory

Keep the main `python MetaHopper.py` command. Standalone commands now live in
`helper_script/`; update older `helpers/` or root-level command paths. Internal
modules and report assets are grouped under `helper_script/_internal/`, and
regressions under `tests/`. Wrappers, imports and documented commands use the new
paths. Removed retired pipeline snapshots and unused one-off files; no analysis
flags or saved result layouts have changed. See [helpers](helpers.md).

## Unreleased — simpler portable export

Portable ZIP generation has no configured size ceiling or size option. It
compresses all included results automatically, retaining integrity checks and
preserving an earlier archive if export fails. See [portable sharing](sharing.md).

## 1.226 — host read subtraction and documented quality scope

Adds optional `--host FASTA` subtraction after QC, before MEGAHIT, with paired and
single stream retention, an optional unmapped-partner rescue policy, shared locked
index caching, compatible checkpoints and portable provenance. No host subtraction
runs by default. See [host filtering](host-filtering.md).

Documents why full pipeline CheckM results can span all requested ranks while
saved-final postprocessing assesses genus only and preserves existing other-rank
scores. Analysis defaults are unchanged; the main CLI still takes one library,
and the manifest batch helper forwards host options.

## 1.225 — read retention and portable results

Paired fastp QC now merges supported overlaps, keeps passing orphans, and carries
disjoint paired/single streams into assembly, mapping, inspection and reassembly.
The minimum retained length is configurable (50 bp by default); quality filtering
is retained. QC policy/checkpoints are versioned, so old QC output is not adopted
as proof of the new policy. See [read QC](read-qc.md) before resuming an old run.

Report generation creates a results-only ZIP with a 1000 MB compressed default
limit, bin FASTAs, graph sources, linked annotation and provenance. Gene and
pathway dialogs add copy and NCBI BLAST controls. BinaRena adds explicit zoom buttons and Clear
selection. Graph components can be explored independently. An experimental,
bounded k-mer recruiter is available only for explicitly named bins.

## 1.223 — pre-shipment version standardization

This documentation update establishes the requested **1.XXX** version format.
The previous internal runtime label was **2.2.3**; 1.223 established the identifier
for the current development code, not a downgrade of its analysis methods.
Historical 2.x labels remain in the changelog and old run manifests. No old
results are relabeled or automatically rerun.

The current checkout includes:

- Compatible stage reuse and resume, completion/status logs and explicit force
  controls; standalone postprocessing on saved final bins.
- A three-tab report with shared rank search, retained-assembly/contiguity figures,
  reset/back controls, theme support and run-info/log downloads.
- Source GFA1 retention, MEGAHIT overlap-graph export/recovery, scalable catalogues,
  length/coverage graph styling, hover details and selected-node TSV/FASTA exports.
- BinaRena lasso, manual sub-bins, wheel zoom/pan and fit controls.
- Per-bin Bakta annotation, freshness checks, explicit genetic-code metadata and
  Vidania's standard-code default of 11.
- Bundled PathwayGenie with component evidence, target-panel/route distinctions,
  missing/review-hit reporting and per-bin caching.
- A separate comparative gene-content matrix exporter with source evidence,
  editable SVG, TSV/JSON, and optional PDF/PNG.
- A structured manual, base Conda specification, documentation build checks and
  Read the Docs configuration.

`python MetaHopper.py --version` reports the active runtime identifier. Record
`git rev-parse HEAD` as well: development commits between releases can differ
while sharing a version. Scientific results retain their recorded provenance.

## Historical internal versions

The [original changelog](https://github.com/Middle-Author-Bioinformatics/MetaHopper/blob/main/CHANGES.md)
preserves the earlier internal 2.x descriptions. Historical statements describe
those snapshots and may have been superseded. This manual documents the current
1.226 behavior.

## Release practice

Remain on 1.XXX during pre-shipment development; choose a new identifier when
cutting the next release. Update the runtime constant, CLI description, README,
MkDocs site name, manual landing page and this history together. Create a tag
only for a deliberate release. Building or merging documentation does not itself
publish a software release.
