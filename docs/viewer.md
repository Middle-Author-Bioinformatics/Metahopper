# Using the interactive report

For offline sharing, required sequence/graph files, and package-size tradeoffs,
see [Share a portable report](sharing.md).

Sequence dialogs provide **Copy protein / BLASTP** and **Copy nucleotide / BLASTN**
under the corresponding sequence. BLAST opens NCBI's search form with that query;
it requires internet and sends only the sequence selected by the click. Missing
sequences disable their actions. The same controls are available for PathwayGenie
protein details. BinaRena provides explicit **Zoom in**, **Zoom out**, **Fit plot**
and **Clear selection** buttons; clearing selected dots preserves manual bin
assignments, filters and the current zoom.


## Report navigation

The report has exactly three tabs: **Bins**, **BinaRena**, and **Annotation**.
Bins opens first with the bin table above the assembly-partition and log-scale
contiguity figures. The rank selector starts at Phylum and offers one rank at a time;
there is no combined all-ranks view. If Phylum was not produced, the highest
available rank opens instead. Backend inspection and detailed audit files remain
available in the run directory.
Use **Search taxonomic name** above the Bins table to find matching bin names
at the selected rank. Matching ignores capitalization and treats spaces
and underscores alike; partial names work. Each matching row retains its rank,
size, contig statistics, CheckM scores when available, and refinement summary.
One **Taxonomic rank** selector controls the table, local name search and both
plots, from Phylum through Species when available. Both plots name the rank in
their titles. The partition stays complete while name searches narrow the table
and contiguity plot. In the updated web dashboard, the dashboard's rank selector
replaces this local control and also sets the rank for cross-sample search.
The partition uses the full report width and expands to fit its diagram, without
an internal vertical scrollbar.
An assembly-scope label identifies the actual source FASTA. Final consolidated
reports say **Retained assembly**: totals exclude removed host and other filtered
contigs and include any accepted reassembly. These totals are not the initial
host-inclusive assembly size or read abundance. Reports using the initial FASTA
say **Initial assembly**; unknown sources say **Displayed assembly**. The partition
total and source node use the same label. No sequence totals are changed by this
presentation clarification.
**Clear**, Escape, or deleting the query returns the table to that selected rank.
No matches are shown explicitly. Annotation rows are marked
stale if their source bin changed or disappeared since annotation.

The Annotation tab has smaller **Genes & proteins** and **Pathways** sub-tabs.
Section controls and counts replace instructional paragraphs. Gene features
remain searchable by bin, type and category. Flagged pseudogenes have red locus
and gene labels plus a Pseudogene tag; their flags remain in details and TSV
exports. Feature type counts appear in a compact table, without protein-category
bar charts. Annotation always describes the rank actually annotated.
If a rank summary is missing or incomplete, the report can recover entries from
saved per-bin `result.json` records. Completed entries still require a matching
current-bin sequence hash; stale genes are not embedded. This recovery reads
existing outputs and does not run Bakta. Publishing alone cannot supply Bakta
annotations that have never been generated.

Pathways shows panel coverage and one **HMM hits & missing components** table.
Its default view combines accepted hits with recorded missing components. The
filter can isolate accepted hits, missing components, all hits, or review hits.
All analyzed bins are visible, including zero-coverage bins. **Reset filters**
clears bin/pathway selections, search and hit filters, restoring the full overview.
**No hits** means no model evidence was recorded for that component; **No accepted
hit** and **Candidate only** retain evidence that did not pass acceptance.
Fusion-only panels use **No fusion hit**, rather than claiming a gene is absent.
Unmeasured components remain in Panel genes and are not labeled missing. Failed
and stale bins do not contribute negative calls. Missing rows are included in the
filtered HMM TSV with empty protein, coordinate and score fields. **Panel genes** links open the
configured genes/components and their HMM accessions, including unmeasured steps.
Three filtered TSV downloads cover the pathway summary, HMM hits and panel gene
definitions. Protein details and sequences open from the hit table. Original
PathwayGenie files, component evidence and neighborhood results stay in the run
directory; the report omits their separate tables and exhaustive file browser.

Reports follow the system light/dark preference when opened standalone. The live
dashboard’s persistent theme choice controls the hosted report, including canvas
labels, SVG figures, tables, status badges and sequence dialogs. Regenerate and
republish existing reports to embed component states and the new report styling;
this reads saved outputs and does not rerun annotation or HMM searches.

## Report navigation and run downloads

One prominent **Reset filters** button clears the report's searches, bin/category
filters and temporary contig selection while keeping the selected taxonomic rank
and all manual bin assignments. **Back** restores the previous filtered view,
including tabs, contig selection and scroll position; it can also undo a reset.
Changing rank starts a new navigation history. **Download features** groups the
filtered feature TSV and protein/gene FASTA exports in one menu.

The contiguity plot shows bin name, rank, size, N50, contig count, GC, and available
CheckM completeness/contamination on hover or keyboard focus. Selecting a point
opens that bin in the table. Repeated counts, source paths, category shortcuts,
local JSON import and command-parameter lists are omitted from the presentation;
data and scientific warnings remain intact. Pagination appears only when needed.

Report generation writes `report_support/run_info.json` and
`report_support/full_run.log`. Run info includes saved pipeline, annotation and
PathwayGenie settings/status records, plus a source-file checksum catalog. The log
combines the complete saved pipeline, postprocessing and tool logs in this sample,
including `logs/commands.jsonl`, without truncation. Missing/deleted logs and
terminal output never saved by the pipeline cannot be reconstructed. The log link
is omitted when no saved execution logs exist. These files are regenerated from
saved outputs; generating them does not rerun scientific stages or edit inputs.

The live publisher stages both files under the same private sample asset rules as
FASTA/annotation downloads. Update both repositories and republish to add these
downloads to existing reports. The viewer can apply navigation, hover and visual
cleanup to recognized older reports before their HTML is republished.
