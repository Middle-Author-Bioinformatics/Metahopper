# MetaHopper Lean 2.2

MetaHopper assembles or accepts a short-read metagenome assembly alongside reads,
classifies contigs, writes taxonomic partitions, and attempts guarded Unicycler
reassembly at one rank. The HTML report supports manual bin curation, source
assembly-graph inspection and optional per-bin Bakta annotation summaries.

Taxonomic bins can contain several genomes or strains. Neither a bin label nor an
annotation establishes that a bin is a pure, complete genome.

## Install and keep the modules together

Keep a complete checkout of the active pipeline modules together. The report also
reads its adjacent browser JavaScript, theme, figure and control files, including
`metahopper_report_controls.py`, `.js`, `.css`, and `metahopper_run_info.py`.
Updating only the report entry point is insufficient. Do not replace your working
`config.json` with the example configuration.

The main pipeline requires Python with numpy, scikit-learn and pysam, plus fastp,
Prodigal, DIAMOND and BWA. MEGAHIT is required unless an assembly is supplied.
Default stages also use Tiara, phyloFlash and its database, Unicycler and minimap2.
Inspection uses Bowtie2 and samtools. Reference trees additionally use MAFFT and
IQ-TREE. CheckM and Bakta are optional stages with their own prepared databases.
The report, graph catalogue and annotation orchestration modules use the Python
standard library; external Bakta still requires its own installed dependencies.

## Main workflow

```bash
python metahopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -c config.json -o sample_metahopper -t 24 --memory 128
```

Supply `--assembly assembly.fasta` to skip MEGAHIT. Add
`--assembly-graph assembly.gfa` (or `.gfa.gz`) to retain its matching source graph
for the interactive report. A graph requires its matching `--assembly` FASTA.
Reads are still required by the
main workflow. `--skip-reassembly` skips Unicycler but still produces `final/`.
`--skip-phyloflash`, `--prefilter none`, and `--inspect off` disable the corresponding
optional stages. `--checkm` enables final-bin quality assessment.

The default partitions are phylum, class, order, family, genus and species. Bins
without sufficient rank resolution receive higher-rank fallback names; small
bins merge upward. Reassembly uses genus by default. The candidate must retain
at least 95% of original sequence at 95% identity, have 95-125% of original total
length, and reduce contig count by at least 10% or increase N50 by at least 20%.
Otherwise original contigs are kept. Final taxonomy is inherited rather than
searched again with DIAMOND.

## Existing output directories and completion logs

Repeating a command with an existing `-o RUN` now automatically checks completion
records and reuses successful stages with matching inputs, settings and outputs.
You can also restore a run's saved arguments with:

```bash
python metahopper.py --resume RUN
python metahopper.py --resume RUN --annotate bakta --annotation-rank genus -t 24
```

Explicit options supplied with `--resume` now override saved arguments. A flag
such as `--checkm` can therefore add an optional stage without rerunning completed
assembly or classification. Use the standalone report command below when only
the HTML needs refreshing.

The parent output directory contains two small status files:

| File | Contents |
| --- | --- |
| `pipeline.log` | Append-only text timeline: step, time, running/completed/reused/failed/skipped state |
| `pipeline_status.json` | Current step, overall run status and the latest state of each step |

For example, `tail -n 20 RUN/pipeline.log` shows recent progress while a run is
active. Detailed tool logs remain in `logs/`; successful output metadata and
settings are retained under `work/checkpoints/`.

Reuse covers QC, assembly, Prodigal, Tiara, DIAMOND, taxonomy voting, coverage/read
pool mapping, preliminary bins/ordination, each reassembly candidate, consolidated
final-bin work, CheckM, inspection and Bakta's per-bin cache. Failed or interrupted
steps retry. A failed reassembly preserves its recruited reads for retry; pools
already removed after completed candidates do not trigger remapping. Missing
pools needed by unfinished candidates are regenerated. The HTML is always rebuilt.

Older runs can reuse compatible success checkpoints. A saved completed
`run.json` plus the required outputs can also verify older binning/final-bin and
CheckM stages that did not have individual checkpoints. Plain output directories
and free-text tool logs alone are not treated as proof of success. Stages without
a verifiable completion record rerun once and receive the new records.

To recompute all **enabled** stages, bypassing completion and per-bin caches:

```bash
python metahopper.py --resume RUN --force-overwrite
```

The flag applies only to that invocation. Input checks use paths, sizes and
nanosecond modification times, plus relevant settings and database/version
metadata; large FASTQs/databases are not hashed in full. Bakta additionally hashes
bin FASTAs. If files or software were edited in place while preserving those
identifiers, use `--force-overwrite`.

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

## Fix colors and add graph review to an existing run

Replace the scripts, then regenerate the report on the server containing the
run's actual files:

```bash
python /path/to/Metahopper/metahopper_report.py \
  -i /path/to/APHALN_SEG35A-5
```

No assembly or DIAMOND rerun is needed. The updated report preserves the plotted
data, uses the same opaque colors for dots and legend entries, and offers every
category in an expandable legend. Colors remain stable when filtering. Manual
assignments no longer silently replace taxonomy colors: select **Manual sub-bin**
in **Colour by** to view those assignments.

Lasso contigs in BinaRena and click **View assembly graph**. The dialog displays
selected segments and zero, one or two links of neighbouring context. It supports
pan, zoom, node dragging, hover details and SVG export. Grey nodes are context;
hatched nodes belong to selected contigs with conflicting colors. Links retain
GFA orientation, and jump records are dashed. Layout positions do not represent
genomic distances.

Node lengths are linearly proportional to segment bp within the displayed view.
Node thickness uses square-root-scaled coverage (GFA `dp`/`DP`, otherwise the
mapped read depth of an equally long, single-segment report contig). Zero is a
valid measurement; missing coverage is explicitly labeled and uses minimum
thickness. Whole-path coverage is never assigned to individual segments, and
`KC`/`RC` counts are not presented as depth. Connector width uses the lower of
its endpoint coverages as a visual cue, **not measured link support**. Hover or
keyboard focus shows length, coverage and its source next to the node; the
former click-to-detail panel below the plot has been removed.

Click nodes to toggle export selection; selected nodes have an orange outline
and a count in the toolbar. Dragging moves a node without selecting it. **Select
all nodes** and **Clear node selection** act on the displayed graph. Export
selected nodes as TSV (graph, segment, bp, coverage, coverage source and report
contig IDs) or FASTA. FASTA contains exactly the selected source segments, in
source orientation; it does not silently expand them to whole report contigs.
Headers retain the source graph and segment ID so numeric IDs shared by separate
graphs stay distinct.

FASTA export reads the sample's published GFA, including gzip, or a local GFA
associated with the source dropdown. An equally long report contig mapped to
exactly one segment can also supply its sequence, with reverse-complement
handling. Multi-segment paths and neighbour-only segments require source
sequences. For large graphs published as download-only assets, download the
source and choose it under **Local source graph for FASTA export**; it is read
locally in a stream. Missing sequences (`S ... *`), invalid lengths or unavailable
source files produce an explicit error and no incomplete FASTA download.

In BinaRena, click the magnifying-glass **Zoom** button to enable scroll zoom at
the cursor and drag to pan. Click it again to lasso at the current zoom level.
**Fit plot** resets the viewport without clearing selected contigs or manual
assignments. Axis, scale and filter changes fit their new data; colour changes
preserve the viewport. Normal scrolling is preserved while zoom mode is off.

### Graph sources and mappings

Graph generation uses GFA1 `S`, `L`, `J`, `P` and `W` records. Unsupported record
types are counted and reported. GFA2 is rejected. Source files are kept separate;
segment `1` in Sodalis is never confused with segment `1` in another source graph.

For final reassembled contigs, the report reads
`final/assembly/contig_provenance.tsv`, the source bin's `assembly.fasta`, and
`reassembly/<rank>/<bin>/assembly.gfa`. New runs also preserve
`contig_graph_aliases.tsv`, recording original Unicycler identifiers before
renaming. Older runs can be mapped by a unique exact segment sequence match on
either strand. Duplicate sequence matches remain ambiguous; contig-number order
is never used as evidence of a mapping.

Original fallback contigs need their preliminary graph. A GFA from a rejected
candidate is not used as the graph of the original final sequence. For supplied
assemblies, new runs can retain a matching graph with:

```bash
python MetaHopper.py --assembly assembly.fasta --assembly-graph assembly.gfa \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -c config.json -o sample_run
```

For an existing run, pass `--graph preliminary.gfa` to the report generator.
Missing graph files, unsupported mappings and ambiguous matches are reported
explicitly. A FASTA alone cannot supply assembly links. Exact sequence recovery
does not handle rotated circular sequences or reconstruction from unnamed graph
paths; those cases need preserved identifiers or an explicit named path.

The graph catalogue contains topology and metadata, not nucleotide sequences.
Graphs are embedded automatically up to 200,000 segments per source and 32 MB of
combined JSON. The interactive view defaults to 500 nodes and refuses to drop
selected segments silently. A context neighbourhood may be explicitly truncated.
Larger or separately transferred catalogues can be loaded locally in the dialog:

```bash
python metahopper_graph.py -i /path/to/RUN --bin-set final
# Writes RUN/assembly_graphs.final.json
```

Use a catalogue from the same run and bin set. The viewer checks run names and
available contig lengths. `--skip-graphs` omits automatic graph embedding, and
`--graph-max-nodes` adjusts the per-source import limit.

## Compact refinement and CheckM results

The Bins table includes a short refinement summary with the recorded outcome,
contigs before/after, and absolute and percent size change. It uses displayed
final-bin metrics rather than substituting candidate-assembly statistics.
Provenance identifies bins containing accepted reassembled sequence, including
bins renamed or regrouped at the final stage. The detailed candidate audit files
remain on disk; there is no separate Expansion tab.

When available, CheckM completeness, contamination and strain heterogeneity are
shown in the Bins table. Scores are read from each rank's summary and can fall
back to the selected bin set's checkm.tsv using rank-qualified bin IDs. Missing
scores remain NA. A missing contamination score is not treated as a zero or a
quality pass. New runs still require --checkm to perform CheckM assessment.

## Optional Bakta annotation

Bakta targets bacterial genomes and plasmids. This module processes bacterial bins
at one rank, skips literal Unclassified and domain-only catch-all bins, and skips
bins with conflicting or non-bacterial domain calls. Unresolved contigs may remain
within a bacterial taxonomic group; inspect the recorded bacterial fraction and
bin composition before interpreting functions as one organism's capabilities.

Add the standard prepared Bakta database to your existing configuration:

```json
{
  "bakta_db": "/data/databases/bakta/db",
  "bakta_args": ["--skip-plot"]
}
```

These are additions to the complete existing JSON object. They do not replace
`diamond_db`, `taxdump` or your other settings. To invoke Bakta in a separate
conda environment, merge this entry into `tools`:

```json
"bakta": ["conda", "run", "--no-capture-output", "-n", "bakta_env", "bakta"]
```

### Annotate an existing run

```bash
python /path/to/Metahopper/metahopper_annotate.py \
  -i /path/to/APHALN_SEG35A-5 -c /path/to/config.json \
  --rank genus --bin-set final -t 24
```

This requires only Bakta and its prepared database, not a repeat of the upstream
analysis. It also refreshes the HTML report. `--bins Sodalis,Symbiopectobacterium`
limits the requested bins; valid existing annotations of other bins are retained.
Changed unselected inputs are labelled stale. `--force` reannotates requested
bins regardless of the successful cache. A six-hour per-bin timeout is the
default; `--timeout-h 0` disables it.

### Annotate during a new analysis

```bash
python metahopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -c config.json -o sample_metahopper -t 24 --memory 128 \
  --annotate bakta --annotation-rank genus
```

Only one rank is annotated, avoiding duplicate annotation across nested taxonomic
partitions. Bins run sequentially using the requested threads. A failed bin is
recorded and later bins continue. The standalone command exits nonzero if a
requested annotation fails; the main pipeline records annotation warnings.

Bakta uses metagenome CDS prediction by default (`--meta`), preserves contig
headers, and does not mark all contigs complete or circular. Use standalone
`--mode single` or main `--annotation-mode single` for single-genome training.
The default translation table is 11, including for Vidania. Nasuia, Zinderia and
Spiroplasma labels provide code-4 hints. Conflicting code hints require explicit metadata.
Verify code choices for your genomes; taxon hints do not prove the genetic code.

For per-bin overrides, add `"annotation_metadata": "annotation_metadata.tsv"`
to the config. Relative database and metadata paths resolve from that config.

```tsv
rank	bin	translation_table
genus	Spiroplasma	4
genus	Sodalis	11
```

Create this as a tab-delimited file.
The bin value is the filename stem, without `.fasta`. An optional `domain`
column can explicitly establish a bin as `Bacteria` when its taxonomy is unresolved.
Codes 4, 11 and 25 are supported. The standalone `--translation-table` or main
`--annotation-translation-table` sets the general default. Managed parameters
cannot be replaced through `bakta_args`; other Bakta options can be supplied as
an array. The standard Bakta database is required now; additional specialist
databases are not required by this integration.

### Outputs and later modules

For final bins, outputs are under `final/annotation/<rank>/`:

| Output | Contents |
| --- | --- |
| `summary.tsv` | Per-bin status, reason, genetic code, sequence size and feature counts |
| `annotation_manifest.json` | Tool/database identity, bin results and module status |
| `<bin>/bakta/annotation.*` | Raw Bakta GenBank, GFF3, proteins, feature DNA, JSON, TSV and other outputs |
| `<bin>/features.tsv` | Normalized contig/locus IDs, feature type, 1-based inclusive coordinates, strand, gene, product and db cross-references |
| `<bin>/result.json` | Input/configuration fingerprint and completed/failed/skipped state |
| `<bin>/modules.json` | Per-bin entry points and status for downstream modules |

The report's **Annotation** tab summarizes actual completed results and links to
files when the full run folder is available. Download links will not work if
only the HTML has been uploaded to a report hosting service.

The cache considers input bytes, Bakta version, command prefix, database version
metadata, selected code, mode and extra options. Database content is not hashed
in full; use standalone `--force` (or main-pipeline `--force-overwrite`) if a database was changed in place without updating its
version metadata. Previous successful outputs remain available until a new
annotation completes, while a failed rerun is marked failed rather than current.

Pathway reconstruction, BGC detection and a dedicated virulence screen remain
`not_run`, with no fabricated zero counts. Future modules can consume the same
`.faa`, `.gbff`, coordinates and locus IDs through `modules.json`. Bakta's own
expert annotations are retained in its raw output; they are separate from a
future dedicated screening workflow.

## Update CheckM and reports for existing samples

`MetaHopper.py` runs CheckM only when `--checkm` is selected. The batch wrapper
enables it by default. Generating or publishing HTML imports saved quality
results; it does not launch CheckM. Quality values belong to a specific rank/bin:
a genus-only assessment does not supply phylum or family scores.

For completed sample directories with saved final genus bins:

```bash
conda run --no-capture-output -n metahopper-lean \
  python ~/bin/MetaHopper/metahopper_postprocess.py \
  --source /data/samples -c ~/bin/MetaHopper/config.json \
  --checkm-only --skip-report -t 24 --memory 64
```

This uses `tools.checkm` from the config, including a command prefix such as
`["conda", "run", "--no-capture-output", "-n", "checkm_env", "checkm"]`.
It runs/reuses CheckM on final genus bins, preserves scores at other ranks, and
does not run QC, assembly, NR DIAMOND, read mapping, Unicycler, Bakta or
PathwayGenie. Matching successful CheckM checkpoints are reused. Progress is
recorded in `postprocess_status.json` and `postprocess.log`. Existing bin FASTAs
are checked for changes before and after processing.

Use `-i /data/samples/Sample01` instead of `--source` for one sample, or repeat
`--sample Sample01 --sample Sample02` with `--source`. Samples run sequentially;
failures are reported without discarding successful updates. `--skip-report`
defers presentation/graph processing to the publisher so it happens once. Omit
it to regenerate local HTML immediately. Run the updated viewer publisher
afterward, with the correct project prefix, to refresh HTML and publish the
sample assets and taxonomic search index.

The Bins table hides generic Unclassified/Unbinned/Unassigned buckets while
retaining domain assignments such as `unclassified_Bacteria`. The assembly
partition figure includes every base of the full displayed assembly once at the
selected rank; black is unbinned sequence. It stays complete during a taxon
search. Inconsistent membership is reported instead of drawing an incorrect
partition. Bin size and N50 use log10 axes; CheckM values remain in the table.

## Comparative gene-content matrices

`metahopper_gene_content.py` is an optional postprocessor for paper-style
gene-content matrices: genes across columns, genomes/bins down rows, and colours
for functional categories. It runs on saved outputs and never repeats assembly,
classification or annotation. This creates a separate cohort report; it does not
change the per-sample metahopper-live report or publish the cohort automatically.

Import the published SymCap-format table directly:

```bash
python metahopper_gene_content.py \
  --symcap-table /path/to/Sulcia_genome_contents_table.csv \
  --exclude-trna --exclude-uncharacterized \
  -o Sulcia_gene_content --pdf --png
```

The required leading CSV columns are `gene_name,gene_type,funct_category`,
followed by one column per genome. `Functional`, `Putative`, `Pseudogene` and
`Absent` are preserved as the source's classifications. Blank cells mean **not
assessed**, not absence. Integer tRNA copy counts are preserved. The publication's
trailing empty CSV column is accepted; unknown statuses and duplicate IDs fail
explicitly. Both filters are optional and exclude only their stated feature
types/categories. The examples remain the publication's data, not results for
your own metagenomes.

Compare saved, current MetaHopper annotations across samples:

```bash
python metahopper_gene_content.py \
  --source "$HOME/Jagiellonian/Phoridae" --rank genus --bins Wolbachia \
  -o Wolbachia_gene_content --pdf
```

Alternatively repeat `--run /path/to/sample_run` for selected runs. `--bins`
accepts comma-separated exact bin filename stems. Compare a single lineage when
interpreting gene-content differences; broad taxonomic bins can contain multiple
genomes or strains. Only annotations passing the report's source-bin freshness
check contribute calls. Missing, failed or stale annotations stay **not assessed**.

The annotation-only mode uses **exact gene symbols**, not newly computed
orthogroups or homology. It labels calls **Detected**, **Flagged pseudogene**,
**Uncertain / partial**, or **Not detected**. A gene name does not establish
function, and a missing annotation does not establish gene absence. It does not
perform SymCap's curated six-frame/HMM searches, rescue missed ORFs, or infer
ancestral losses. Those are separate analysis steps for fast-evolving symbionts.

By default the named-gene union supplies columns. For a fixed assay, pass
`--panel panel.tsv` with columns `gene_name`, `gene_type` and `funct_category`
(only `gene_name` is required). The panel controls names and categories, not
homology thresholds. `--order source` preserves input order; the default groups
genes by functional category. Gene symbols and source category spellings are
preserved.

Outputs: `gene_content.html` (gene/genome/category filters and evidence tooltips),
`gene_content.svg` (editable vector), `gene_content.tsv` (per-cell evidence), and
`gene_content.json` (source calls and bin metrics). Keep the files together so
the HTML's full-SVG and evidence-TSV download links work. Optional `--pdf` and
`--png` require matplotlib; the standard outputs use Python's standard library.

Related analysis targets from the planthopper paper include genome-size/GC/CDS
scatterplots (Fig. 2), category and per-gene retention summaries (Fig. 3), and
gene-by-sample plots coloured by contributing symbiont (Fig. 5). These are not
inferred by this first matrix exporter. In particular, phylogenetic gene-loss
reconstruction needs an explicit tree and evolutionary model, and complementary
gene content does not by itself demonstrate metabolite exchange.

## Validation

```bash
python -m unittest discover -p 'test_metahopper*.py' -v
node test_report_frontend.cjs /path/to/metahopper_report_updated.html
node test_bin_figures.cjs
node test_pathway_browser.cjs
node test_report_controls.cjs
python -m unittest test_run_info
python -m unittest test_graph_coverage
node test_graph_interactions.cjs
python -m unittest test_gene_content
node test_gene_content_browser.cjs
```

The Python suite exercises graph parsing, provenance, exact/reverse-complement
matching, ambiguous and missing graphs, code handling, caching and per-bin failure
isolation with a fake Bakta executable. JavaScript tests exercise report logic
with a DOM/canvas harness and the supplied 13,375-contig report. A simulated full
pipeline exercises automatic reuse, missing outputs, failed-step retries, legacy
checkpoints and force overwrite without executing real aligners/assemblers. These checks do
not constitute execution of real Bakta, biological validation, or browser visual QA.

Primary specifications: [GFA1](https://gfa-spec.github.io/GFA-spec/GFA1.html) and
[Bakta](https://github.com/oschwengers/bakta).
