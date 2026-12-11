# Comparative gene-content matrices

`helper_script/metahopper_gene_content.py` is an optional postprocessor for paper-style
gene-content matrices: genes across columns, samples/bins down rows, and colours
for gene status, with category strips when supplied. It runs on saved outputs and never repeats assembly,
classification or annotation. This creates a separate cohort report; it does not
change the per-sample reports.

Import the published SymCap-format table directly:

```bash
python helper_script/metahopper_gene_content.py \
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

Compare all eligible genera across saved MetaHopper samples:

```bash
python helper_script/metahopper_gene_content.py \
  --source "$HOME/Jagiellonian/Aphrophora" \
  -o Symbiont_gene_content
```

No genus list is required. A named genus qualifies when **at least one sample has
saved CheckM completeness strictly greater than 20%**. Exactly 20% does not pass;
missing scores do not pass. Quality is read from the same per-rank summaries and
rank-qualified CheckM table used by the main report. Higher-rank fallback names
and unclassified bins are excluded. This is selection on saved evidence, not a
new CheckM run or a claim that the bin is a complete, pure genome.

Each selected genus gets its own matrix and a sidebar entry. All sample rows are
retained for that genus, including lower-completeness instances. Unrecovered bins are labelled **Bin not recovered**, never gene absence. Required
missing/failed/stale analyses stop the export by default (see validation below). The
expandable selection table lists inclusion/exclusion reasons and best scores.
A qualifying genus without named genes in a completed annotation remains listed
with an explanatory empty view.

Alternatively repeat `--run /path/to/sample_run` for selected runs. Optional
`--min-completeness` changes the cohort threshold; `--bins Wolbachia` explicitly
selects named bin stems and bypasses completeness selection, preserving manual
comparisons of reduced symbionts or runs without scores. Automatic selection is
at genus rank; another rank requires explicit `--bins`.

## Two evidence sources

Each genus has two selectable views, generated automatically from saved results:

| View | Columns and calls |
| --- | --- |
| **Bakta annotations** | Exact gene-name matches, with recorded pseudogene and truncated-feature flags |
| **PathwayGenie HMMs** | Configured pathway components and accepted/review HMM evidence from saved PathwayGenie tables |

Switch sources above the matrix. The HMM view does not match Bakta gene names or
infer pseudogenes from HMM scores. It preserves model accessions, hit status,
specificity, scores, E-values, coverage and source component states in hover and
pinned evidence. Shared-family matches are not promoted to demonstrated enzyme
function. The matrix uses a **common fully assayed component set** across recovered,
current bins. Components outside a sample's panel, reactions with no sufficiently
specific model, and fusion-only assays are excluded from the matrix and listed
under **assay limitations** with the original evidence. This preserves the limits
of the saved panel without plotting unmeasured reactions as gene calls. The
per-genus JSON retains the excluded component list and reasons.

**No qualifying HMM hit** means that a component was assayed but no accepted hit
was found. It is a completed search result, not a missing file or confirmed gene
absence. Candidate/review hits stay separate. Current bin checksums must match
the recorded PathwayGenie inputs.

## Validate saved analyses before exporting

Validation runs automatically before a saved-run export. It checks **every
recovered named genus in every discovered sample**, including genera that do not
pass the completeness threshold, for:

- A bin FASTA and a valid saved completeness score for automatic selection.
- Completed Bakta results matching the current bin's input checksum, plus readable
  annotation evidence.
- Finished PathwayGenie results, current bin checksums, required evidence tables
  and configuration, per-bin success, expected component/pathway rows, and
  consistency between accepted HMM hits and component states.

Sample folders with `run.json` are discovered even if they have not reached the
final-bin stage. Samples with no bins at the requested rank are errors. A FASTA
listed in a bin summary but missing on disk is an error. A genus that was not
recovered in another sample is an expected empty row. An explicit non-bacterial
Bakta scope skip is accepted only when its saved input checksum is current;
other skipped or stale annotations need attention. Generic catch-all bins are
outside this gene-content audit. Explicit `--bins` bypasses completeness
selection and its score requirement, but does not hide gaps in other named bins.

The exporter writes `analysis_validation.tsv` and `analysis_validation.json`,
lists errors in the terminal, and **exits unsuccessfully without generating or
refreshing the dashboard** if required analyses are missing, failed, stale or
inconsistent. An older dashboard in the output folder stays unchanged. The audit
checks the saved inputs needed for these matrices; it does not certify every
upstream pipeline stage, independently validate CheckM's input provenance, or
establish genome completeness/biological absence.

Run the audit alone, without creating figures:

```bash
python helper_script/metahopper_gene_content.py --source . --check-only -o Symbiont_gene_content
```

Complete the specific analyses listed in the TSV, then repeat the normal export
command. The checker never starts assembly, Bakta, CheckM or HMM searches.
[Annotation](annotation.md), [CheckM](usage.md) and [PathwayGenie](pathways.md)
describe the respective saved-run operations. A missing or insufficiently
specific HMM profile is a library limitation; repeating the same search cannot
supply it. An older standalone HTML cannot supply missing raw evidence.

For an intentional partial comparison, `--allow-incomplete` explicitly bypasses
the validation failure. Its HTML carries a prominent **INCOMPLETE ANALYSES**
banner and the full audit. Missing results stay unavailable, not negative calls.
`--check-only` still returns a failure when errors exist, even with this override.
The generated dashboard embeds the audit so colleagues can inspect what was
checked.

## Reading and exploring the matrix

- **Teal:** a matching named annotation was detected.
- **Gold:** all matching copies carry saved pseudogene flags.
- **Purple:** only partial/truncated or pseudogene copies were found.
- **Light grey:** no exact gene-name match in a current annotation (**Not detected**).
- **Very light grey:** **Bin not recovered** in this sample.
- **Grey with a diagonal:** **Analysis unavailable** in an explicitly allowed incomplete export.

In the HMM view, teal means an accepted HMM component hit, blue means a candidate
or review hit, and light grey means **No qualifying HMM hit**. Assay limitations
are listed separately, outside the matrix. Only statuses present in the matrix
appear in its legend. Review candidates are never silently promoted to accepted hits.

Imported curated tables additionally preserve source-functional and source-absent
calls. **Question marks have been removed.** Unknown biological absence is
explained in the status legend and hover details instead.

Hover over a cell for sample, gene, product, status, completeness, contamination,
copy count and recorded annotation evidence. Click to pin full evidence, or use
the matrix's arrow keys/Enter. Filters select genes, samples, status and varying
calls; the column-width and Fit controls help navigate wide matrices. Canvas
rendering draws only the visible viewport. **SVG, PNG and TSV buttons** export the current evidence source and filtered
view, including the complete filtered matrix rather than only the visible
scroll region. SVG stays editable; PNG has a white background and scales very
wide figures to fit browser canvas limits. Both include sample/gene labels and
legends. Browser PNG export needs no matplotlib or network connection. Export
filenames distinguish Bakta and PathwayGenie.

“Unassigned” in earlier exports meant **no functional category was supplied**.
It never meant a missing gene or an unknown gene state. The dashboard now always
shows a separate gene-status legend. Functional category strips and a category
filter appear only when a curated table or `--panel` supplies categories; no
functional categories are inferred from gene symbols or guessed from products.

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

Outputs: `gene_content.html` (self-contained dashboard), `gene_content.svg`
(editable full comparison), `gene_content.tsv` (per-cell evidence), and
`gene_content.json` (source calls, bin quality and selection evidence). Cohort exports also write `gene_content_hmm.svg`/`.tsv` and individual genus
outputs under `taxa/`; each genus's `pathwaygenie/` folder contains its HMM view. Optional `--pdf` and
`--png` create per-genus figures and require matplotlib; standard outputs use
Python's standard library. These CLI flags pre-render server figures; the dashboard's PNG button works without them. Keep the complete checkout, including the viewer
JavaScript/CSS, together when generating reports. The generated HTML embeds
those assets and needs no internet, installation or adjacent assets for browsing
or filtered SVG/PNG/TSV downloads.

Related analysis targets from the planthopper paper include genome-size/GC/CDS
scatterplots (Fig. 2), category and per-gene retention summaries (Fig. 3), and
gene-by-sample plots coloured by contributing symbiont (Fig. 5). These are not
inferred by this first matrix exporter. In particular, phylogenetic gene-loss
reconstruction needs an explicit tree and evolutionary model, and complementary
gene content does not by itself demonstrate metabolite exchange.
