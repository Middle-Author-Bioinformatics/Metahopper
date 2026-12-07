# Comparative gene-content matrices

`metahopper_gene_content.py` is an optional postprocessor for paper-style
gene-content matrices: genes across columns, samples/bins down rows, and colours
for gene status, with category strips when supplied. It runs on saved outputs and never repeats assembly,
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

Compare all eligible genera across saved MetaHopper samples:

```bash
python metahopper_gene_content.py \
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
retained for that genus, including lower-completeness instances. Missing bins or
missing/failed/stale annotations are **Not assessed**, never gene absence. The
expandable selection table lists inclusion/exclusion reasons and best scores.
A qualifying genus without current named-gene annotations remains listed with
an explanatory empty view.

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
function. Components can differ across sample panels: outside-panel and fusion-only
negative calls remain **Not assayed**. Missing/failed/stale HMM results remain
**Not assessed**; they are not replaced by Bakta calls or zeroes. Current bin
checksums must match the recorded PathwayGenie inputs.

This command reads existing results only. It never starts PathwayGenie searches.
A sample without saved HMM results has an explicit unavailable view. A curated
CSV or an older standalone HTML cannot supply missing HMM evidence.

## Reading and exploring the matrix

- **Teal:** a matching named annotation was detected.
- **Gold:** all matching copies carry saved pseudogene flags.
- **Purple:** only partial/truncated or pseudogene copies were found.
- **Light grey:** no exact gene-name match in a current annotation (**Not detected**).
- **Grey with a diagonal:** unavailable/stale annotation or a missing bin (**Not assessed**).

In the HMM view, teal means an accepted HMM component hit, blue means a candidate
or review hit, beige means **Not assayed**, and grey with a diagonal means
**Not assessed**. Review candidates are never silently promoted to accepted hits.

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
