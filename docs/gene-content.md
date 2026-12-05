# Comparative gene-content matrices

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
