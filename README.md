# MetaHopper 1.224

**Pre-shipment development version · Python/Conda · Linux backend**

MetaHopper assembles short-read metagenomes (or accepts an existing assembly),
classifies contigs, creates taxonomic partitions and attempts guarded per-bin
reassembly. Its interactive report supports manual curation, source assembly
graphs, selected-node sequence export, and optional quality/function analysis.

A taxonomic bin can contain multiple genomes or strains. Bin labels and
annotations do not establish a pure, complete genome.

## Documentation

The [full manual](docs/index.md) is organized for installation, analysis,
interpretation and server operation. It is readable here on GitHub and configured
as a searchable **MkDocs / Read the Docs** site. Hosted Read the Docs publication
requires the [one-time project import](docs/documentation.md#host-on-read-the-docs);
no hosted documentation URL is assumed yet.

| Task | Guide |
| --- | --- |
| Install the pipeline and optional tools | [Installation](docs/installation.md) |
| Prepare databases and tool environments | [Configuration](docs/configuration.md) |
| Analyze reads or supply an assembly + GFA | [Usage](docs/usage.md) |
| Understand outputs and evidence | [Results](docs/results.md) |
| Explore bins, annotations and downloads | [Report guide](docs/viewer.md) |
| Review graph coverage and export nodes | [Assembly graphs](docs/graphs.md) |
| Annotate bacterial bins | [Bakta](docs/annotation.md) |
| Assess HMM pathway evidence | [PathwayGenie](docs/pathways.md) |
| Summarize run evidence with an optional model | [AI summary](docs/ai-summary.md) |
| Create barcode-style gene-content matrices | [Comparative matrices](docs/gene-content.md) |
| Run jobs and update client reports | [Backend operations](docs/backend.md) |
| Resume work or troubleshoot | [Reuse](docs/resume.md) · [Troubleshooting](docs/troubleshooting.md) |

## Install

With Conda/Mamba and Git installed:

```bash
mkdir -p "$HOME/bin"
git clone https://github.com/Middle-Author-Bioinformatics/Metahopper.git \
  "$HOME/bin/MetaHopper"
cd "$HOME/bin/MetaHopper"
mamba env create -f environment.yml
conda activate metahopper-lean
python MetaHopper.py --version
```

Keep the complete checkout together, including report JavaScript/CSS and the
bundled `pathwaygenie/` HMM panel. Prepare a taxonomy-enabled DIAMOND NR database
and NCBI taxdump, then create a [site configuration](docs/configuration.md)
outside the checkout. Do not overwrite an existing working `config.json`.

The base environment supports the reduced workflow below. **Default** Tiara,
phyloFlash and Unicycler stages require the additional environments in the
[installation guide](docs/installation.md#optional-environments).
CheckM and Bakta require their own tools/databases. There is no pip package or
active one-command installer; `depracated/` contains historical recipes.

## Run

A reduced paired-read analysis using the base environment:

```bash
python MetaHopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01 \
  -t 24 --memory 128 \
  --prefilter none --skip-phyloflash --skip-reassembly --inspect off
```

For the default analysis, omit the disabling flags after preparing the optional
tools. Add `--checkm`, `--annotate bakta`, or `--pathways pathwaygenie` to enable
those analyses. They are off by default in the main CLI. Supply an existing
assembly with `--assembly assembly.fasta`, and its matching GFA1 with
`--assembly-graph assembly.gfa` (gzip is supported). **Reads are still required.**

The report is `RUN/metahopper_report.html`; retained bins are under
`RUN/final/bins/<rank>/`. Status is in `pipeline.log` and
`pipeline_status.json`. See [results](docs/results.md) for the complete layout.

```bash
python MetaHopper.py --resume /data/project/Sample01
python metahopper_report.py -i /data/project/Sample01
```

Resume reuses verified compatible stages; the report command only rebuilds
presentation/graph data from saved results. `--force-overwrite` explicitly
recomputes enabled analyses and is unnecessary for a viewer refresh.

## Backend and client publication

Run long analyses in tmux or a scheduler. The separate
[metahopper-live](https://github.com/Middle-Author-Bioinformatics/metahopper-live)
Amplify/Cognito app displays private S3 reports; the analysis server does not need
a persistent MetaHopper web service.

After updating the complete pipeline and viewer checkouts, refresh and stage a
completed sample (AWS CLI and publishing credentials required):

```bash
python "$HOME/bin/metahopper-live/scripts/publish_reports.py" \
  --source /data/project --sample Sample01 \
  --pipeline-dir "$HOME/bin/MetaHopper" \
  --bucket YOUR_GENERATED_BUCKET_NAME --prefix reports/phoridae/ \
  --staging-dir /data/project/.publish-staging --dry-run
```

Use the bucket and project prefix from your actual deployment. Remove
`--dry-run` to publish. Leave out `--skip-refresh` for normal updates: the publisher
regenerates graph/HTML assets without repeating assembly, DIAMOND, Bakta or HMM
searches. New analysis results must be generated first. Frontend/infrastructure
changes require a successful Amplify deployment; report changes need publication.
See the [server operations guide](docs/backend.md) for batches, access groups,
postprocessing, report naming and what to rerun after an update.

## Current capabilities and versioning

The current code includes length/coverage-scaled assembly graphs, hover evidence,
selected-node TSV/FASTA exports, BinaRena zoom/pan, per-bin Bakta freshness checks,
Vidania translation table 11, bundled PathwayGenie and comparative gene-content
matrices. Matrices are separate cohort reports, not automatically published in
the per-sample portal. Missing annotations/HMM hits do not prove gene absence.

The current runtime uses **1.224**, retaining the pre-shipment 1.XXX numbering.
It adds an [optional AI run summary](docs/ai-summary.md) with provider-configurable
interpretation, measured evidence tables and explicit pathway-component unions.
Historical run manifests remain unchanged.
Record both `python MetaHopper.py --version` and `git rev-parse HEAD` for provenance.
See [version history](docs/releases.md) and [historical changes](CHANGES.md).

## Build the manual

```bash
python3 -m venv .venv-docs
. .venv-docs/bin/activate
python -m pip install -r requirements-docs.txt
python -m mkdocs build --strict
python -m mkdocs serve
```

Documentation CI checks the build and internal links. The
[documentation guide](docs/documentation.md) defines the standard for new pages,
hosting and maintenance. See [development validation](docs/reference.md#development-validation)
for pipeline tests and their limits.
