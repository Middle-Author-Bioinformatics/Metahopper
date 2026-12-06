# MetaHopper 1.226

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
| Install all tools and reuse or download databases | [Full installation](docs/installation.md) |
| Prepare databases and tool environments | [Configuration](docs/configuration.md) |
| Analyze reads or supply an assembly + GFA | [Usage](docs/usage.md) |
| Retain passing pairs, merged fragments and orphans | [Read QC](docs/read-qc.md) |
| Remove reference-matching host reads before assembly | [Host subtraction](docs/host-filtering.md) |
| Review guarded reassembly and experimental bounded recruitment | [Reassembly](docs/reassembly.md) |
| Understand outputs and evidence | [Results](docs/results.md) |
| Explore bins, annotations and downloads | [Report guide](docs/viewer.md) |
| Share HTML, graphs and sequences offline | [Portable sharing](docs/sharing.md) |
| Review graph coverage and export nodes | [Assembly graphs](docs/graphs.md) |
| Annotate bacterial bins | [Bakta](docs/annotation.md) |
| Assess HMM pathway evidence | [PathwayGenie](docs/pathways.md) |
| Summarize run evidence with an optional model | [AI summary](docs/ai-summary.md) |
| Create barcode-style gene-content matrices | [Comparative matrices](docs/gene-content.md) |
| Run jobs and update client reports | [Backend operations](docs/backend.md) |
| Resume work or troubleshoot | [Reuse](docs/resume.md) · [Troubleshooting](docs/troubleshooting.md) |

## Install

Follow the eight numbered tasks in the [full installation guide](docs/installation.md).
It covers the server prerequisites, **all** tool environments, taxonomy-enabled
DIAMOND NR, NCBI taxdump, phyloFlash/SILVA, CheckM 1, the full Bakta database,
configuration and verification. PathwayGenie's HMM panel is bundled.
Existing compatible databases can be reused independently of the new software
environments; see [database reuse](docs/installation.md#reuse-existing-databases-before-steps-36).
The repository and recommended checkout are both named `MetaHopper`; the
local clone destination remains configurable.

Install everything once; choose analyses per sample. Separate environments avoid
dependency conflicts. Keep the complete checkout together, including report
JavaScript/CSS and `pathwaygenie/`. Keep your site configuration outside Git and
preserve existing working databases when updating the code.

## Run

A full paired-read analysis after completing installation:

```bash
python MetaHopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -c "$HOME/.config/metahopper/config.json" -o /data/project/Sample01 \
  -t 24 --memory 128 \
  --checkm --annotate bakta --pathways pathwaygenie
```

This retains the default Tiara, phyloFlash, reassembly and inspection stages, and
enables CheckM, Bakta and PathwayGenie with explicit flags. Installing those tools
does not enable their stages automatically. Supply an existing
assembly with `--assembly assembly.fasta`, and its matching GFA1 with
`--assembly-graph assembly.gfa` (gzip is supported). **Reads are still required.**

The main CLI processes one library per invocation. To subtract host reads before
MEGAHIT, add `--host /data/references/host.fna.gz`; see [host subtraction](docs/host-filtering.md)
for pairing policy, reference choice and cached indexes. The paired-folder batch
wrapper has project-specific sample and AWS publication defaults.

The report is `RUN/metahopper_report.html`; retained bins are under
`RUN/final/bins/<rank>/`. Status is in `pipeline.log` and
`pipeline_status.json`. See [results](docs/results.md) for the complete layout.

The report also creates `RUN/metahopper_portable.zip` with matching assembly,
bin FASTAs, graph sources, annotation and logs. The compressed default ceiling is
1000 MB; oversize exports fail explicitly without dropping required files.
Recipients extract the ZIP and open the HTML offline. See [portable sharing](docs/sharing.md).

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

The current runtime uses **1.226**, retaining the pre-shipment 1.XXX numbering.
It adds merged/orphan read retention, a bounded portable results ZIP, sequence
copy/BLAST actions, explicit scatter zoom controls and component-level graph
exploration. [Bounded k-mer recruitment](docs/reassembly.md) is experimental and
off by default. The [optional AI run summary](docs/ai-summary.md) retains
provider-configurable interpretation and measured evidence tables.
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
