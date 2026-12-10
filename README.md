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
| Use one CLI for individual samples and explicit local batches | [Command-line workshop](docs/cli-workshop.md) |
| Generate separate MetaBAT2, COMEbin or TaxVAMB candidate bins | [Secondary binning](docs/secondary-binning.md) |
| Retain passing pairs, merged fragments and orphans | [Read QC](docs/read-qc.md) |
| Remove reference-matching host reads before assembly | [Host subtraction](docs/host-filtering.md) |
| Review guarded reassembly and experimental bounded recruitment | [Reassembly](docs/reassembly.md) |
| Understand outputs and evidence | [Results](docs/results.md) |
| Explore bins, annotations and downloads | [Report guide](docs/viewer.md) |
| Share HTML, graphs and sequences offline | [Portable sharing](docs/sharing.md) |
| Review graph coverage and export nodes | [Assembly graphs](docs/graphs.md) |
| Annotate bacterial bins | [Bakta](docs/annotation.md) |
| Assess HMM pathway evidence | [PathwayGenie](docs/pathways.md) |
| Create barcode-style gene-content matrices | [Comparative matrices](docs/gene-content.md) |
| Run jobs and update client reports | [Backend operations](docs/backend.md) |
| Resume work or troubleshoot | [Reuse](docs/resume.md) · [Troubleshooting](docs/troubleshooting.md) |

## Install

Follow the eight numbered tasks in the [full installation guide](docs/installation.md).
It covers the server prerequisites, **all** tool environments, taxonomy-enabled
DIAMOND NR, NCBI taxdump, phyloFlash/SILVA, CheckM 1, the full Bakta database,
configuration and verification. PathwayGenie's HMM panel is bundled.
Existing compatible databases can be reused independently of the new software
environments; see [database setup](docs/installation.md#required-databases).
The repository and recommended checkout are both named `MetaHopper`; the
local clone destination remains configurable.

Install everything once; choose analyses per sample. Separate environments avoid
dependency conflicts. Keep the complete checkout together, including report
JavaScript/CSS and `pathwaygenie/`. Keep your site configuration outside Git and
preserve existing working databases when updating the code.

## Run

For workshop and in-house use, `python metahopper_cli.py --help` provides one
entry point for analysis, saved-bin postprocessing, explicit manifest batches,
provenance audits and portable exports. It forwards existing module arguments;
the commands below remain supported. Nothing in the local batch interface
publishes or uploads results. See the [CLI workshop](docs/cli-workshop.md).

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
for pairing policy, reference choice and cached indexes.

The report is `RUN/metahopper_report.html`; retained bins are under
`RUN/final/bins/<rank>/`. Status is in `pipeline.log` and
`pipeline_status.json`. See [results](docs/results.md) for the complete layout.

The report also creates `RUN/metahopper_portable.zip` with matching assembly,
bin FASTAs, graph sources, annotation and logs.
Recipients extract the ZIP and open the HTML offline. See [portable sharing](docs/sharing.md).

```bash
python MetaHopper.py --resume /data/project/Sample01
python metahopper_report.py -i /data/project/Sample01
```

Resume reuses verified compatible stages; the report command only rebuilds
presentation/graph data from saved results. `--force-overwrite` explicitly
recomputes enabled analyses and is unnecessary for a viewer refresh.

## Local report sharing

Share `RUN/metahopper_portable.zip` through your project’s shared folder.
Recipients extract the entire ZIP and open `metahopper_report.html`.
See [server use and local reports](docs/backend.md) for refresh commands.

## Current capabilities and versioning

The current code includes length/coverage-scaled assembly graphs, hover evidence,
selected-node TSV/FASTA exports, BinaRena zoom/pan, per-bin Bakta freshness checks,
Vidania translation table 11, bundled PathwayGenie and comparative gene-content
matrices. Matrices are separate cohort reports. Missing annotations/HMM hits do not prove gene absence.

The current runtime uses **1.226**, retaining the pre-shipment 1.XXX numbering.
It adds merged/orphan read retention, a portable results ZIP, sequence
copy/BLAST actions, explicit scatter zoom controls and component-level graph
exploration. [Bounded k-mer recruitment](docs/reassembly.md) is experimental and
off by default.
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
