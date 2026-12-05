# Installation

## Platform and resources

Use a Linux server with Conda or Mamba, Git, and enough local scratch space for
reads, assembly intermediates, NR search, mapping and publication staging. The
main environment uses Python 3.10. The pipeline enforces at least one thread and
4 GB RAM, but these are input checks, **not realistic sizing recommendations**
for a large metagenome. Examples use 24 threads and 128 GB; size each job for its
read volume and database. Avoid running several jobs whose combined resources
exceed the server.

The repository is run from source; there is no `pip install metahopper` package
or active one-command installer. The files under `depracated/` are historical,
not the installation recipe for this version.

## Base environment and checkout

If Mamba is unavailable, use `conda` in its place.

```bash
mkdir -p "$HOME/bin"
git clone https://github.com/Middle-Author-Bioinformatics/Metahopper.git \
  "$HOME/bin/MetaHopper"
cd "$HOME/bin/MetaHopper"
mamba env create -f environment.yml
conda activate metahopper-lean
python MetaHopper.py --version
python MetaHopper.py --help
```

The base `environment.yml` supplies numpy, scikit-learn, pysam and the common
assembly/mapping executables, including HMMER for the bundled PathwayGenie
panel. It leaves the optional tools below in separate environments to reduce
dependency conflicts. It is an environment specification, not a platform lockfile;
record the resolved versions for a production installation.

Keep **all** pipeline modules and adjacent report `.js`/`.css` files together.
Keep the complete `pathwaygenie/` directory, including its HMM collection.
Copying only `MetaHopper.py` or `metahopper_report.py` is insufficient.

## Optional environments

The default pipeline enables Tiara, phyloFlash and Unicycler. Install these, or
explicitly disable their stages using the flags in the table. The base environment
already includes Bowtie2/samtools for inspection and minimap2 for retention checks.

| Stage | Additional tools/data | Disable or enable |
| --- | --- | --- |
| Tiara | Tiara in `mh-tiara` | Default on; disable with `--prefilter none` |
| phyloFlash | phyloFlash and prepared SSU database | Default on; disable with `--skip-phyloflash` |
| Reassembly | Unicycler; minimap2 in base environment | Default on; disable with `--skip-reassembly` |
| Inspection | Bowtie2/samtools; optional MAFFT/IQ-TREE for reference trees | Default endosymbionts; disable with `--inspect off` |
| CheckM | **CheckM 1**, prepared lineage database | Enable with `--checkm` |
| Bakta | Bakta and compatible standard database | Enable with `--annotate bakta` |
| PathwayGenie | Prodigal/HMMER and bundled panel | Enable with `--pathways pathwaygenie` |
| Extra ordinations | `umap-learn` for UMAP | PCA is the default |
| Matrix PDF/PNG | `matplotlib` in the invoking Python | `--pdf` / `--png` in the matrix exporter |

Example environment creation commands:

```bash
mamba create -n mh-tiara --override-channels -c conda-forge -c bioconda tiara
mamba create -n mh-phyloflash --override-channels -c conda-forge -c bioconda phyloflash
mamba create -n unicycler_env --override-channels -c conda-forge -c bioconda unicycler
mamba create -n checkm_env --override-channels -c conda-forge -c bioconda \
  python=3.9 checkm-genome=1.2.3
mamba create -n bakta_env --override-channels -c conda-forge -c bioconda \
  bakta=1.10.3 pyhmmer=0.10.15
```

These are separate tool environments, not automatic environment discovery.
Configure the corresponding `tools` command prefixes in
[configuration](configuration.md#tool-environments). Conda resolution and database
downloads must be verified on the deployment server; documentation checks do
not exercise real external bioinformatics tools.

For optional plotting or UMAP, install only what you will use:

```bash
mamba install -n metahopper-lean --override-channels -c conda-forge matplotlib umap-learn
```

Inspection's reference-tree tools must be on `PATH` in the calling environment:

```bash
mamba install -n metahopper-lean --override-channels \
  -c conda-forge -c bioconda mafft iqtree
```

## Databases and preflight

Prepare [NR/taxdump and optional databases](configuration.md#databases), then
create your site configuration. Environment installation alone is insufficient.
The pipeline checks enabled tools and configured database paths before heavy
stages. For prefixed tools, it can initially verify the launcher (such as `conda`)
without proving every tool inside that environment works; check those directly.

```bash
python -c 'import numpy, sklearn, pysam; print("Python dependencies OK")'
conda run -n unicycler_env unicycler --version
conda run -n checkm_env checkm --version
conda run -n bakta_env bakta --version
python metahopper_pathways.py check
```

Run only the optional-tool checks for environments you installed. The PathwayGenie
check validates the bundled panel as well as external executables; add
`--panel-only` to validate the panel without Prodigal/HMMER.

## Update an existing server

```bash
git -C "$HOME/bin/MetaHopper" status --short
git -C "$HOME/bin/MetaHopper" pull --ff-only
```

Keep site configuration outside the checkout (for example,
`/data/config/metahopper.json`) so repository updates cannot overwrite it.
Do not replace an existing working configuration with `config.example.json`.
Review dependency changes before updating an established environment; a code
update does not require recreating it routinely. See
[backend operations](backend.md#refresh-and-share-an-updated-viewer) for what needs
regenerating after an update.
