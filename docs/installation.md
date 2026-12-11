# Full installation

Follow steps 1–8 on a **Linux x86-64 server**, using the same Bash session.
Install the tools once, then choose which analyses to run for each sample.
For an existing installation, see [Update an existing server](#update-an-existing-server).

## Installation at a glance

MetaHopper uses one main environment and five separate tool environments to
avoid dependency conflicts. Activate `metahopper-lean`; MetaHopper launches
the other tools through your configuration. Additional genome binning uses three
more isolated environments, described in [binning installation](secondary-binning.md#install-all-three-backends-on-an-existing-server).

### Software

| Software | Purpose |
| --- | --- |
| fastp | Read preprocessing and quality control |
| MEGAHIT | Metagenomic assembly |
| Prodigal | Gene prediction |
| DIAMOND | Protein searches and taxonomic assignment |
| Tiara | Prokaryotic and eukaryotic sequence classification |
| phyloFlash | SSU rRNA profiling and assembly |
| BWA | Read mapping |
| Bowtie2 | Read mapping and recruitment |
| Minimap2 | Sequence alignment |
| SAMtools | Alignment processing |
| Unicycler | Targeted bin reassembly |
| CheckM (1.2.3) | Genome quality assessment |
| Bakta (1.10.3) | Bacterial genome annotation |
| HMMER | Protein family searches |
| PathwayGenie (bundled) | Metabolic pathway reconstruction |
| MAFFT | Multiple sequence alignment |
| IQ-TREE | Phylogenetic reconstruction |
| MetaBAT2, COMEbin and TaxVAMB | Additional genome bin versions, enabled with `--binning` |

See [software installation](#2-install-all-tools) for commands and supporting
dependencies.

## 1. Prepare the server

On Ubuntu/Debian, install the basic utilities:

```bash
sudo apt-get update
sudo apt-get install -y git wget tar gzip bzip2 ca-certificates
```

If Conda/Mamba is already installed, skip the Miniforge installation below.
If Conda is installed without Mamba, use `conda install -n base -c conda-forge mamba`.

For a new installation, download and install
[Miniforge](https://github.com/conda-forge/miniforge#install):

```bash
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init bash
```

Choose where to keep the software and databases. Put `MH_DB_ROOT` on a large
disk; a fresh NR download and build needs terabyte-scale free space.

```bash
export MH_INSTALL_DIR="$HOME/bin/MetaHopper"
export MH_DB_ROOT="$HOME/databases/metahopper"
export MH_THREADS=24

mkdir -p "$MH_DB_ROOT" "$(dirname "$MH_INSTALL_DIR")" "$HOME/.config/metahopper"
```

## 2. Install all tools

Download MetaHopper:

```bash
git clone https://github.com/Middle-Author-Bioinformatics/MetaHopper.git \
  "$MH_INSTALL_DIR"

cd "$MH_INSTALL_DIR"
```

Create the main environment and add plotting and reference-tree tools:

```bash
mamba env create -f environment.yml

mamba install -y -n metahopper-lean --override-channels \
  -c conda-forge -c bioconda matplotlib umap-learn mafft iqtree
```

Install Tiara for prokaryotic/eukaryotic sequence classification:

```bash
mamba create -y -n mh-tiara --override-channels \
  -c conda-forge -c bioconda tiara
```

Install phyloFlash for SSU rRNA profiling:

```bash
mamba create -y -n mh-phyloflash --override-channels \
  -c conda-forge -c bioconda 'phyloflash>=3.4' \
  r-ggdendro r-gtable r-reshape2 r-ggplot2 r-optparse
```

Install Unicycler for targeted bin reassembly:

```bash
mamba create -y -n unicycler_env --override-channels \
  -c conda-forge -c bioconda unicycler
```

Install CheckM 1 for genome quality assessment:

```bash
mamba create -y -n checkm_env --override-channels \
  -c conda-forge -c bioconda python=3.9 checkm-genome=1.2.3
```

Install Bakta for bacterial genome annotation:

```bash
mamba create -y -n bakta_env --override-channels \
  -c conda-forge -c bioconda bakta=1.10.3 pyhmmer=0.10.15
```

Activate the main environment for the remaining steps:

```bash
conda activate metahopper-lean
```

These commands create new environments. If one already exists, check
`conda env list` before rerunning its installation.
Keep all downloaded MetaHopper files and subfolders together, including `pathwaygenie/`.

### Add the three genome-binning backends

Install **MetaBAT2, COMEbin and Vamb/TaxVAMB**, their CPU PyTorch runtimes and
supporting dependencies using the [four binning setup steps](secondary-binning.md#install-all-three-backends-on-an-existing-server).
These steps also connect COMEbin to the existing CheckM 1 database, add the tool
commands to the existing configuration and verify the installation. For a fresh
server, finish steps 3–7 below first so that the database and configuration exist;
then complete the binning setup before your first binning-enabled run.
Installing these tools does not enable them by default. Choose one or more with
`--binning metabat2 comebin taxvamb`; see [method selection](secondary-binning.md#choose-what-runs).

## Required databases

Steps 3–6 download and prepare these four resources:

| Database | Used for |
| --- | --- |
| NCBI NR + accession-to-taxid mapping + taxdump | Protein searches and taxonomy |
| SILVA 144, preformatted for phyloFlash | SSU rRNA profiling |
| CheckM 1 reference data | Genome quality assessment |
| Bakta full database, schema 5 | Bacterial genome annotation |

Tiara models and PathwayGenie's HMM libraries are bundled with their software.
The Bakta downloader also initializes AMRFinderPlus data.

Set the database paths used in the remaining steps. If you already have a
compatible database, change its path here and skip its download. CheckM still
needs the `setRoot` command in step 5.

```bash
export MH_NR="$MH_DB_ROOT/nr/nr.dmnd"
export MH_TAXDUMP="$MH_DB_ROOT/taxdump"
export MH_PHYLOFLASH="$MH_DB_ROOT/phyloflash/144"
export MH_CHECKM="$MH_DB_ROOT/checkm"
export MH_BAKTA="$MH_DB_ROOT/bakta/db"
```

The download commands below use the default locations shown above.

## 3. Download taxonomy and build the NR database

Download and extract NCBI Taxonomy:

```bash
mkdir -p "$MH_DB_ROOT/taxdump"
cd "$MH_DB_ROOT/taxdump"

wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
tar -xzf taxdump.tar.gz
```

Download NR and its protein-to-taxonomy mapping:

```bash
mkdir -p "$MH_DB_ROOT/nr/tmp"
cd "$MH_DB_ROOT/nr"

wget -c https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz

wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.FULL.gz
```

Build the DIAMOND database with taxonomy support. Keep all three `--taxon*`
options; MetaHopper needs them for taxonomic assignment.

```bash
diamond makedb --in nr.gz --db "$MH_DB_ROOT/nr/nr" \
  --taxonmap prot.accession2taxid.FULL.gz \
  --taxonnodes "$MH_TAXDUMP/nodes.dmp" \
  --taxonnames "$MH_TAXDUMP/names.dmp" \
  --threads "$MH_THREADS" \
  --tmpdir "$MH_DB_ROOT/nr/tmp"
```

The output is `$MH_DB_ROOT/nr/nr.dmnd`.

## 4. Download the prepared phyloFlash database

Download the preformatted [SILVA 144 database](https://doi.org/10.5281/zenodo.23525549):

```bash
mkdir -p "$MH_DB_ROOT/phyloflash"
cd "$MH_DB_ROOT/phyloflash"

wget -c https://zenodo.org/records/23525549/files/144.tar.gz
tar -xzf 144.tar.gz
```

The database directory is `$MH_DB_ROOT/phyloflash/144`.

## 5. Download and register CheckM 1 data

Download the [CheckM 1 reference data](https://doi.org/10.5281/zenodo.7401545).
Use CheckM 1; CheckM2 is not a substitute for this integration.

```bash
mkdir -p "$MH_DB_ROOT/checkm"
cd "$MH_DB_ROOT/checkm"

wget -c https://zenodo.org/records/7401545/files/checkm_data_2015_01_16.tar.gz
tar -xzf checkm_data_2015_01_16.tar.gz
```

Register the database with CheckM:

```bash
conda run -n checkm_env checkm data setRoot "$MH_CHECKM"
```

## 6. Download the full Bakta database

Run the downloader inside `bakta_env` to get a database compatible with the
installed Bakta version:

```bash
mkdir -p "$MH_DB_ROOT/bakta"

conda run --no-capture-output -n bakta_env bakta_db download \
  --output "$MH_DB_ROOT/bakta" \
  --type full
```

The database directory is `$MH_DB_ROOT/bakta/db`.

## 7. Write the configuration and verify the installation

Create your configuration with one command:

```bash
python "$MH_INSTALL_DIR/helper_script/metahopper_config.py"
```

The script creates `~/.config/metahopper/config.json` and any missing parent
folders. It uses the database paths exported above, saves the tool environment
settings, and prints the path of the file it created. If database files or
folders are missing or empty, it lists them so you can finish their setup first.
An existing configuration is preserved; you can continue using that file with `-c`.

If no database paths were exported, the script uses `~/databases/metahopper`.
To choose another database root, use:

```bash
python "$MH_INSTALL_DIR/helper_script/metahopper_config.py" --db-root /data/databases/metahopper
```

Individual database paths set earlier with `MH_NR`, `MH_TAXDUMP`,
`MH_PHYLOFLASH`, or `MH_BAKTA` take precedence over the database root.
Use `--help` for individual path overrides or a different output filename.
CheckM's database location is still set separately in step 5.

### Individual installation checks

Activate the main environment and run the checks below:

```bash
conda activate metahopper-lean
cd "$MH_INSTALL_DIR"

python MetaHopper.py --version
python helper_script/metahopper_pathways.py check

diamond dbinfo --db "$MH_NR"

conda run --no-capture-output -n mh-tiara tiara-test

conda run -n mh-phyloflash phyloFlash.pl -check_env

conda run -n unicycler_env unicycler --version

conda run -n bakta_env bakta --version
```

These are basic software checks. Follow with a representative sample run.

### Save a diagnostic log

To collect the checks and additional diagnostics in a file, replace `First Last` with your name:

```bash
python3 "$MH_INSTALL_DIR/helper_script/metahopper_diagnostics.py" --name "First Last"
```

The log is saved in your current folder as `First_Last_metahopper.log`.
The script prints the full filename when finished. Send that file to your
instructor, even if some checks fail. Repeated runs keep previous logs and
add a timestamp to the new filename.

The diagnostic checks the configuration file, database paths, Conda environments,
Python dependencies, core tool locations, bundled PathwayGenie and Tiara tests,
phyloFlash dependencies, Unicycler, CheckM's interface and registered database,
and Bakta's version and database compatibility. Command output and errors are
recorded with a PASS/FAIL summary. It continues after failed checks and limits
each command to three minutes; use `--timeout 600` if a slower system needs longer.

You do not need to activate an environment first. The script uses Python's
standard library and calls the installed Conda environments itself. For a
configuration in another location, add `-c /path/to/config.json`.
It only collects diagnostics and runs bundled checks; it does not download or
repair software/databases or run a complete metagenome analysis.

## 8. Run a sample

Activate the main environment and replace the example read and output paths:

```bash
conda activate metahopper-lean

python "$MH_INSTALL_DIR/MetaHopper.py" \
  -1 /data/reads/sample_R1.fastq.gz \
  -2 /data/reads/sample_R2.fastq.gz \
  -c "$HOME/.config/metahopper/config.json" \
  -o /data/project/Sample01 \
  -t 24 --memory 128 \
  --checkm --annotate bakta --pathways pathwaygenie
```

Choose threads and memory for your server and sample. This enables CheckM,
Bakta and PathwayGenie alongside the default workflow. See
[Running an analysis](usage.md) for other input types and options.

## Update an existing server

Pull software updates from your existing checkout:

```bash
export MH_INSTALL_DIR="$HOME/bin/MetaHopper"

git -C "$MH_INSTALL_DIR" status --short
git -C "$MH_INSTALL_DIR" pull --ff-only
```

Keep your working environments, databases and site configuration. Install only
new dependencies when needed. See [refreshing reports](backend.md#refresh-a-local-report)
for report updates.
