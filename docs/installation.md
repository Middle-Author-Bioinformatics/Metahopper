# Full installation

Follow steps 1–8 in order on a **Linux x86-64 backend server**. This installs the
complete supported analysis toolset and prepares NR with taxonomy, NCBI taxdump,
phyloFlash/SILVA, CheckM 1 and the full Bakta database. PathwayGenie's HMM panel
is already bundled in the repository.

**Install everything once; select analyses when running a sample.** Separate Conda
environments isolate dependency conflicts; they do not mean you should skip
parts of this installation. CheckM, Bakta and PathwayGenie still need their run
flags after installation; the [first full run](#8-run-a-sample) includes them.

Use the same Bash session for the numbered steps. Run long downloads/builds in
tmux or a scheduler. For an existing working installation, use
[Update an existing server](#update-an-existing-server).

## Installation at a glance

Assuming Conda/Mamba and standard Linux utilities are already installed, the
complete MetaHopper workflow requires the following software and databases.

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

See [software installation](#2-install-all-tools) for commands and supporting
dependencies.

### Databases

| Database | Purpose | Setup |
| --- | --- | --- |
| NCBI NR | Protein homology searches | Download and build with DIAMOND |
| NCBI protein accession-to-taxid mapping | Protein taxonomy mapping | Download for NR build |
| NCBI Taxonomy (taxdump) | Taxonomic classification | Download |
| SILVA 144 | rRNA profiling | Download preformatted phyloFlash database |
| CheckM 1 reference database | Genome quality assessment | Download and register |
| Bakta full database (schema 5) | Genome annotation | Download with Bakta |
| AMRFinderPlus database | Resistance annotation | Initialized by Bakta downloader |
| Tiara models | Sequence classification | Bundled with Tiara |
| PathwayGenie HMM library | Metabolic characterization | Bundled with MetaHopper |

See [database preparation](#3-download-taxonomy-and-build-the-nr-database)
through step 6 for commands. NR must be built with taxonomy support and is the
largest storage requirement. The last three resources do not require separate
manual downloads.

## 1. Prepare the server

You need Git, wget, tar, gzip, and Conda/Mamba. On a fresh Ubuntu/Debian server,
an administrator can install the system utilities with:

```bash
sudo apt-get update
sudo apt-get install -y git wget tar gzip bzip2 ca-certificates tmux
```

If Conda is not installed, install
[Miniforge](https://github.com/conda-forge/miniforge#install), which supplies both
Conda and Mamba:

```bash
mkdir -p "$HOME/Downloads"
cd "$HOME/Downloads"
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh.sha256
sha256sum -c Miniforge3-Linux-x86_64.sh.sha256
bash Miniforge3-Linux-x86_64.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init bash
```

Do not reinstall Miniforge over an existing Conda installation. If your existing
Conda has no `mamba` command, run `conda install -n base -c conda-forge mamba`,
or replace `mamba` with `conda` below.

Choose the database root **on a large disk** before proceeding. Change this one
assignment if your databases belong on a shared volume:

```bash
export MH_DB_ROOT="$HOME/databases/metahopper"
export MH_THREADS=24
mkdir -p "$MH_DB_ROOT" "$HOME/bin" "$HOME/.config/metahopper"
df -h "$MH_DB_ROOT"
```

NR is the dominant download/build cost. Allow space for the compressed protein
FASTA, the large accession-to-taxid mapping, the finished DIAMOND database and
build temporary files simultaneously. Plan for terabyte-scale free storage for
a fresh full NR setup, then check current download sizes before starting; this
is not a fixed size guarantee. Other databases also need download and extraction
space. Reuse a verified taxonomy-enabled NR database rather than downloading a
second copy unnecessarily.

The main environment uses Python 3.10. Example analyses use 24 threads and 128 GB
RAM; actual requirements depend on sample size and database. The CLI's 4 GB
minimum is an input check, not a practical recommendation for a large metagenome.

## 2. Install all tools

```bash
git clone https://github.com/Middle-Author-Bioinformatics/Metahopper.git \
  "$HOME/bin/MetaHopper"
cd "$HOME/bin/MetaHopper"
mamba env create -f environment.yml
mamba install -y -n metahopper-lean --override-channels \
  -c conda-forge -c bioconda matplotlib umap-learn mafft iqtree awscli

mamba create -y -n mh-tiara --override-channels \
  -c conda-forge -c bioconda tiara
mamba create -y -n mh-phyloflash --override-channels \
  -c conda-forge -c bioconda 'phyloflash>=3.4' \
  r-ggdendro r-gtable r-reshape2 r-ggplot2 r-optparse
mamba create -y -n unicycler_env --override-channels \
  -c conda-forge -c bioconda unicycler
mamba create -y -n checkm_env --override-channels \
  -c conda-forge -c bioconda python=3.9 checkm-genome=1.2.3
mamba create -y -n bakta_env --override-channels \
  -c conda-forge -c bioconda bakta=1.10.3 pyhmmer=0.10.15
conda activate metahopper-lean
```

The base environment supplies fastp, MEGAHIT, Prodigal, DIAMOND, BWA, Bowtie2,
samtools, minimap2, HMMER and the Python analysis dependencies. The additions
above supply plotting, UMAP, reference-tree tools and AWS CLI. Tiara's trained
models ship with its package. Keep the complete checkout together, including
report JavaScript/CSS and `pathwaygenie/`.

## 3. Download taxonomy and build the NR database

Download these NCBI resources together and record the download date. Avoid mixing
a new accession mapping with an older, independently obtained NR snapshot.
**Each checksum must pass before extraction/building.**

```bash
mkdir -p "$MH_DB_ROOT/taxdump" "$MH_DB_ROOT/nr/tmp"
cd "$MH_DB_ROOT/taxdump"
wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz.md5
md5sum -c taxdump.tar.gz.md5
tar -xzf taxdump.tar.gz

cd "$MH_DB_ROOT/nr"
wget -c https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz
wget -c https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz.md5
md5sum -c nr.gz.md5
wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.FULL.gz
wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.FULL.gz.md5
md5sum -c prot.accession2taxid.FULL.gz.md5
date -u +%FT%TZ > downloaded_at.txt

diamond makedb --in nr.gz --db "$MH_DB_ROOT/nr/nr" \
  --taxonmap prot.accession2taxid.FULL.gz \
  --taxonnodes "$MH_DB_ROOT/taxdump/nodes.dmp" \
  --taxonnames "$MH_DB_ROOT/taxdump/names.dmp" \
  --threads "$MH_THREADS" --tmpdir "$MH_DB_ROOT/nr/tmp"
diamond dbinfo --db "$MH_DB_ROOT/nr/nr.dmnd"
```

The output is `nr/nr.dmnd`. **The taxonomy flags are essential:** a plain protein
database cannot provide MetaHopper's required taxids. See
[DIAMOND's database options](https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options#makedb-options).
Retain source/checksum records for provenance; do not delete a working database
to make room for a replacement build.

## 4. Download the prepared phyloFlash database

Use the pinned, preformatted SILVA 144 archive. Its version/checksum come from
the [official phyloFlash deposit](https://doi.org/10.5281/zenodo.23525549).
This avoids a local formatting job; do not use the obsolete
`phyloFlash_makedb.pl --remote` recipe.

```bash
mkdir -p "$MH_DB_ROOT/phyloflash"
cd "$MH_DB_ROOT/phyloflash"
wget -c https://zenodo.org/records/23525549/files/144.tar.gz
echo 'f6fc38841906288b291aab812ab0c233  144.tar.gz' | md5sum -c -
tar -xzf 144.tar.gz
test -d "$MH_DB_ROOT/phyloflash/144"
```

Keep the deposit's README/license with your database provenance. A working older
138.1 database remains usable; do not replace it merely to update MetaHopper code.

## 5. Download and register CheckM 1 data

Use **CheckM 1**, because the integration runs `lineage_wf`. CheckM2 uses a
different interface and is not a substitute for this environment.

```bash
mkdir -p "$MH_DB_ROOT/checkm"
cd "$MH_DB_ROOT/checkm"
wget -c https://zenodo.org/records/7401545/files/checkm_data_2015_01_16.tar.gz
echo '631012fa598c43fdeb88c619ad282c4d  checkm_data_2015_01_16.tar.gz' | md5sum -c -
tar -xzf checkm_data_2015_01_16.tar.gz
conda run -n checkm_env checkm data setRoot "$MH_DB_ROOT/checkm"
```

The checksum is from the [official CheckM v1 reference deposit](https://doi.org/10.5281/zenodo.7401545).
`setRoot` registers this path inside `checkm_env`; there is no separate CheckM
database key in MetaHopper's JSON. That environment and the database directory
must be writable during registration.

## 6. Download the full Bakta database

Run the downloader **inside the pinned Bakta environment** so it chooses a
compatible schema-5 database, checks the download, extracts it, and initializes
its AMRFinderPlus database. Do not substitute a newer-schema database manually.

```bash
mkdir -p "$MH_DB_ROOT/bakta"
conda run --no-capture-output -n bakta_env bakta_db download \
  --output "$MH_DB_ROOT/bakta" --type full
conda run -n bakta_env python -c \
  'import sys; from pathlib import Path; from bakta.db import check; print(check(Path(sys.argv[1])))' \
  "$MH_DB_ROOT/bakta/db"
```

The full directory is `bakta/db`. This uses the
[Bakta 1.10.3 downloader](https://github.com/oschwengers/bakta/blob/v1.10.3/bakta/db.py),
which selects databases compatible with that executable.

No separate download is needed for PathwayGenie: its curated HMM libraries,
metadata and rules are bundled in `$HOME/bin/MetaHopper/pathwaygenie/`.

## 7. Write the configuration and verify the installation

This creates a new site configuration with all tool launchers and absolute
database paths. It refuses to overwrite an existing file. Keep it outside Git.

```bash
python - <<'PY'
import json, os
from pathlib import Path

root = Path(os.environ['MH_DB_ROOT']).expanduser().resolve()
environments = {
    'tiara': 'mh-tiara',
    'phyloFlash.pl': 'mh-phyloflash',
    'unicycler': 'unicycler_env',
    'checkm': 'checkm_env',
    'bakta': 'bakta_env',
}
config = {
    'diamond_db': str(root / 'nr/nr.dmnd'),
    'taxdump': str(root / 'taxdump'),
    'phyloflash_db': str(root / 'phyloflash/144'),
    'bakta_db': str(root / 'bakta/db'),
    'diamond_args': ['--evalue', '1e-5', '--max-target-seqs', '25'],
    'bakta_args': ['--skip-plot'],
    'tools': {
        tool: ['conda', 'run', '--no-capture-output', '-n', env, tool]
        for tool, env in environments.items()
    },
}
path = Path.home() / '.config/metahopper/config.json'
path.parent.mkdir(parents=True, exist_ok=True)
with path.open('x') as handle:
    json.dump(config, handle, indent=2)
    handle.write('\n')
print(path)
PY

cd "$HOME/bin/MetaHopper"
python MetaHopper.py --version
python -c 'import numpy, sklearn, pysam, matplotlib, umap; print("Python dependencies OK")'
python - <<'PY'
import shutil
tools = ['fastp', 'megahit', 'prodigal', 'diamond', 'bwa', 'bowtie2',
         'bowtie2-build', 'samtools', 'minimap2', 'hmmsearch', 'mafft', 'aws']
missing = [tool for tool in tools if not shutil.which(tool)]
if not (shutil.which('iqtree2') or shutil.which('iqtree')):
    missing.append('iqtree2/iqtree')
if missing:
    raise SystemExit('Missing executables: ' + ', '.join(missing))
print('Main-environment executables OK')
PY
conda run --no-capture-output -n mh-tiara tiara-test
conda run -n mh-phyloflash phyloFlash.pl -check_env
conda run -n unicycler_env unicycler --version
conda run -n checkm_env checkm --version
conda run -n bakta_env bakta --version
python metahopper_pathways.py check
```

These check launchers, imports, Tiara's bundled test and the HMM panel, not an end-to-end analysis.
Run a representative test sample before production work. Conda packages resolve
on your server; this recipe is not a platform lockfile. Record the installation:

```bash
mkdir -p "$HOME/.config/metahopper/installed-environments"
for env in metahopper-lean mh-tiara mh-phyloflash unicycler_env checkm_env bakta_env; do
  conda list -n "$env" --explicit > "$HOME/.config/metahopper/installed-environments/$env.txt"
done
git -C "$HOME/bin/MetaHopper" rev-parse HEAD > "$HOME/.config/metahopper/installed-environments/commit.txt"
```

## 8. Run a sample

Activate the main environment each time; MetaHopper dispatches other tools
through the configuration:

```bash
conda activate metahopper-lean
python "$HOME/bin/MetaHopper/MetaHopper.py" \
  -1 /data/reads/sample_R1.fastq.gz -2 /data/reads/sample_R2.fastq.gz \
  -c "$HOME/.config/metahopper/config.json" -o /data/project/Sample01 \
  -t 24 --memory 128 --checkm --annotate bakta --pathways pathwaygenie
```

Replace read/output paths and choose appropriate resources. This uses default
Tiara prefiltering, phyloFlash, guarded Unicycler reassembly and inspection, and
explicitly enables CheckM, Bakta and PathwayGenie. Bakta's bacterial annotation
does not annotate all eukaryotic bins. Custom reference trees also need your
chosen reference genomes: project inputs, not a universal database. See
[usage](usage.md) for existing assemblies, rescue settings and rank choices.

AWS CLI is installed above, but **AWS credentials are needed only for publishing**
to your hosted viewer. Analysis and portable HTML sharing work without AWS.
The [AI summary](ai-summary.md) separately needs a model/provider configuration
if enabled; installing the software makes no API request.

## Update an existing server

```bash
git -C "$HOME/bin/MetaHopper" status --short
git -C "$HOME/bin/MetaHopper" pull --ff-only
```

Do not routinely recreate working environments, redownload databases, or
overwrite your site configuration. Install missing tools, review dependency
changes, and rerun verification. Preserve the actual path/version of an existing
working phyloFlash or Bakta database in your configuration. For code updates,
see [what to refresh](backend.md#refresh-and-share-an-updated-viewer).
Historical recipes under `depracated/` are not the current installer.
