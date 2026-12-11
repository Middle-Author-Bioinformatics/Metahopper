# Additional genome bins

Choose binning directly in **`MetaHopper.py`**. It is off by default and runs
after the core analysis; the main invocation and taxonomic partitions stay familiar.

```bash
python "$HOME/bin/MetaHopper/MetaHopper.py" --resume /data/project/Sample01 \
  --binning metabat2
```

For neural alternatives after installing/configuring their environments:

```bash
python "$HOME/bin/MetaHopper/MetaHopper.py" --resume /data/project/Sample01 \
  --binning comebin taxvamb --binning-device cuda
```

The same options work on a new run alongside `-1`, `-2`, `-o` and `-c`.
Resume remembers selected methods; use `--binning none` to disable them.

| Method | Clustering evidence | Role |
| --- | --- | --- |
| MetaBAT2 | Composition and mapped-read depth/variance | Simpler CPU baseline |
| COMEbin | Composition and coverage, multiple augmented views | Unsupervised neural alternative |
| TaxVAMB | Composition, abundance and taxonomy | Semi-supervised taxonomy-aware alternative |

Taxonomy filtering does not make MetaBAT2 or COMEbin taxonomy-constrained.
TaxVAMB receives saved MetaHopper lineages and normally refines them with
Taxometer. This integration is not a reproduction of the papers' benchmarks.

## Install all three backends on an existing server

These commands target **Linux x86-64 and CPU operation** and assume the main
MetaHopper installation, Conda/Mamba and CheckM reference data already exist.
Use the same Bash session. The three separate environments keep their different
NumPy/PyTorch requirements out of `metahopper-lean`.

### 1. Install the packages and their dependencies

```bash
mamba create -y -n mh-metabat2 --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda 'metabat2>=2.18'

mamba create -y -n mh-comebin --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda python=3.12 comebin=1.1.0 pytorch-cpu \
  checkm-genome=1.2.3 'setuptools<81'

mamba create -y -n mh-taxvamb --override-channels --strict-channel-priority \
  -c conda-forge python=3.12 pip
conda run --no-capture-output -n mh-taxvamb \
  python -m pip install 'torch==2.6.0' --index-url https://download.pytorch.org/whl/cpu
conda run --no-capture-output -n mh-taxvamb \
  python -m pip install 'vamb==5.0.4'
```

If these environment names already exist, inspect `conda env list` rather than
rerunning `create`. The commands resolve supporting packages automatically:

| Environment | Installed dependencies and resources |
| --- | --- |
| `mh-metabat2` | MetaBAT2, `jgi_summarize_bam_contig_depths` and compiled runtime libraries |
| `mh-comebin` | CPU PyTorch, CheckM 1.2.3, HMMER, FragGeneScan, Prodigal, BEDTools, SAMtools, BWA, Perl, pplacer, biolib, Biopython, hnswlib, igraph/Leiden, NumPy, SciPy, scikit-learn, YAML and TensorBoard; bundled COMEbin marker files |
| `mh-taxvamb` | Vamb/TaxVAMB 5.0.4, CPU PyTorch 2.6.0, vambcore, pycoverm, pyhmmer, pyrodigal, NumPy, scikit-learn, networkx, dadaptation and loguru, plus transitive dependencies |
| Existing `metahopper-lean` | Minimap2, SAMtools and Python pysam for preparation/mapping; already installed with MetaHopper |

COMEbin's final selection reads CheckM's legacy output files. Pin CheckM 1.2.3
rather than allowing a newer output format, and retain `setuptools<81` because
that CheckM version imports `pkg_resources`. TaxVAMB is part of the **vamb**
package, not a separate package. Install it with pip as recommended upstream;
installing its pinned CPU PyTorch first avoids downloading the default CUDA stack.
Leave pip's dependency resolution and build isolation enabled.

### 2. Point COMEbin at the existing CheckM reference data

Reuse the database already configured in `checkm_env`; no second download is needed:

```bash
mh_checkm_db="$(conda run -n checkm_env python -c \
  'from checkm.defaultValues import DefaultValues; print(DefaultValues.CHECKM_DATA_DIR)')"
test -s "$mh_checkm_db/hmms/checkm.hmm" && \
  conda env config vars set -n mh-comebin CHECKM_DATA_PATH="$mh_checkm_db"
```

This persists the path for subsequent `conda run -n mh-comebin` calls. If the
existing CheckM environment has another name, change `checkm_env` in the first
command. If `test` fails, stop and correct the reference path before continuing.
Do not run `checkm data setRoot` while `CHECKM_DATA_PATH` is set: the environment
variable takes precedence. No new NR/GTDB/MMseqs taxonomy database is needed for
these adapters; TaxVAMB uses the saved MetaHopper lineage labels.

### 3. Add the backend commands to your existing configuration

Use the same config file as your runs. Earlier examples used
`$HOME/bin/MetaHopper/config.json`; installations created with the config helper
normally use `$HOME/.config/metahopper/config.json`. Set `config` to the file you use.
This update preserves all other settings and saves the first pre-binning copy.

```bash
conda activate metahopper-lean
repo="$HOME/bin/MetaHopper"
config="$repo/config.json"

python - "$config" <<'PYCONFIG'
import json
from pathlib import Path
import shutil
import sys

path = Path(sys.argv[1]).expanduser().resolve(strict=True)
data = json.loads(path.read_text())
backup = path.with_name(path.name + '.before-binning')
if not backup.exists():
    shutil.copy2(path, backup)
for key, environment, executable in [
    ('metabat2', 'mh-metabat2', 'metabat2'),
    ('jgi_summarize_bam_contig_depths', 'mh-metabat2', 'jgi_summarize_bam_contig_depths'),
    ('comebin', 'mh-comebin', 'run_comebin.sh'),
    ('vamb', 'mh-taxvamb', 'vamb'),
]:
    data.setdefault('tools', {})[key] = [
        'conda', 'run', '--no-capture-output', '-n', environment, executable]
path.write_text(json.dumps(data, indent=2) + '\n')
print('Updated:', path)
print('Original copy:', backup)
PYCONFIG
```

### 4. Verify before starting a run

```bash
conda run --no-capture-output -n mh-comebin python -c \
  "import Bio, hnswlib, igraph, leidenalg, numpy, scipy, sklearn, torch, yaml; from biolib.common import make_sure_path_exists; from checkm.defaultValues import DefaultValues; from torch.utils.tensorboard import SummaryWriter; from pathlib import Path; assert Path(DefaultValues.HMM_MODELS).is_file(); assert torch.version.cuda is None; assert torch.zeros(1).device.type == 'cpu'; print('COMEbin dependencies and CheckM data OK')"
conda run --no-capture-output -n mh-taxvamb python -m pip check
conda run --no-capture-output -n mh-taxvamb python -c \
  "import vamb, vambcore, pycoverm, pyhmmer, pyrodigal, torch; assert torch.version.cuda is None; assert torch.zeros(1).device.type == 'cpu'; print('TaxVAMB dependencies OK')"

for method in metabat2 comebin taxvamb; do
  python "$repo/helper_script/metahopper_binning.py" check --method "$method" -c "$config"
done
```

The adapter checks executable/help interfaces. Import checks cover key runtime
libraries and the CheckM data path; they are not full training/accuracy tests.
The Bioconda COMEbin installation also contains its auxiliary markers and
FragGeneScan/HMMER executables.
For a GPU installation, use the [COMEbin upstream instructions](https://github.com/ziyewang/COMEBin)
and [PyTorch installer](https://pytorch.org/get-started/locally/) for your hardware.
The CPU environments above do not become CUDA-enabled by passing a flag.
`--binning-device cuda` requires compatible CUDA PyTorch installations in both
neural environments and an appropriate NVIDIA driver. Keep TaxVAMB's PyTorch
2.6.0 requirement when selecting GPU wheels; the COMEbin package uses its own
PyTorch 2.13 series. MetaBAT2 remains CPU-based.

## Choose what runs

| Main pipeline option | Backends requested |
| --- | --- |
| No `--binning` on a new run | None |
| `--binning metabat2` | MetaBAT2 only |
| `--binning comebin taxvamb` | COMEbin and TaxVAMB |
| `--binning metabat2 comebin taxvamb` | All three, sequentially, sharing prepared inputs/BAMs |
| `--binning none` on resume | Clear saved binning choices |

A bare `--binning` needs method names; there is no implicit all-methods mode.
Resume otherwise remembers the prior selection.

For example, from the directory containing a completed `APHALN_SEG35A` run:

```bash
git -C "$repo" pull --ff-only
python "$repo/MetaHopper.py" --resume APHALN_SEG35A \
  -c "$config" -t 24 --memory 128 \
  --binning metabat2 comebin taxvamb --binning-device cpu
```

A compatible full run contains `run.json`, final consolidated FASTA,
`final/classification/contig_classification.tsv`, source provenance,
`qc/read_manifest.json`, retained QC FASTQs (or retained host-filtered reads),
and the original checkpoints. A directory listing shows the layout, not the
integrity of those files. The saved raw input/configuration paths must remain
accessible for the normal main-pipeline validation. Use the full run directory,
not the extracted portable ZIP. Do not use `--force-overwrite` for reuse.

## Inputs, reuse and results

All methods use the current consolidated final assembly, restricted to positively
classified **Bacteria/Archaea contigs of at least 2,500 bp**. Eukaryotic, viral and
unresolved contigs are excluded; `selection.tsv` records every decision. Retained
original and accepted reassembled contigs can both qualify.

The first binning invocation maps the retained QC reads (paired, merged and
orphan streams, or post-host-subtraction reads) to that exact contig set. Core
coverage mappings are streamed and do not leave the position-sorted BAMs these
backends require. This extra mapping is necessary once; compatible BAMs and
completed method results are verified and reused. It does not require repeating
QC, assembly or taxonomy when their checkpoints still match.

| Output under `RUN/binning/` | Contents |
| --- | --- |
| `selection.tsv`, `contigs.tsv`, `taxonomy.tsv` | Input filtering and saved taxonomy |
| `source_provenance.tsv` | Original/reassembled source records, if available |
| `<method>/bins/*.fasta` | Additional candidate genome bins |
| `<method>/membership.tsv`, `summary.tsv`, `unbinned.fasta` | Assignments, statistics and unexported contigs |
| `<method>/result.json`, `run.log` | Completion, checksums, commands and diagnostic output |
| `bams/`, `<method>/raw/` | Local mapping/training intermediates; excluded from portable ZIP |

Candidate bins remain separate from the main taxonomic partitions. Quality
values are unassessed until separately evaluated; mixed-genus flags are review
hints, not contamination estimates. Minimum bin export size is 50,000 bp.
Native backends can suppress small clusters, so `unbinned.fasta` means not in an
exported candidate bin, not necessarily never assigned internally.

The main portable ZIP includes verified current candidate FASTAs, membership,
summary and provenance files. Incomplete/stale candidates are explicitly omitted
with a note in the portable manifest. Previous incompatible binning versions are
retained in `.previous-*` folders and excluded from that ZIP.

Failures exit nonzero, preserve diagnostics and leave core results available.
Resume retries failed methods and reuses compatible prepared inputs/mapping.
A changed input/configuration or `--force-overwrite` preserves the old version
and creates current results. Neural runs can require substantial RAM/GPU time;
CPU mode is supported but can be slow.

Adapters are regression-tested with synthetic command-contract fixtures and
real BAM sorting/indexing. Biological accuracy, full neural training and GPU
compatibility still require validation with your installed backends and data.

Installation sources: [COMEbin package dependencies](https://bioconda.github.io/recipes/comebin/README.html),
[Vamb 5.0.4 dependency pins](https://github.com/RasmussenLab/vamb/blob/v5.0.4/pyproject.toml),
[CheckM reference-data configuration](https://ecogenomics.github.io/CheckM/installing/reference_data.html).

Upstream references: [MetaBAT2](https://bitbucket.org/berkeleylab/metabat/),
[COMEbin](https://github.com/ziyewang/COMEBin),
[Vamb/TaxVAMB](https://vamb.readthedocs.io/en/stable/).
