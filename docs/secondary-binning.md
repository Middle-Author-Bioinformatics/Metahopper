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

## Install the chosen backends separately

Keep the base environment intact. Install MetaBAT2 for the simplest CPU
baseline; install the neural tools when you want those alternatives. The helper
checks the actual installed command interfaces before starting new mapping.

```bash
mamba create -y -n mh-metabat2 --override-channels \
  -c conda-forge -c bioconda metabat2
```

Upstream Vamb recommends **pip**, not its older Bioconda package. This adapter
targets the released Vamb 5.0.4 `bin taxvamb` interface:

```bash
mamba create -y -n mh-taxvamb --override-channels \
  -c conda-forge python=3.12 pip
conda run --no-capture-output -n mh-taxvamb \
  python -m pip install 'vamb==5.0.4'
```

COMEbin's CPU/device/seed interface requires its current 1.1.0 generation:

```bash
mamba create -y -n mh-comebin --override-channels \
  -c conda-forge -c bioconda 'comebin>=1.1.0' pytorch-cpu
```

For a CUDA installation, follow each upstream project's PyTorch/CUDA instructions
for your hardware instead of installing the CPU package above. The helper uses
CPU by default; `--binning-device cuda` is an explicit request and requires a compatible
GPU/driver/backend installation. CPU support does not imply that neural training
will be quick on a large dataset. Preserve the solved environment exports and
installed versions for reproducibility; these installation commands are not
cross-platform lockfiles.

Merge these entries into your **existing** site's `tools` object (do not replace
the rest of your configuration):

```json
{
  "metabat2": ["conda", "run", "--no-capture-output", "-n", "mh-metabat2", "metabat2"],
  "jgi_summarize_bam_contig_depths": ["conda", "run", "--no-capture-output", "-n", "mh-metabat2", "jgi_summarize_bam_contig_depths"],
  "vamb": ["conda", "run", "--no-capture-output", "-n", "mh-taxvamb", "vamb"],
  "comebin": ["conda", "run", "--no-capture-output", "-n", "mh-comebin", "run_comebin.sh"]
}
```

For a source installation of COMEbin, its prefix can instead end with
`"bash", "/absolute/path/to/COMEBin/COMEBin/run_comebin.sh"` inside that
environment. Native or environment-wrapped installations of `minimap2` and
`samtools` are taken from the base environment or the existing `tools` entries.
The Python running the helper needs `pysam` (already in the base environment).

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

Upstream references: [MetaBAT2](https://bitbucket.org/berkeleylab/metabat/),
[COMEbin](https://github.com/ziyewang/COMEBin),
[Vamb/TaxVAMB](https://vamb.readthedocs.io/en/stable/).
