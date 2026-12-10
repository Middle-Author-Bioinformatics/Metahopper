# Secondary binning: MetaBAT2, COMEbin and TaxVAMB

These are **post-analysis helpers**, separate from the default pipeline. They
generate additional candidate genome bins from a saved retained assembly.
They do not overwrite taxonomic partitions, re-run assembly, replace the main
report's bins, or claim that a cluster is a complete, uncontaminated genome.

| Method | Inputs used for clustering | Role |
| --- | --- | --- |
| MetaBAT2 | Composition and mapped-read depth/variance | Simpler CPU baseline |
| COMEbin | Composition and coverage, learned with multiple augmented views | Unsupervised neural alternative; CPU or CUDA |
| TaxVAMB | Composition, abundance and taxonomy | **Semi-supervised**, taxonomy-aware alternative; CPU or CUDA |

All three receive the same prepared contig set. Filtering the input by taxonomy
does not make MetaBAT2 or COMEbin taxonomy-constrained clustering methods.
TaxVAMB receives the saved MetaHopper lineage labels in its taxonomy format and
normally refines unrefined labels with Taxometer. This is an integration using
MetaHopper's annotations, not a reproduction of the papers' benchmarking datasets
or annotation workflows.

## Install the chosen backends separately

Keep the base environment intact. Install MetaBAT2 for the first workshop
exercise; install the neural tools when you want those alternatives. The helper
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
CPU by default; `--device cuda` is an explicit request and requires a compatible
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

```bash
conda activate metahopper-lean
python metahopper_cli.py binning check --method metabat2 \
  -c "$HOME/.config/metahopper/config.json"
python metahopper_cli.py binning check --method comebin \
  -c "$HOME/.config/metahopper/config.json"
python metahopper_cli.py binning check --method taxvamb \
  -c "$HOME/.config/metahopper/config.json"
```

The check records command/help identity and rejects missing/incompatible flags;
it is not a full training or GPU compatibility test. Older COMEbin installations
without device/seed support need an update or a compatible source installation.

## Prepare the eligible contigs

```bash
python metahopper_cli.py binning prepare \
  -i /data/project/Sample01 \
  -o /data/project/Sample01/alternative_binning
```

Requirements: completed `run.json`, the current consolidated final FASTA and
matching `final/classification/contig_classification.tsv`.

- Default: include contigs classified **Bacteria or Archaea**, at least **2,500 bp**.
- Exclude eukaryotic, viral and unresolved contigs. “Not labelled eukaryotic” is
  insufficient by itself to establish a prokaryotic sequence.
- `--include-unclassified` additionally permits unresolved-domain contigs with
  a positive prokaryotic Tiara prediction. Organelle/eukaryotic Tiara predictions
  alone never qualify. A named bacterial/archaeal domain vote takes precedence
  over a conflicting Tiara prediction, as in the main pipeline; both are saved
  in the selection audit.
- Both retained original contigs and accepted reassembly contigs can qualify.
  Only the current consolidated assembly is used, not both historical versions.

`selection.tsv` lists every included/excluded contig and its reason. Small,
fragmented and very reduced symbionts may be poorly represented after a length
filter; inspect this audit. `--min-contig-length` can be lowered to 1,500 bp for
an explicit alternative experiment, at the cost of weaker composition signals.
Repeat the same preparation options on subsequent `run` commands, or use a
new output directory for different settings.

TaxVAMB's `taxonomy.tsv` has the required `contigs` and `predictions` columns.
Lineages are truncated at the first unknown rank, rather than shifting lower
ranks into incorrect positions. Labels for reassembled contigs inherit the
main pipeline's source-bin consensus; they are not independent per-contig
taxonomic validation. Neural clustering cannot establish that those labels are
biologically correct.

## Map retained reads once and run alternatives

The one-shot helper prepares inputs, checks the binner, maps retained reads,
runs the chosen method and creates a portable results ZIP:

```bash
python metahopper_cli.py binning run \
  -i /data/project/Sample01 --method metabat2 \
  -c "$HOME/.config/metahopper/config.json" -t 24
```

Run the other methods on the same workspace:

```bash
python metahopper_cli.py binning run \
  -i /data/project/Sample01 --method comebin \
  -c "$HOME/.config/metahopper/config.json" -t 24

python metahopper_cli.py binning run \
  -i /data/project/Sample01 --method taxvamb \
  -c "$HOME/.config/metahopper/config.json" -t 24
```

Each method runs separately. Existing compatible preparation/mapping is reused.
Native tools are logged under the method's `run.log`; commands and timestamps
are in `commands.jsonl`. Default random seed is 42. Seeds do not guarantee exact
reproducibility across neural libraries/hardware. COMEbin's training batch size
is reduced for smaller contig sets; tiny/simple datasets can still be unsuitable
for a learned binner.

Mapping uses current QC streams, or current post-host-subtraction streams when
the saved run used host subtraction. Paired reads, merged fragments and passing
orphans remain disjoint. Minimap2 short-read mapping is filtered to mapped
primary alignments, sorted and merged into **one BAM per read library**.
The exact prepared reference names, order and lengths are checked. The main
pipeline streams many alignments and does not retain general-purpose BAMs;
this secondary mapping is intentional. Scalar coverage from an old plot is
not a substitute for COMEbin's positional BAM coverage or MetaBAT2's depth
variance. BAMs and indexes take additional disk space.

For co-abundance, map multiple **related** libraries to this one assembly:

```bash
python metahopper_cli.py binning run \
  -i /data/project/Sample01 --method taxvamb \
  -o /data/project/Sample01/coabundance_bins \
  --read-run /data/project/Sample01 --read-run /data/project/Sample02 \
  -c "$HOME/.config/metahopper/config.json" -t 24
```

Supply the same `--read-run` list for later methods on that workspace. This is
not pooled-assembly/co-assembly binning. For a collection of assemblies, use
`batch --task binning --manifest runs.tsv ... -- --method metabat2 -c CONFIG -t 24`;
each row gets independent bins in its own `alternative_binning` directory.
Joint pooled-catalogue/multisplit Vamb workflows are outside this adapter.

If your retained reads were removed or come from an older incompatible QC
manifest, restore/regenerate those streams before mapping. Inputs from different
assemblies may not be substituted by renaming contigs. The helper does not
accept unchecked external BAMs.

## Results and portable export

Under `RUN/alternative_binning/`:

| Output | Contents |
| --- | --- |
| `input_manifest.json`, `selection.tsv`, `contigs.tsv`, `taxonomy.tsv` | Input hashes, selection decisions and retained IDs/lineages |
| `source_provenance.tsv` (when available) | Copy of the source run's final-contig provenance for tracing original/reassembled records |
| `contigs.fasta` | Common filtered reference |
| `mapping.json`, `bams/`, `mapping.log` | Coverage-library identities and checked alignment files |
| `<method>/raw/` | Native binner output, models and intermediate results |
| `<method>/bins/*.fasta` | Normalized candidate bins, original contig IDs preserved |
| `<method>/summary.tsv` | Sizes, GC, source genus labels and an explicit mixed-genus review flag |
| `<method>/membership.tsv`, `unbinned.fasta` | Membership in native emitted bins, and sequences outside those emitted FASTAs |
| `<method>/native_membership.tsv` (when emitted) | Original COMEbin/TaxVAMB cluster table, without reinterpreting its format |
| `<method>/result.json`, `run.log` | Commands/context, output hashes and completed/failed status |
| `alternative_binning.zip` | Portable FASTAs, membership/summary tables, selection evidence, status and logs |

Exported candidate bins must be at least **50,000 bp** by default. Change
`--min-bin-size` (minimum 10,000) in a new experiment if needed. MetaBAT2/TaxVAMB
receive this cutoff; COMEbin retains its native clustering policy and is filtered
at export. Small native bins that the backend emitted appear with
`exported=False` in `summary.tsv` and membership remains recorded. A backend may
suppress small clusters before emitting FASTAs. Here `unbinned.fasta` means
**not found in the native emitted bin FASTAs**, which can include such suppressed
clusters; it is not proof that a sequence was never clustered. Original native
membership tables are included when emitted, for that distinction. All
selected sequences remain in the reference FASTA. Binner defaults and marker
policies differ, so equal cutoffs do not make the methods scientifically equivalent.

No assigned bin is a valid possible result. A missing documented output directory,
unknown/changed sequence or overlapping assignments is an error. Raw results
remain for inspection. Reuse verifies input/output hashes; changed inputs or a
failed prior method require a **new `-o` workspace**, preserving old experiments.
Large FASTQ identities use paths, sizes and modification times, not full content
hashes. The pipeline's own checkpoints/status are not rewritten by these helpers.

The ZIP omits reads, BAMs, indexes and training/model arrays. It is a separate
results-only export, not automatically added to `metahopper_portable.zip`.
Failed attempted methods retain their status/logs in the ZIP as well, so a
successful alternative does not conceal another method's failure.
Regenerate it with `binning package -o WORKSPACE`. Use
`binning run -i RUN -o WORKSPACE --method METHOD --dry-run` after preparation and
mapping to review the native commands without starting that binner.

**Quality remains unassessed** until a quality tool is run. Empty completeness
and contamination columns are intentional. Multiple saved genus labels in one
candidate are a review flag, not a measured contamination percentage. For
example, assess one exported candidate set independently using the installed
CheckM environment, then retain the quality table with that experiment:

```bash
conda run --no-capture-output -n checkm_env checkm lineage_wf \
  -x fasta -t 24 --pplacer_threads 4 --reduced_tree --tab_table \
  -f /data/project/Sample01/alternative_binning/metabat2/checkm.tsv \
  /data/project/Sample01/alternative_binning/metabat2/bins \
  /data/project/Sample01/alternative_binning/metabat2/checkm_work
```

This direct quality command does not populate the helper's empty summary columns
or automatically enter its quality output in the ZIP. Keep/share that table
explicitly. CheckM 1 targets prokaryotic marker sets and can underestimate
completeness for reduced/divergent symbionts. Review contamination, coverage,
taxonomy and contig provenance before adopting any candidate bin.

## Sources and validation limits

- [TaxVAMB paper](https://www.nature.com/articles/s41587-026-03098-0)
  and [released Vamb documentation](https://vamb.readthedocs.io/en/stable/).
- [COMEbin paper](https://www.nature.com/articles/s41467-023-44290-z)
  and [upstream installation/CLI](https://github.com/ziyewang/COMEBin).
- [MetaBAT source/manual](https://bitbucket.org/berkeleylab/metabat/src/master/).

Tests exercise selection, exact input identity, real BAM sorting/merging through
HTSlib, output contracts, failure handling and portable exports using synthetic
external-tool fixtures. They do **not** benchmark clustering accuracy or replace
a real CPU/GPU installation smoke run on a representative sample. Confirm those
on your server before using the neural alternatives for production results.
