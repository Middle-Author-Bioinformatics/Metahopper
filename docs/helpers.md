# Helpers and collections

The main pipeline command stays **`python MetaHopper.py`**. Each additional tool
has its own descriptive script in **`helper_script/`**; there is no dispatcher.
Run from the checkout, or use the full script path from any directory.

Existing automation that calls a helper under `helpers/` or at the checkout root
must update its path to `helper_script/<script>.py`. The main pipeline path stays the same. For an existing
metahopper-live publisher, use `--pipeline-dir "$HOME/bin/MetaHopper/helper_script"`
so its graph/report refresh finds the relocated scripts.

## Downstream tools to know

All commands in this table are available now. Inputs are **saved MetaHopper run
folders**, not arbitrary exported FASTAs.

| Script in `helper_script/` | Use it for | Input |
| --- | --- | --- |
| `metahopper_postprocess.py` | CheckM, Bakta and PathwayGenie on saved final genus bins; `--checkm-only` runs quality assessment alone | One run |
| `metahopper_annotate.py` | Run or refresh Bakta annotations | One run |
| `metahopper_pathways.py` | Check, run or import PathwayGenie HMM results | One run |
| `metahopper_gene_content.py` | Compare saved gene annotations and HMM evidence, with SVG/PNG/TSV exports | Several runs |
| `metahopper_summary.py` | Combine saved bin quality and pathway metrics into tables and a portable summary | Several runs |
| `metahopper_report.py` | Rebuild the portable HTML and results ZIP | One run |

For CheckM at every requested rank, use `MetaHopper.py --resume RUN --checkm`.
The postprocessor's CheckM scope is genus only. Summaries and reports read existing
results; they do not perform missing analyses.

**Planned:** direct FASTA-directory helpers for CheckM, Bakta and GToTree, so that
analyses can be rerun on exactly the final manually curated bin set. These
interfaces are not implemented yet. The bundled `pathwaygenie/PathwayGenie.py`
already accepts a FASTA directory; the `metahopper_pathways.py` wrapper currently
uses saved run bins. See [PathwayGenie](pathways.md).

## Repository layout

- `MetaHopper.py`: the main pipeline; its invocation stays unchanged.
- `helper_script/`: public command-line helpers, each with `--help`.
- `helper_script/_internal/`: required shared Python code and report JS/CSS;
  these are implementation files, not extra commands.
- `tests/`: regression tests and their fixtures.
- `pathwaygenie/`: the bundled analysis tool, HMM panel and its own documentation.

Keep the complete checkout together. Retired pipeline snapshots, the unused AI
example configuration and a one-off report styling patch have been removed;
their history remains in Git. Required internal modules and the Bakta database
repair helper are retained.

## One sample

```bash
conda activate metahopper-lean
repo="$HOME/bin/MetaHopper"
config="$repo/config.json"

python "$repo/MetaHopper.py" \
  -1 Sample01_R1.fq.gz -2 Sample01_R2.fq.gz -o Sample01 \
  -c "$config" -t 24 --memory 128 \
  --checkm --annotate bakta --pathways pathwaygenie
```

Keep an existing compatible assembly with `--assembly ASSEMBLY.fasta`; add
`--assembly-graph ASSEMBLY.gfa` if available. Reads remain necessary for coverage
and read-supported analyses. For additional genome bin versions, add
`--binning metabat2` (or `comebin`, `taxvamb`); see [binning](secondary-binning.md).

## Continue or add analyses

```bash
python "$repo/MetaHopper.py" --resume Sample01 \
  --checkm --annotate bakta --pathways pathwaygenie
```

`--resume` restores saved inputs/settings, then applies explicit overrides.
Using the same `-o` directory with the original inputs also permits checkpoint
reuse. Compatible completed stages are reused; missing or changed dependencies
rerun. Do not add `--force-overwrite` when you want reuse. See [reuse](resume.md).

To work only on saved final bins:

```bash
python "$repo/helper_script/metahopper_postprocess.py" \
  -i Sample01 -c "$config" -t 24
python "$repo/helper_script/metahopper_pathways.py" run \
  -i Sample01 -c "$config" --rank genus -t 24 -j 3
python "$repo/helper_script/metahopper_report.py" -i Sample01 --bin-set final
```

Postprocessing assesses genus bins with CheckM and runs Bakta/PathwayGenie.
For CheckM at all requested ranks, use the main resume command with `--checkm`.
The report helper rebuilds HTML and ZIP from saved results; it does not fill in
missing analyses. Share the extracted `metahopper_portable.zip` contents for local
inspection, bin FASTA downloads, annotations and graphs. No hosted service is required.

## Summarize several samples

Put sample output folders under a project directory:

```bash
python "$repo/helper_script/metahopper_summary.py" \
  --source /data/project -o /data/project/Summary
python "$repo/helper_script/metahopper_gene_content.py" \
  --source /data/project -o /data/project/Gene_content
```

The summary writes sample, bin-quality and pathway TSVs, JSON, a local HTML report
and `metahopper_summary.zip`. It reads saved metrics; missing quality stays empty.
It makes no model/API calls. HMM panel completion and route status are reported
as saved evidence, not proof of metabolic function.

The gene-content tool produces the comparative presence/absence/pseudogene and
HMM matrices, with SVG/PNG/TSV exports. It selects named genera with saved
completeness **>20% in at least one sample** and checks for missing/stale required
analyses before export. See [comparative matrices](gene-content.md).
Use repeated `--run RUN` instead of `--source` on either tool to choose samples
explicitly. Results from incomplete runs are identified by the summary; the
matrix completeness check remains strict.

## Run a collection

For a short list, a shell loop around the main command is sufficient. For a
reusable list, create a tab-separated manifest (paths relative to that file):

```text
sample	read1	read2	run
Sample01	reads/Sample01_R1.fq.gz	reads/Sample01_R2.fq.gz	results/Sample01
Sample02	reads/Sample02_R1.fq.gz	reads/Sample02_R2.fq.gz	results/Sample02
```

```bash
python "$repo/helper_script/metahopper_batch.py" \
  --manifest samples.tsv --task run --log-dir batch_logs --plan -- \
  -c "$config" -t 24 --memory 128 --checkm --annotate bakta --pathways pathwaygenie
```

Inspect the printed commands, then remove `--plan` to execute. Jobs run
sequentially with per-sample logs and `batch_status.json`. A failed sample stops
the batch; `--keep-going` continues but still exits nonzero if any sample fails.
Optional manifest columns are `assembly`, `assembly_graph` and `host`.
For saved runs, only `sample` and `run` columns are required:

```bash
python "$repo/helper_script/metahopper_batch.py" \
  --manifest runs.tsv --task resume --log-dir batch_logs -- --checkm
python "$repo/helper_script/metahopper_batch.py" \
  --manifest runs.tsv --task report --log-dir report_logs
```

`--task postprocess` is also available. The batch helper adds no analysis flags
by default; in particular, request `--checkm` explicitly. It does not publish results.

## Why original and reassembled contigs appear together

The final assembly uses accepted reassemblies for eligible source bins, and
retains original contigs for bins whose reassembly was rejected, skipped or not
attempted. Seeing both prefixes across the plot is expected. It should not show
both versions of the same source bin. Audit saved provenance with:

```bash
python "$repo/helper_script/metahopper_provenance.py" -i Sample01
```

A mixed-source warning is a reason to inspect that run's source records and
reassembly outcomes; never remove all original contigs just because of their prefix.

The plot's colour choices focus on bins, taxonomy and source. Marker size can use
length, GC, coverage or coding density, with linear, root, square, cube and log
scales, or uniform points. These controls change appearance, not membership.
