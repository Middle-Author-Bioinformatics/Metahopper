# Command-line workshop: local analysis and portable results

Use MetaHopper on your own Linux server. Reads, assemblies and results stay on
that server; these commands do not publish or upload anything. The primary
deliverables are FASTAs, TSV/CSV tables, annotation files, logs and portable ZIPs.
The HTML is a local way to inspect those results, not a hosted-service requirement.

## One entry point

Activate the installed base environment and work from the complete checkout:

```bash
conda activate metahopper-lean
cd "$HOME/bin/MetaHopper"
python metahopper_cli.py --help
```

Use `python /path/to/MetaHopper/metahopper_cli.py` from other directories.
This dispatcher calls the existing modules with their existing arguments. It
does not introduce a second set of analysis defaults or remove the old commands.
Students need not learn which Python files are internal implementation modules.

| Workshop task | Command |
| --- | --- |
| Analyze one library or resume it | `run` |
| Process an explicit list of samples | `batch` |
| Add CheckM/Bakta/PathwayGenie to completed final genus bins | `postprocess` |
| Add just one analysis | `annotate`, `pathways` |
| Validate and compare gene content | `gene-content` |
| Explain retained original/reassembled sequences | `provenance` |
| Create separate candidate MAG bins | `binning` |
| Rebuild local HTML and ZIP from saved results | `report` |
| Diagnose the installation | `diagnose` |

`COMMAND --help` shows the complete module's options. `package`, `graphs` and
`inspect` are also available for more focused work.

## 1. Check the installation

Complete [installation](installation.md), then save the student's diagnostic log:

```bash
python metahopper_cli.py diagnose --name "First Last" \
  --config "$HOME/.config/metahopper/config.json"
```

See the installed `diagnose --help` for output location and other options. Keep
the log with your workshop troubleshooting notes. A passing installation check
does not substitute for inspecting a sample's completion status.

## 2. Run one library

```bash
python metahopper_cli.py run \
  -1 /data/workshop/reads/Sample01_R1.fq.gz \
  -2 /data/workshop/reads/Sample01_R2.fq.gz \
  -o /data/workshop/results/Sample01 \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 \
  --checkm --annotate bakta --pathways pathwaygenie
```

For single-end data omit `-2`. An existing assembly can be supplied with
`--assembly assembly.fasta`; a matching GFA can be supplied with
`--assembly-graph assembly.gfa`. Reads are still required. CheckM is enabled
explicitly and assesses the requested ranks (normally phylum through species).
Bakta and PathwayGenie normally process genus bins, avoiding repeated work on
nested partitions. [Read QC](read-qc.md) retains disjoint pairs, merged fragments
and passing orphans; [host subtraction](host-filtering.md) is available with
`--host FASTA`.

Resume a stopped run with its saved input paths/settings:

```bash
python metahopper_cli.py run --resume /data/workshop/results/Sample01 \
  -c "$HOME/.config/metahopper/config.json" -t 24 --memory 128
```

Compatible completed work is reused. Missing or incompatible work can rerun;
this is not a presentation-only refresh. Do not add `--force-overwrite` merely
to update a report. The main pipeline can finish with analysis warnings: inspect
`pipeline_status.json`, `logs/warnings.txt` and the gene-content validation audit.

## 3. Process a collection without guessing filenames

Create an explicit **tab-delimited** manifest. For example, copy
[`examples/cli/samples.tsv`](https://github.com/Middle-Author-Bioinformatics/MetaHopper/blob/main/examples/cli/samples.tsv)
into `/data/workshop/samples.tsv` and edit it:

```tsv
sample	run	read1	read2
Sample01	results/Sample01	reads/Sample01_R1.fq.gz	reads/Sample01_R2.fq.gz
Sample02	results/Sample02	reads/Sample02.fq.gz	""
```

Paths are resolved relative to the manifest file. Blank `read2` means single-end.
Sample names and resolved output directories must be unique. Optional columns
`assembly`, `assembly_graph` and `host` are per-library input paths. The helper
validates every row before launching a job; it does not scan a directory and
accidentally add old or superseded runs.

First review the commands, then execute the same job without `--plan`:

```bash
python metahopper_cli.py batch \
  --manifest /data/workshop/samples.tsv --task run \
  --log-dir /data/workshop/batch-logs --plan -- \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 --checkm --annotate bakta --pathways pathwaygenie
```

Jobs run **sequentially**, so `-t 24` is not multiplied by the number of samples.
Each invocation gets a separate sample log; `batch_status.json` records commands,
times, return codes and completion. A failed sample stops the batch by default.
`--keep-going` attempts later samples and still exits unsuccessfully if any fail.
For run/resume jobs the helper also treats a pipeline-recorded failed stage as
a failure even if the underlying process returned zero.

Tasks `resume`, `postprocess`, `report` and `binning` need only `sample` and `run`
columns, pointing to saved runs. Arguments after `--` go to the chosen module;
input/output paths belong in the manifest. `binning` runs the selected secondary
method independently on each sample; it does not pool assemblies into one bin set.
The older project-specific `run_metahopper_batch.py` is not this generic local
batch interface.

## 4. Add analyses to saved final bins

For a completed run with intact final-bin and classification files:

```bash
python metahopper_cli.py postprocess \
  -i /data/workshop/results/Sample01 \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 --pathway-jobs 3
```

This runs/reuses CheckM, Bakta and PathwayGenie at **genus** rank and refreshes
the local report/ZIP. It preserves the final bin sequences and does not repeat
QC, assembly or preliminary NR searches. It requires a completed saved run;
use `run --resume` for an interrupted upstream analysis. Existing CheckM scores
at other ranks are preserved; this postprocessor does not calculate missing
other-rank scores. Use the main `run --resume ... --checkm --ranks
phylum,class,order,family,genus,species` workflow when all ranks need assessment.

For a cohort, use `batch --task postprocess` with a two-column manifest. For
selected individual analyses see [Bakta](annotation.md) and
[PathwayGenie](pathways.md).

## 5. Read the files and explain mixed contig names

| File or directory | Inspect it for |
| --- | --- |
| `pipeline_status.json`, `pipeline.log`, `logs/` | Completed, failed, skipped and reused stages |
| `final/assembly/consolidated_contigs.fasta` | Current retained assembly |
| `final/assembly/contig_provenance.tsv` | Each final contig's original source |
| `final/bins/<rank>/summary.tsv`, `*.fasta` | Taxonomic partitions and saved quality metrics |
| `final/annotation/genus/` | Bakta features, proteins, DNA, GenBank/GFF and per-bin status |
| `final/pathways/genus/` | HMM hits, component evidence, pathway tables and run provenance |

`MH_original_*` means an original contig was **retained in the final assembly**.
`MH_reassembled_*` means it came from an **accepted** reassembly. The final
assembly uses accepted reassembly contigs for that source bin, or retains its
originals if reassembly failed, was rejected, or was skipped. It does not
intentionally append the before-and-after versions of the same accepted source
bin. Reassembly is guarded by sequence-retention and size-growth checks; many
attempts legitimately keep the originals.

Therefore a final BinaRena plot can contain both naming styles across bins.
`retained: true` means the plotted contig is in the retained assembly; it does
not mean it was reassembled. Current final repartitioning may give contigs from
different source bins the same displayed genus, so consult source provenance
rather than the displayed taxonomic label alone. Nor does “original” mean that
the contig is known to be wrong. For example, `MH_original_Sodalis_*` is a
retained original; its prefix alone does not tell you the rejection reason.

Audit the actual source bins and saved reassembly outcomes:

```bash
python metahopper_cli.py provenance \
  -i /data/workshop/results/Sample01 \
  -o /data/workshop/Sample01_contig_sources.tsv
```

The audit checks that FASTA/provenance IDs agree and rejects a source bin with
both original and reassembled source types. It reports counts, bases and the
saved outcome/reason. It never rewrites the assembly or its plot.

## 6. Compare a deliberately selected cohort

Avoid including both an old run and its replacement as independent samples.
Repeat `--run` to choose the biological samples explicitly:

```bash
python metahopper_cli.py gene-content \
  --run /data/workshop/results/Sample01 \
  --run /data/workshop/results/Sample02 \
  -o /data/workshop/Symbiont_gene_content
```

The command validates required saved analyses before exporting. It includes
named genera whose saved completeness is strictly **>20% in at least one
sample**. Missing analyses stop export; unrecovered taxa and assay limitations
are separate cases. See [comparative matrices](gene-content.md) for the Bakta and
PathwayGenie evidence views and offline SVG/PNG/TSV exports.

## 7. Re-bin and share locally

[Secondary binning](secondary-binning.md) covers MetaBAT2, COMEbin and TaxVAMB.
Use MetaBAT2 for the simpler CPU exercise; demonstrate preparation and saved
results for neural binners when workshop compute/time is limited. Learning and
clustering are real analysis jobs, not instant plotting operations.

Refresh a sample's portable results after its analyses are complete:

```bash
python metahopper_cli.py report -i /data/workshop/results/Sample01 --bin-set final
```

Share `Sample01/metahopper_portable.zip`. Extract the whole ZIP before opening
the HTML. TSV/CSV, FASTA, GFF and GenBank files can be inspected with ordinary
local tools; no account or web server is required. Binning helpers create their
own `alternative_binning.zip`; they do not silently substitute candidate bins
into the canonical sample report. Keep the original run and reads for resume.

## Suggested workshop segment

Use an installed environment and a small library plus a completed real run.
Students: (1) read diagnostics, (2) plan a manifest batch, (3) launch/resume one
library, (4) add a saved-bin analysis, (5) inspect TSVs and source provenance,
(6) prepare/re-bin prokaryotic contigs, and (7) export portable results. Use
precomputed **real** results for steps that cannot finish within class time.
Record the software revision and environment versions with every exercise.
