# Backend operations and publication

## Architecture

The Linux backend runs batch analyses, stores the complete results and publishes
selected reports to private S3. The separate Amplify/Cognito
[metahopper-live application](https://github.com/Middle-Author-Bioinformatics/metahopper-live)
authenticates clients, lists their authorized project and embeds each sample's
report. Clients do not submit assembly jobs through this viewer. There is no
MetaHopper web daemon to keep running on the analysis server.

Keep three locations distinct: the pipeline checkout, the viewer/publisher
checkout, and a project directory containing one run folder per sample.
The examples use `$HOME/bin/MetaHopper`, `$HOME/bin/metahopper-live`, and
`/data/project`. Configure the tools/databases first using
[installation](installation.md) and [configuration](configuration.md).

## Start and monitor a sample

Use `tmux` or your scheduler so a dropped SSH connection does not terminate a
long analysis. Do not run two writers in the same output directory.

```bash
tmux new -s metahopper
conda activate metahopper-lean
python "$HOME/bin/MetaHopper/MetaHopper.py" \
  -1 /data/reads/Sample01_R1.fastq.gz -2 /data/reads/Sample01_R2.fastq.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01 \
  -t 24 --memory 128 --rescue-eukarya --checkm --annotate bakta \
  --pathways pathwaygenie --pathway-jobs 3
```

Detach from tmux with **Ctrl+B, then D**; return with `tmux attach -t metahopper`.
This example runs all named optional analyses and therefore requires their tools
and databases. See [usage](usage.md) for a reduced workflow.

```bash
tail -n 30 /data/project/Sample01/pipeline.log
cat /data/project/Sample01/pipeline_status.json
```

Check optional-module failures and warnings even when `run.json` says
`completed`. Detailed tool stdout/stderr and command records are in `logs/`.
Resume with `python "$HOME/bin/MetaHopper/MetaHopper.py" --resume /data/project/Sample01`.
See [reuse rules](resume.md) before changing options or forcing work.

## Refresh and share an updated viewer

For changes to report presentation, update both complete checkouts:

```bash
conda activate metahopper-lean
git -C "$HOME/bin/MetaHopper" pull --ff-only
git -C "$HOME/bin/metahopper-live" pull --ff-only
```

Use the publisher from the **viewer repository**. It finds existing
`SOURCE/*/metahopper_report.html` files, so create a missing report first with
`metahopper_report.py -i RUN`. Set your actual bucket from the deployed viewer's
`amplify_outputs.json` → `storage.bucket_name`. The backend needs AWS CLI v1 or
v2 and its normal publishing credentials; these are separate from client logins.

Stage and check one report first:

```bash
BUCKET="YOUR_GENERATED_BUCKET_NAME"
python "$HOME/bin/metahopper-live/scripts/publish_reports.py" \
  --source /data/project --sample Sample01 \
  --pipeline-dir "$HOME/bin/MetaHopper" \
  --bucket "$BUCKET" --prefix reports/phoridae/ \
  --staging-dir /data/project/.publish-staging --dry-run
```

`--dry-run` **does regenerate local reports and stage assets**, but uploads
nothing. Remove it from the same command to publish. Remove `--sample Sample01`
to publish all eligible samples; repeat `--sample` to choose several. Add
`--profile YOUR_PROFILE` when using a named AWS profile. Leave enough free space
and inodes for one staged sample, including its large graph assets.

Omit `--skip-refresh` for normal updates. The publisher refreshes graph
catalogues and HTML from saved outputs, and may retry a missing MEGAHIT graph
export. It does **not** rerun read assembly, NR classification, CheckM, Bakta or
HMM searches. Assets upload before their report HTML and taxonomy search index;
remote objects are not deleted. Wait for `Published N/M`, then verify the report
and a download using the intended client account. Share the existing viewer URL.

| Change | Required work |
| --- | --- |
| Report styling, graph UI, hover, exports, saved results display | Pull pipeline/viewer code, regenerate and republish |
| New CheckM, Bakta or pathway results | Run that analysis first, then regenerate/republish |
| Old Vidania annotation made with code 4 | Correct any explicit metadata override, reannotate those bins with code 11, then republish |
| Viewer frontend or Cognito/IAM infrastructure | Successful Amplify deployment of the viewer changes |
| Comparative gene-content matrix | Generate a separate cohort report; it is not automatically added to the sample portal |

Updating an HTML report does not itself update the hosted copy. Publishing
reports does not deploy changed viewer application code.

## Project access and naming

The current companion viewer defines these destinations; use the mapping from
your actual deployment if it has been customized:

| Project | Client Cognito group | S3 prefix |
| --- | --- | --- |
| Phoridae | `phoridae-viewers` | `reports/phoridae/` |
| Aphrophora | `aphrophora-viewers` | `reports/aphrophora/` |
| Sample reports | `sample-reports` | `reports/sample-reports/` |

Choose the destination explicitly. The publisher does not infer it from your
local folder name. The optional `metahopper-admins` group reads all configured
projects; use it for trusted staff. Keep the bucket private. The viewer repository
contains deployment/account instructions and `scripts/belly-iam-policy.json`
for the server's publishing principal; that policy is not a client policy.

To rename or exclude future publications, place this file at
`/data/project/report_publication.json`:

```json
{
  "schema": "metahopper-publication-1",
  "samples": {
    "Sample01-old": null,
    "Sample01-2": "Sample01"
  }
}
```

This publishes `Sample01-2` as `Sample01` without moving analysis folders or
changing internal scientific IDs. Excluded reports already on S3 are not deleted
by this file. `--sample` always selects the **source folder name**. See the
[viewer publication documentation](https://github.com/Middle-Author-Bioinformatics/metahopper-live#published-names-and-excluded-runs)
for collision rules and removal procedures.

## Add analysis to saved final bins

Annotate selected current bacterial bins, then republish:

```bash
python "$HOME/bin/MetaHopper/metahopper_annotate.py" \
  -i /data/project/Sample01 -c /data/config/metahopper.json \
  --rank genus --bin-set final --bins YOUR_BIN_STEM -t 24
```

Run/reuse pathways separately:

```bash
python "$HOME/bin/MetaHopper/metahopper_pathways.py" run \
  -i /data/project/Sample01 -c /data/config/metahopper.json \
  --rank genus --bin-set final -t 24 -j 3
python "$HOME/bin/MetaHopper/metahopper_report.py" -i /data/project/Sample01
```

For **CheckM only** across completed final genus bins:

```bash
python "$HOME/bin/MetaHopper/metahopper_postprocess.py" \
  --source /data/project -c /data/config/metahopper.json \
  --checkm-only --skip-report -t 24 --memory 64
```

Use `-i /data/project/Sample01` instead of `--source` for one run, or repeat
`--sample NAME` with `--source`. CheckM checkpoints are reused. This mode leaves
assembly, NR, mapping and final bin FASTAs intact and does not run annotation or
pathways. It writes `postprocess_status.json` and `postprocess.log`.

Omitting `--checkm-only` runs the postprocessor's CheckM, Bakta and PathwayGenie
workflow on existing final genus bins, with all three tools configured. Use
`--skip-report` when the next publisher invocation will refresh the report once.
A report refresh alone never supplies missing analysis results.

## Sequential batches

`run_metahopper_batch.py` discovers paired `_R1/_R2.fq.gz` or `.fastq.gz` files
and runs samples sequentially. It enables CheckM, Bakta and PathwayGenie. New runs
also enable `--rescue-eukarya` and skip phyloFlash. Existing runs restore their
saved arguments with explicit analysis options. The wrapper has project-specific
legacy defaults (including one excluded sample); inspect the plan first and
always provide your own bucket/prefix:

```bash
python "$HOME/bin/MetaHopper/run_metahopper_batch.py" \
  --source /data/project --pipeline-dir "$HOME/bin/MetaHopper" \
  --publisher "$HOME/bin/metahopper-live/scripts/publish_reports.py" \
  -c /data/config/metahopper.json --sample Sample01 \
  --bucket "$BUCKET" --prefix reports/phoridae/ -t 24 --memory 128 --plan
```

Replace `--plan` with `--preflight-only` to check tools, databases and publishing
credentials. Remove it to execute. `--reuse-audit` reports saved reuse decisions
without analysis or uploads; `--existing-final-only` selects compatible completed
runs for postprocessing without rebuilding their final bins. `--publish-only`
retries publication of verified outputs. Read `--help` before using
`--allow-recompute` or `--force-overwrite`; neither is needed for a viewer refresh.

## Retention

Keep the complete run (FASTA, provenance, classification, bins, source graphs,
annotation/pathway output, status records and logs), its site configuration and
software/database versions. Retain input reads and reference data according to
your project policy. The hosted report is a client deliverable, not a full backup.
Deleted intermediates/logs cannot always be reconstructed from HTML.
