# Troubleshooting

## No source graph mapping

A missing graph mapping means the report cannot connect the selected final
contigs to a supported source graph. It does not by itself mean the assembly
failed. Inspect `assembly_graphs.final.json`: `counts`, `warnings` and `unmapped`
show how much was mapped and why other contigs were excluded.

`preliminary_graph_unavailable_or_unmatched` usually concerns original fallback
contigs whose matching preliminary graph was not retained or could not be
matched. A graph from a **rejected reassembly** cannot supply the original
contigs' true topology. For example, a supplied FASTA with no graph plus rejected
reassemblies can legitimately yield zero mapped graphs.

For an existing run, supply the original matching GFA1:

```bash
python metahopper_report.py -i /data/project/Sample01 --graph /data/source/assembly.gfa
```

New runs accept `--assembly assembly.fasta --assembly-graph assembly.gfa`.
MEGAHIT runs may recover an overlap graph from retained outputs without
reassembling reads. Deleted intermediate segments/links are not fully recoverable.
Duplicate exact matches, rotated circular sequences, GFA2 and unnamed paths can
prevent safe mapping. See [graph scope and limits](graphs.md).

## Report is updated locally but the client sees the old view

Update both repository checkouts. Run the publisher without `--skip-refresh`,
confirm the correct bucket and project prefix, and wait for successful upload.
A `--dry-run` never updates S3. Viewer frontend changes additionally require a
successful Amplify deployment. Confirm the account belongs to the intended
project group. See [backend publication](backend.md#refresh-and-share-an-updated-viewer).

## Graph/FASTA downloads fail

Publishing only HTML does not publish sequences. Use the asset-aware publisher.
For graph nodes with no embedded/available source sequence, download the matching
GFA and choose it locally in the graph dialog. Multi-segment report contigs are
not silently substituted for selected source nodes. Missing `S` sequences or
invalid lengths produce an explicit error instead of an incomplete FASTA.

## Annotation is missing or stale

A report refresh imports saved annotations; it cannot create missing Bakta output.
Check `final/annotation/<rank>/summary.tsv` and per-bin `result.json`, confirm the
annotated rank and bacterial eligibility, then run the
[standalone annotation command](annotation.md#annotate-an-existing-run).
Changed bin FASTAs invalidate earlier annotations. Failed or stale entries are
not current gene calls. Changing the viewer's rank does not annotate another rank.

## Bakta database compatibility or genetic code

Check the actual Bakta version and database `version.json`. Bakta 1.10.x requires
schema 5.x. Verify `bakta_db` points at the prepared database, not a software
checkout. Do not change metadata to pretend an incompatible schema is compatible.

Vidania now defaults to table 11. Existing code-4 annotations are not silently
rewritten; remove an erroneous explicit code-4 metadata override and rerun just
the affected bins. The changed code invalidates their annotation cache. Valid
unchanged annotations can be reused. See [translation metadata](annotation.md).

## Resume repeats a stage

Reuse requires compatible inputs, options, tool/database metadata, completion
proofs and required outputs. A plain nonempty directory is insufficient.
Failures, missing outputs and legacy stages without proof can rerun once.
Paths/size/mtime changes can invalidate a checkpoint. Do not use
`--force-overwrite` to repair report presentation; it reruns enabled analyses.
See [resume and reuse](resume.md).

## Optional analysis failed but the pipeline finished

The main pipeline can retain useful upstream results and record optional failures
as warnings. Read `pipeline_status.json`, tool logs, annotation summaries and
pathway `bin_qc.csv`; inspect the actual affected bins. Retry the failed module,
then regenerate and publish. Missing quality/function values are not zeros.

## Missing executables in a scheduled job

Confirm the job uses `metahopper-lean` and sees `conda` and required executables.
Configure absolute launcher paths when the scheduler does not initialize your
interactive shell. `tools` entries are argument arrays, not shell commands.
MAFFT/IQ-TREE and inspection tools must be on the calling environment's `PATH`.

## Publication staging runs out of space

Choose `--staging-dir` on a filesystem with enough bytes and inodes for one
sample's copied/compressed assets. The publisher stages one sample at a time.
Retrying after resolving the error preserves earlier successful publications.
Do not delete source graphs or provenance as a staging workaround.

## Reporting a problem

Provide the MetaHopper version and Git commit, exact command with sensitive
values removed, stage and module status, and relevant tool-log error. Note the
bin set/rank and source graph scope when relevant. Do not post client sequences,
credentials or full private run logs to a public issue.
