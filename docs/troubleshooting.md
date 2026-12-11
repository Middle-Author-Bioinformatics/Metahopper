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
python helper_script/metahopper_report.py -i /data/project/Sample01 --graph /data/source/assembly.gfa
```

New runs accept `--assembly assembly.fasta --assembly-graph assembly.gfa`.
MEGAHIT runs may recover an overlap graph from retained outputs without
reassembling reads. Deleted intermediate segments/links are not fully recoverable.
Duplicate exact matches, rotated circular sequences, GFA2 and unnamed paths can
prevent safe mapping. See [graph scope and limits](graphs.md).

## An extracted report shows old results

[Refresh the report and ZIP](backend.md#refresh-a-local-report), then extract the new
ZIP into a fresh folder and open its `metahopper_report.html`.

## Graph/FASTA downloads fail

Extract the entire ZIP and keep its folder structure. For graph nodes that need
a source sequence, select the matching GFA from the extracted folder in the graph dialog. Multi-segment report contigs are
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
then regenerate the report and ZIP. Missing quality/function values are not zeros.

## Missing executables in a scheduled job

Confirm the job uses `metahopper-lean` and sees `conda` and required executables.
Configure absolute launcher paths when the scheduler does not initialize your
interactive shell. `tools` entries are argument arrays, not shell commands.
MAFFT/IQ-TREE and inspection tools must be on the calling environment's `PATH`.

## Report ZIP fails to build

Check `portable_package.json` and free space on the run filesystem. See
[portable sharing](sharing.md#compression) for package contents and failure behavior.

## Reporting a problem

Provide the MetaHopper version and Git commit, exact command with sensitive
values removed, stage and module status, and relevant tool-log error. Note the
bin set/rank and source graph scope when relevant. Do not post client sequences,
credentials or full private run logs to a public issue.
