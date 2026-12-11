# PathwayGenie

PathwayGenie is bundled under `pathwaygenie/`, including its 114-profile source
collection, model provenance, pathway rules and HMM libraries. It calls ORFs with
Prodigal and searches with HMMER independently of Bakta. No separate checkout or
HMM download is needed. The base environment supplies the required executables.

## Run on a new or existing analysis

Add `--pathways pathwaygenie --pathway-rank genus --pathway-jobs 3` to the main
pipeline, or run on saved final bins:

```bash
python helper_script/metahopper_pathways.py check
python helper_script/metahopper_pathways.py run \
  -i /data/project/Sample01 -c /data/config/metahopper.json \
  --rank genus --bin-set final -t 24 -j 3
python helper_script/metahopper_report.py -i /data/project/Sample01 --pathways-rank genus
```

With 24 worker threads and three concurrent bins, each HMMER job receives eight
worker CPUs. Prodigal is single-threaded; minor coordinator overhead is extra.
The wrapper writes `final/pathways/genus/`. Repeating the command reuses compatible
ORF and search outputs. To import an existing extracted output directory, see
`python helper_script/metahopper_pathways.py import --help` and specify `--results-dir`.

## Read the results

| File | Interpretation |
| --- | --- |
| `pathway_heatmap.csv` | Percent of configured **scored components** supported, not percent functional activity or abundance |
| `pathway_status.csv` | Target-panel complete/partial/no detection/bin failed |
| `route_status.csv` | Evidence for the selected conventional reaction set, including missing/unmeasured steps |
| `pathway_summary.long.csv` | Numerators, denominators, missing components and interpretation notes |
| `accepted_hits.csv`, `review_hits.csv` | Accepted support and candidates/fragments/ambiguities needing review |
| `component_evidence.long.csv`, `component_definitions.csv` | Trace from each configured component to proteins and assay scope |
| `neighborhoods.csv`, `operon_candidates.csv` | Same-contig context and matches to reference patterns |
| `bin_qc.csv`, `run_manifest.json`, `config_used.json` | Per-bin success, provenance, software, hashes and configuration |

A score of 100 means the scored target panel has support; unmeasured reactions
may still prevent a complete route. Failed bins are `NA`, not all-zero rows.
No accepted hit differs from an unassayed component or a fusion-only assay with
no fusion hit. Neighborhoods do not bridge contigs or prove transcription.

The report's **Annotation → Pathways** view includes summary coverage, panel
genes, accepted/missing/review evidence, protein details and filtered TSV exports.
Stale or failed bins do not supply negative biological calls. Regenerating a
report reads saved results; it does not launch HMM searches.

## Assay details

The module applies model-specific curated score cutoffs and coverage rules;
it does not use one universal E-value to assign every function. Bin-wide evidence
and local neighborhood/operon heuristics are separate results. The panel covers
selected conventional biosynthetic reactions, not every alternative route.
For fast-evolving reduced symbionts, missed ORFs and divergent homologs need
additional investigation.

Read the [full bundled PathwayGenie manual](https://github.com/Middle-Author-Bioinformatics/MetaHopper/blob/main/pathwaygenie/README.md)
for model cutoffs, fusion handling, pathway definitions, unassayed steps,
reference operons, configuration changes, cache rules and source attribution.
Changing the HMM library or gene-calling settings can require new external
searches; changing post-search rules can reuse raw searches. Preserve raw outputs.
