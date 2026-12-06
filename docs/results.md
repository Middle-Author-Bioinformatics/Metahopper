# Results and interpretation

## Run layout

`RUN` is the directory passed to `-o`. The initial analysis writes preliminary
partitions at the root; the consolidated retained result is under `final/`.
Even `--skip-reassembly` produces `final/`.

| Path within RUN | Meaning |
| --- | --- |
| `run.json` | Saved arguments, configuration, version and run outcome |
| `pipeline.log`, `pipeline_status.json` | Stage timeline and latest overall/per-stage state |
| `logs/`, `logs/commands.jsonl` | Tool logs and recorded commands |
| `work/checkpoints/` | Completion proofs used for compatible reuse |
| `qc/fastp.html`, `qc/fastp.json` | Read QC report and structured statistics |
| `host_filter/summary.json` | Reference, pairing policy and removed/retained counts when host subtraction was requested |
| `megahit/final.contigs.fa` or `assembly/preliminary_contigs.fasta` | Initial length-filtered assembly, depending on source |
| `megahit/assembly.gfa`, `megahit/assembly_graph.json` | De novo overlap graph and export provenance when available |
| `assembly/preliminary_graph.gfa` or `.gfa.gz` | Retained user-supplied graph when provided |
| `classification/contig_classification.tsv` | Preliminary per-contig taxonomy and metrics |
| `classification/excluded_animal_plant_contamination.fasta` | Contigs excluded by configured kingdom calls |
| `bins/<rank>/` | Preliminary taxonomic FASTAs, memberships and summaries |
| `binarena/binarena_input.tsv` | Preliminary contig metrics and ordinations |
| `reassembly/<rank>/<bin>/result.json` | Candidate acceptance/rejection/skip/failure and reason |
| `final/assembly/consolidated_contigs.fasta` | Retained original plus accepted reassembled contigs |
| `final/assembly/contig_provenance.tsv` | Mapping of final IDs to original/reassembled source records |
| `final/classification/contig_classification.tsv` | Final inherited taxonomic calls and contig metrics |
| `final/bins/<rank>/*.fasta`, `summary.tsv`, `bin_membership.tsv` | Final bin sequences, metrics and membership |
| `final/binarena/binarena_input.tsv` | Final contig metrics and ordinations |
| `final/checkm.tsv` | Saved quality results when CheckM was run |
| `final/annotation/<rank>/` | Bakta outputs, normalized features, cache/status records |
| `final/pathways/<rank>/` | PathwayGenie HMM results, component evidence and manifests |
| `inspection/inspection.json` | Coverage/junction inspection and optional tree outcomes |
| `assembly_graphs.final.json` | Graph catalogue when generated separately or by the publisher |
| `metahopper_report.html` | Interactive Bins, BinaRena and Annotation report |
| `report_support/run_info.json`, `report_support/full_run.log` | Downloadable provenance and saved execution logs |

Some files exist only when their stage was requested and completed. An empty or
missing module is not a biological zero. A `completed` run may include optional
stage warnings; read `pipeline_status.json` and the module manifests.

## Taxonomy and bins

Classification uses a bitscore-weighted vote over a configurable subset of
Prodigal ORFs. Default partitions are phylum through species. A bin may be named
after a higher called rank when a narrower assignment is missing or its total
sequence is too small. Domain-only catch-all bins can contain mixed lineages.
Taxonomic partitions are not automatically refined into strain-pure MAGs.

Composition (GC, k-mers and coverage) aids manual review. Plot proximity alone
does not prove shared organism origin. Missing ordination coordinates may reflect
length/point limits, not missing sequences in the assembly.

## Reassembly and retained assembly size

A candidate is accepted only if it meets sequence retention, length and
contiguity gates described in [usage](usage.md#workflow-and-defaults).
Rejected or failed candidates leave the original contigs in the final result.
The Bins table summarizes the recorded outcome and actual before/final contig
counts and sequence-size changes. It does not substitute a rejected candidate
assembly's metrics for the retained final-bin result.
A more attractive candidate graph is not evidence that its rejected sequence
should replace the original.

**Retained assembly** in the viewer excludes removed host/other filtered contigs
and includes accepted reassemblies. It is not the input host-inclusive assembly
size or relative read abundance. The partition figure accounts for the displayed
assembly once at the selected rank, including unbinned sequence; a name search
does not shrink that total. Nested ranks must not be summed together.

## Quality and functions

### Why some ranks have CheckM scores and others do not

| Entry point | Default CheckM behavior |
| --- | --- |
| `MetaHopper.py` | Off. `--checkm` assesses final bins at every rank in `--ranks`; default phylum, class, order, family, genus and species |
| `run_metahopper_batch.py` | Enables `--checkm`, therefore uses the main pipeline's requested ranks |
| `metahopper_postprocess.py` | Assesses saved final genus bins, reusing valid quality results where possible; preserves existing scores at other ranks |

The plain unbinned/catch-all `Unclassified` bin is excluded by the main CheckM
runner. Other bins can lack scores if their assessment failed or was never run.
Mixing full analyses with genus-only postprocessing can therefore produce all-rank
scores for some samples and genus-only scores for others. Check saved `run.json`,
`postprocess_status.json`, `final/checkm.tsv` and logs to establish a particular
sample's history. Refreshing HTML does not calculate missing CheckM estimates.

A higher-rank taxonomic partition can contain several genomes: its marker-based
quality estimates are not the quality of an individual MAG. Compare equivalent
ranks and interpret reduced symbionts in their lineage context.


CheckM completeness, contamination and strain heterogeneity describe the assessed
rank/bin. Genus quality scores do not establish phylum or family quality. Missing
scores remain `NA`; missing contamination is not zero. For highly reduced
symbionts, interpret marker-based estimates in their lineage context.

[Bakta](annotation.md) reports gene features for supported bacterial bins;
[PathwayGenie](pathways.md) reports evidence for a configured HMM panel.
Detected homologs do not establish expression, flux, activity or metabolite
exchange. Missing evidence does not prove absence. Failed, stale and unassessed
bins must remain distinct from analyzed bins with no accepted hits.

[Comparative matrices](gene-content.md) generated from Bakta use exact gene
symbols rather than newly inferred orthology. Their "Not detected" cells are
annotation results, not proof of evolutionary gene loss.

## Explore and export

Use the [viewer guide](viewer.md) for rank search, reset/back navigation, gene
filters and run downloads; use the [graph guide](graphs.md) for node selection,
source coverage and TSV/FASTA export. Share the complete report assets or publish
with the [backend publisher](backend.md); a lone HTML file cannot provide all
sequence and annotation downloads.
