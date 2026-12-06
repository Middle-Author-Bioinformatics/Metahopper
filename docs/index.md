# MetaHopper 1.226

MetaHopper turns short-read metagenomes into taxonomic contig partitions,
guarded reassembly candidates and interactive reports for manual review.
Optional modules add CheckM quality estimates, Bakta annotation, HMM pathway
evidence and comparative gene-content matrices.

This manual describes the **1.226 pre-shipment development version**. The 1.223 update established this version format after earlier internal 2.x
labels. Those identifiers remain in historical run records. See [version history](releases.md).

| I want to… | Start here |
| --- | --- |
| Install on a Linux server | [Installation](installation.md) and [configuration](configuration.md) |
| Analyze reads or an existing assembly | [Running an analysis](usage.md) |
| Understand output files and biological limits | [Results](results.md) |
| Curate contigs and export graph nodes | [Viewer](viewer.md) and [assembly graphs](graphs.md) |
| Add functions or compare gene content | [Bakta](annotation.md), [PathwayGenie](pathways.md), [matrices](gene-content.md) |
| Refresh client reports without repeating assembly | [Backend operations](backend.md) |
| Produce an evidence-based AI interpretation | [Optional AI summary](ai-summary.md) |
| Recover an interrupted run | [Resume and reuse](resume.md) |

!!! note "What a bin represents"
    A taxonomic bin may contain several genomes or strains. A label, gene call,
    graph connection or CheckM score does not establish a pure, complete genome.
    Review the evidence before treating a bin as an organism.

The pipeline runs on your analysis server. The separate
[metahopper-live portal](https://github.com/Middle-Author-Bioinformatics/metahopper-live)
authenticates clients and displays published reports; it does not run assembly.
