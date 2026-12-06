# Running an analysis

Run from the complete checkout with the `metahopper-lean` environment active.
`MetaHopper.py` is case-sensitive on Linux. Commands below assume the optional
environments and databases in [installation](installation.md) and
[configuration](configuration.md) have been prepared.

## Paired short reads

```bash
python MetaHopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01 \
  -t 24 --memory 128
```

This enables Tiara, phyloFlash, guarded reassembly and endosymbiont inspection
by default. CheckM, Bakta and PathwayGenie are opt-in. `--memory` is in GB and
is a pipeline/tool setting, not an operating-system memory limit.

For a reduced workflow using only the base environment and NR/taxdump:

```bash
python MetaHopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01 \
  -t 24 --memory 128 \
  --prefilter none --skip-phyloflash --skip-reassembly --inspect off
```

Disabling Tiara changes which contigs are searched. This example still filters
short contigs and configured excluded kingdoms. Supply a single-end input with
`-1` alone; the main workflow always needs reads, including when an assembly is
supplied. The main CLI accepts one library per invocation, not a folder. The batch wrapper
requires paired reads and discovers top-level `*_R1.fq.gz` / `*_R2.fq.gz` or
`*_R1.fastq.gz` / `*_R2.fastq.gz` pairs. It has project-specific exclusions, output
names and automatic AWS publication; inspect `python run_metahopper_batch.py --help`
and `--plan` before executing a batch. It is not a general-purpose offline folder runner.

## Subtract host reads

Add `--host /data/references/host.fna.gz` to filter QC reads before MEGAHIT.
By default, either mate mapping removes the whole pair; `--host-keep-orphans`
rescues an unmapped mate as a single read. Use a curated host-only reference,
particularly when studying symbionts. See [host subtraction](host-filtering.md)
for cache settings, output counts and resume behavior.

## Existing assembly and matching graph

```bash
python MetaHopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --assembly assembly.fasta --assembly-graph assembly.gfa.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01 \
  -t 24 --memory 128
```

`--assembly` skips MEGAHIT. `--assembly-graph` requires the matching assembly and
accepts GFA1, plain or gzip. It is copied into the run for later review. Reads
are still used for QC, coverage and read recruitment. FASTA alone cannot supply
assembly connections. See [graph sources and mappings](graphs.md#graph-sources-and-mappings).

## Add quality and functional analysis

Append any of these options to a new analysis or an explicit resume:

```bash
python MetaHopper.py --resume /data/project/Sample01 \
  -c /data/config/metahopper.json -t 24 \
  --checkm --annotate bakta --annotation-rank genus \
  --pathways pathwaygenie --pathway-rank genus --pathway-jobs 3
```

This enables real extra analyses and can take substantial time. Verified
upstream stages are reused; stages without a compatible completion proof may
run again. To operate strictly on saved final bins, use the standalone modules
or [existing-final postprocessing](backend.md#add-analysis-to-saved-final-bins).

## Workflow and defaults

The default partitions are phylum, class, order, family, genus and species. Bins
without sufficient rank resolution receive higher-rank fallback names; small
bins merge upward. Reassembly uses genus by default. The candidate must retain
at least 95% of original sequence at 95% identity, have 95-125% of original total
length, and reduce contig count by at least 10% or increase N50 by at least 20%.
Otherwise original contigs are kept. Final taxonomy is inherited rather than
searched again with DIAMOND.

The classification search uses up to 10 evenly spaced ORFs per contig by default.
It is a taxonomic sample, not exhaustive annotation; Bakta and PathwayGenie
perform their own gene analysis. Composition is exported for manual curation,
not automatic coverage/GC/k-mer bin splitting.

`--rescue-eukarya` allows high-coding-density Tiara eukaryotic calls to enter
the taxonomic search. It is not a eukaryotic gene-annotation pipeline.

See [command defaults](reference.md), [resume semantics](resume.md), and
[backend batch operations](backend.md#sequential-batches).
