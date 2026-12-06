# Subtract host reads before assembly

Use a curated host FASTA when host DNA dominates the library. MetaHopper aligns
post-QC reads to that reference with Bowtie2 and sends the retained reads to
MEGAHIT and subsequent coverage, recruitment, reassembly and inspection stages.
Host subtraction is **off unless `--host` is supplied**. Bowtie2 is already in the
base environment; provide your own host reference, with no extra database download.

```bash
python MetaHopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --host /data/references/host.fna.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01-hostfiltered \
  -t 24 --memory 128 \
  --checkm --annotate bakta --pathways pathwaygenie
```

## What is retained

Filtering happens **after trimming/overlap merging and before assembly**. Paired,
merged and passing-orphan streams remain disjoint; no read is duplicated.

| Post-QC input | Default action |
| --- | --- |
| Neither mate aligns to the host | Keep the pair |
| Either mate aligns to the host | Remove both mates |
| Merged fragment or single/orphan read aligns | Remove that record |
| Merged fragment or single/orphan read does not align | Keep as a single read |

`--host-keep-orphans` instead rescues the unmapped mate of a host-positive pair
as a single read. This improves retention but can retain host sequence that the
reference fails to represent. It does not rescue a mate that itself aligns.
Mapped reads are removed even with MAPQ 0; discordant host alignments also count.
The aligner uses end-to-end, very-sensitive mode. Divergent or partly host-derived
reads can remain, so this is depletion against one reference, not proof of microbial
origin or removal of all eukaryotic reads.

**Keep symbiont sequences out of the host FASTA.** Host assemblies can contain
bacterial contamination or integrated bacterial sequence; using those regions
can remove reads from organisms you intend to study. Include nuclear and, if
appropriate, organellar host sequence, after reviewing its provenance. A related
host reference may remove fewer reads than a reference from the sampled species.

Subtraction adds mapping time. It can reduce MEGAHIT's time and memory when a
substantial fraction of reads matches the host; total runtime is not guaranteed
to decrease. phyloFlash retains its earlier raw-read survey. With `--assembly`,
MEGAHIT is skipped: subtraction affects downstream reads and does not remove
contigs from the supplied assembly.

## Outputs, cache and reruns

- `host_filter/retained.R1.fq.gz`, `retained.R2.fq.gz`, `retained.single.fq.gz`:
  filtered streams. Original inputs and QC outputs are retained.
- `host_filter/summary.json`: reference SHA-256, pairing policy and input,
  aligned, removed and retained counts. Counts are post-QC records; a merged
  fragment counts once. The report's run information and portable ZIP include
  this summary, without including the host genome, indexes or filtered FASTQs.
- `logs/host_index.log`, `logs/host_filter_lane*.log`: indexing/alignment logs.

The content-keyed index cache defaults to
`${XDG_CACHE_HOME:-$HOME/.cache}/metahopper/host-index`. Set
`--host-cache-dir /data/cache/metahopper-host` to share a cache across runs.
Builds are locked so concurrent samples cannot use an incomplete index. A cache
hit still hashes the supplied reference to verify its content.

Use a new output directory to preserve an earlier analysis. On `--resume RUN`,
changing the host or pairing policy invalidates host subtraction and affected
downstream results while compatible QC remains reusable. `--no-host` clears a
saved host reference; omitting `--host` on resume keeps the saved setting.
If no reads remain, the run stops before assembly and leaves the summary for review.
Report regeneration or AWS publication alone does not perform subtraction.

The paired-folder wrapper forwards `--host`, `--host-cache-dir` and
`--host-keep-orphans` to each sample. Its project-specific sample exclusions and
AWS publication still apply; inspect `--help` and `--plan` before using it.
`--host` cannot be combined with its publication-only or existing-final-only modes.
