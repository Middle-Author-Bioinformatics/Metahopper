# Read QC and retention

MetaHopper 1.225 uses fastp to trim adapters/low-quality tails, merge supported
paired-read overlaps and retain passing orphan reads. A fragment that fails the
quality filter is still rejected. Maximizing usable data does not mean disabling
quality checks or forcing non-overlapping mates to merge.

| Output stream | Contents | Downstream use |
| --- | --- | --- |
| `qc/qc.R1.fq.gz`, `qc/qc.R2.fq.gz` | Passing pairs that were not merged | Paired input to MEGAHIT, BWA, Unicycler and inspection |
| `qc/qc.merged.fq.gz` | One sequence per successfully merged fragment | Combined into the single-read stream |
| `qc/qc.orphan.R1.fq.gz`, `qc/qc.orphan.R2.fq.gz` | Passing mates whose partner failed QC | Combined into the single-read stream |
| `qc/qc.single.fq.gz` | Merged fragments plus passing orphans | Single input alongside the paired files |
| `qc/read_manifest.json` | Counts/bases by source stream and retained input-read accounting | Audit of what was retained and how it was used |

Each input fragment is used once: a merged fragment replaces both mates; the
original mates are not also supplied as paired reads. Single reads never acquire
invented mates. Unmerged pairs retain their pairing. Empty streams are omitted
from downstream command lines, so even a dataset with all pairs merged can run.
All retained streams are mapped competitively against the same whole assembly;
depth is combined and covered positions are unioned across streams.

Defaults retain Q20-based filtering, at most 40% bases below Q20, and Q20 right-tail
trimming. The minimum retained read/merged-fragment length is **50 bp**. Overlap
merging requires at least 30 bp, at most 5 mismatches and at most 10% mismatches.
These are processing defaults, not universal settings for every library. The
fastp HTML/JSON and read manifest remain in the run and portable delivery.

Use `--qc-min-length 75` to restore the previous length threshold. Use
`--no-merge-reads` to keep all passing pairs unmerged; passing orphans are still
retained. Review fastp's adapter/quality profiles for each sequencing library.
Ambiguous/unmapped reads can be retained through QC and contribute to assembly
without qualifying for stringent bin-specific recruitment. Reassembly coverage
downsampling remains separately controlled by `--target-coverage` (default 200×).

The design follows the disjoint paired/merged/orphan streams in Tortuga's
[legacy Trimmomatic/FLASH QC script](https://github.com/Middle-Author-Bioinformatics/Tortuga/blob/main/legacy/QC_reads.sh).
Tortuga's current main pipeline instead uses a simpler fastp paired workflow;
MetaHopper uses fastp's supported merging/orphan outputs directly rather than
adding FLASH/Trimmomatic dependencies. See [fastp](https://github.com/OpenGene/fastp)
for its filtering and merging semantics.

## Existing runs

Refreshing HTML or making a ZIP does **not** rerun QC or change assemblies.
Existing assemblies therefore do not acquire reads that were previously lost.
To incorporate the new retention policy, rerun analysis from the original reads,
preferably into a new output directory so the previous deliverable stays intact.
Resuming with the new policy invalidates incompatible QC and dependent stages;
it is not a presentation-only refresh. A supplied assembly is retained as the
assembly input, while read-dependent mapping/reassembly stages must be refreshed.
