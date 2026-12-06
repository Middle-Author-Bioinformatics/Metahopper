# Guarded reassembly and bounded recruitment

The normal reassembly workflow is **competitive read mapping followed by
Unicycler**, not iterative k-mer walking. Unicycler uses assembly graphs internally;
that is distinct from expanding a taxonomic bin through repeated read recruitment.

Passing reads map against the whole preliminary assembly. Unambiguous pairs must
map to the same eligible bin; merged/orphan single reads must map unambiguously
to an eligible bin. Mixed domain-only catch-all bins are excluded. Reassembly
uses one rank, defaults to bacterial/archaeal bins no larger than 20 Mbp, and
downsamples excessive recruited coverage to 200× by default.

Candidate assemblies must retain at least 95% of original sequence, stay within
the length-ratio bounds (normally 0.95–1.25), and improve contiguity. Rejection or
failure retains the original bin. These gates are not a contamination assessment
or proof of a complete circular genome; review taxonomy, graph/coverage evidence
and CheckM with the lineage's biology in mind.

## Experimental bounded k-mer walking

Enable only for an explicitly named, small classified bin that needs additional
local reads, for example:

```bash
python MetaHopper.py -1 reads_R1.fq.gz -2 reads_R2.fq.gz \
  -c config.json -o Sample01-walk --bounded-kmer-walk Wolbachia
```

This is off by default. It is limited to at most three named eligible bins per
run and **5 Mbp of original contigs per bin**. It cannot recruit into the mixed
`unclassified_*` catch-all bins or assign new contigs to a taxon.

- Seed anchors are canonical exact 31-mers from the first/last 500 bp of the
  original bin contigs. Low-diversity words are excluded.
- Any anchor also present in an assembly contig outside its seed bin is removed.
  Each candidate template needs at least three distinct anchor words and only
  one target-bin owner. Templates already recruited to any bin are excluded.
- One round is the default. `--walk-rounds 2` permits one further hop using words
  from newly recruited reads, again screened against competing original contigs.
- Total additions are capped against the **original** pool: no more than 25% of
  its bases, and no more than 10 Mbp added per bin, across all rounds combined.
  The anchor set is capped at 500,000 words.
- `--walk-timeout 120` sets the shared time budget; the maximum accepted budget
  is 1800 seconds. Reaching a budget stops expansion and records why.

The candidate then undergoes the same Unicycler, original-sequence retention,
length-inflation and contiguity checks. All rounds/additions/stop reasons are
recorded. Walk-enabled runs cannot lower retention below 95% or raise the
length-inflation ceiling above 1.25. Details are
saved in `reassembly/<rank>/bounded_walk.json` and per-bin reassembly results.
Coverage estimates remain based on the competitive mapping, not on k-mer matches.

This option has synthetic regression coverage; it is **experimental and has not
been biologically benchmarked**. Unique exact matches and finite growth limits
reduce runaway recruitment but cannot establish taxonomic purity or rule out
repeats absent from the original assembly. Compare a walk-enabled run with its
ordinary counterpart before using an extended assembly in a client conclusion.
