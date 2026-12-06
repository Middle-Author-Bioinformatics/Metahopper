# Assembly graphs and node exports

## Refresh an existing run

Update the complete checkout, then regenerate the report on the server containing the
run's actual files:

```bash
python /path/to/MetaHopper/metahopper_report.py \
  -i /data/project/Sample01
```

No assembly or DIAMOND rerun is needed. The updated report preserves the plotted
data, uses the same opaque colors for dots and legend entries, and offers every
category in an expandable legend. Colors remain stable when filtering. Manual
assignments no longer silently replace taxonomy colors: select **Manual sub-bin**
in **Colour by** to view those assignments.

Lasso contigs in BinaRena and click **View assembly graph**. The dialog displays
selected segments and zero, one or two links of neighbouring context. It supports
pan, zoom, node dragging, hover details and SVG export. Grey nodes are context;
hatched nodes belong to selected contigs with conflicting colors. Links retain
GFA orientation, and jump records are dashed. Layout positions do not represent
genomic distances.

Node lengths are linearly proportional to segment bp within the displayed view.
Node thickness uses square-root-scaled coverage (GFA `dp`/`DP`, otherwise the
mapped read depth of an equally long, single-segment report contig). Zero is a
valid measurement; missing coverage is explicitly labeled and uses minimum
thickness. Whole-path coverage is never assigned to individual segments, and
`KC`/`RC` counts are not presented as depth. Connector width uses the lower of
its endpoint coverages as a visual cue, **not measured link support**. Hover or
keyboard focus shows length, coverage and its source next to the node; the
former click-to-detail panel below the plot has been removed.

Click nodes to toggle export selection; selected nodes have an orange outline
and a count in the toolbar. Dragging moves a node without selecting it. **Select
all nodes** and **Clear node selection** act on the displayed graph. Export
selected nodes as TSV (graph, segment, bp, coverage, coverage source and report
contig IDs) or FASTA. FASTA contains exactly the selected source segments, in
source orientation; it does not silently expand them to whole report contigs.
Headers retain the source graph and segment ID so numeric IDs shared by separate
graphs stay distinct.

FASTA export reads the sample's published GFA, including gzip, or a local GFA
associated with the source dropdown. An equally long report contig mapped to
exactly one segment can also supply its sequence, with reverse-complement
handling. Multi-segment paths and neighbour-only segments require source
sequences. For large graphs published as download-only assets, download the
source and choose it under **Local source graph for FASTA export**; it is read
locally in a stream. Missing sequences (`S ... *`), invalid lengths or unavailable
source files produce an explicit error and no incomplete FASTA download.

In BinaRena, click the magnifying-glass **Zoom** button to enable scroll zoom at
the cursor and drag to pan. Click it again to lasso at the current zoom level.
**Fit plot** resets the viewport without clearing selected contigs or manual
assignments. Axis, scale and filter changes fit their new data; colour changes
preserve the viewport. Normal scrolling is preserved while zoom mode is off.

## Graph sources and mappings

### Exploring large selections

Selecting 500 contigs is a reasonable starting request, but a report contig can
map to several graph segments, and selected contigs can belong to different
source graphs/components. An edge represents an assembler overlap/link, not a
taxonomic relationship, co-abundance or demonstrated interaction. A connected
component is not necessarily one genome, and a loop does not prove a complete
circular chromosome.

For selections of 100 or more contigs, the dialog starts with **Selected segments
only** and hides labels. **Explore component** lists connected components in the
available catalogue, their selected-segment counts and catalogue-node counts.
Choose one component, then add one-link context; two-link context is available
when useful. Component counts describe the available catalogue, which may itself
be a retained two-link subset of a very large original graph.

The node limit remains explicit. Selected segments are never silently dropped;
if they exceed it, choose a component, narrow the selection or increase the
limit. Neighbour nodes omitted by the display cap are reported separately.
Zoom/pan and hover inspect local structure; select graph nodes for TSV/FASTA
export. This exploration does not change bin membership or recruit reads.

Graph generation uses GFA1 `S`, `L`, `J`, `P` and `W` records. Unsupported record
types are counted and reported. GFA2 is rejected. Source files are kept separate;
segment `1` in Sodalis is never confused with segment `1` in another source graph.

For final reassembled contigs, the report reads
`final/assembly/contig_provenance.tsv`, the source bin's `assembly.fasta`, and
`reassembly/<rank>/<bin>/assembly.gfa`. New runs also preserve
`contig_graph_aliases.tsv`, recording original Unicycler identifiers before
renaming. Older runs can be mapped by a unique exact segment sequence match on
either strand. Duplicate sequence matches remain ambiguous; contig-number order
is never used as evidence of a mapping.

Original fallback contigs need their preliminary graph. A GFA from a rejected
candidate is not used as the graph of the original final sequence. For supplied
assemblies, new runs can retain a matching graph with:

```bash
python MetaHopper.py --assembly assembly.fasta --assembly-graph assembly.gfa \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -c config.json -o sample_run
```

For an existing run, pass `--graph preliminary.gfa` to the report generator.
Missing graph files, unsupported mappings and ambiguous matches are reported
explicitly. A FASTA alone cannot supply assembly links. Exact sequence recovery
does not handle rotated circular sequences or reconstruction from unnamed graph
paths; those cases need preserved identifiers or an explicit named path.

The graph catalogue contains topology and metadata, not nucleotide sequences.
The default import limit is 4,000,000 segments per source. Above 200,000
segments, the display catalogue keeps the complete two-link neighbourhoods of
all mapped contigs, while retaining the source GFA for download. Embedded JSON
is limited to 32 MiB; larger catalogues can be loaded separately. The interactive
view defaults to 500 nodes and refuses to drop selected segments silently. A context neighbourhood may be explicitly truncated.
Larger or separately transferred catalogues can be loaded locally in the dialog:

```bash
python metahopper_graph.py -i /path/to/RUN --bin-set final
# Writes RUN/assembly_graphs.final.json
```

Use a catalogue from the same run and bin set. The viewer checks run names and
available contig lengths. `--skip-graphs` omits automatic graph embedding, and
`--graph-max-nodes` adjusts the per-source import limit.

## MEGAHIT graph scope

New de novo runs export `megahit/assembly.gfa` and `assembly_graph.json`.
These links are **exact contig-end overlaps within each k value**, not a claim
that every edge has independent read support. If retained intermediates remain,
they contribute their segments. Recovery from retained contigs alone cannot
restore deleted intermediate segments or their links. The catalogue records
this source scope and warnings. Report regeneration can retry a missing export
without rerunning MEGAHIT. Preserve the full run until graph export succeeds.

See [troubleshooting](troubleshooting.md#no-source-graph-mapping) for missing
graphs and [backend operations](backend.md) for publication of source assets.
