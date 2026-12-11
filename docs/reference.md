# Commands and defaults

## Entry points

All paths below are relative to a complete checkout. Use `--help` on each command
for the installed revision. The Python used for the main pipeline and
postprocessor must have numpy/scikit-learn/pysam; report-only modules use the
standard library. External analyses need their configured tools/databases.

| Command | Purpose |
| --- | --- |
| `python helper_script/metahopper_batch.py --help` | Run an explicit sample manifest sequentially with logs and status |
| `python helper_script/metahopper_summary.py --source PROJECT -o OUT` | Saved quality, annotation and HMM pathway summaries across runs |
| `python helper_script/metahopper_provenance.py -i RUN` | Audit retained original/reassembled sources |
| `python MetaHopper.py` | Reads → taxonomic partitions → guarded final assembly → optional analyses/report |
| `python helper_script/metahopper_report.py -i RUN` | Regenerate presentation and graph data from saved outputs |
| `python helper_script/metahopper_package.py -i RUN` | Create a portable ZIP from current HTML and saved assets |
| `python helper_script/metahopper_graph.py -i RUN --bin-set final` | Write a graph catalogue without rerunning assembly |
| `python helper_script/metahopper_annotate.py -i RUN -c CONFIG` | Bakta on saved bacterial bins |
| `python helper_script/metahopper_pathways.py check` | Validate bundled HMM panel and executables |
| `python helper_script/metahopper_pathways.py run -i RUN` | HMM pathway analysis on saved bins |
| `python helper_script/metahopper_postprocess.py -i RUN -c CONFIG` | CheckM/Bakta/PathwayGenie on saved final genus bins; `--checkm-only` narrows it |
| `python helper_script/metahopper_gene_content.py --source PROJECT -o OUT` | Separate cohort matrix from saved annotations |
| `python helper_script/metahopper_inspect.py -i RUN` | Coverage/junction inspection with optional reference trees |

## Main pipeline flags

This table records the current parser defaults. `None` means not supplied;
resource defaults are not universal sizing recommendations. Explicit resume
options override saved arguments. See [usage](usage.md) and [reuse](resume.md)
for behavior beyond the parser.

### Inputs and resources

| Option | Default | Description / choices |
| --- | --- | --- |
| `--version` | `—` | show program's version number and exit |
| `-1`, `--read1` | `None` |  |
| `-2`, `--read2` | `None` |  |
| `-o`, `--out` | `None` |  |
| `-c`, `--config` | `None` |  |
| `--assembly` | `None` | Skip MEGAHIT and use this FASTA |
| `--assembly-graph` | `None` | GFA1 (.gfa or .gfa.gz) matching --assembly; retained for report graphs |
| `--resume` | `None` | Continue a run; finished stages are reused |
| `--force-overwrite` | `False` | Rerun enabled stages, ignoring successful checkpoints and per-bin caches |
| `-t`, `--threads` | `16` |  |
| `--memory` | `64` | GB |

### Read QC and retention

| Option | Default | Description |
| --- | --- | --- |
| `--qc-min-length` | `50` | Minimum retained read/merged-fragment length in bp |
| `--no-merge-reads` | `False` | Disable overlap merging; passing orphans remain retained |

See [read QC](read-qc.md) for stream accounting and compatibility with old runs.

### Host subtraction

| Option | Default | Description |
| --- | --- | --- |
| `--host FASTA` | `None` | Host reference to subtract after QC, before MEGAHIT; plain or gzip |
| `--no-host` | `—` | Clear a saved host reference on resume |
| `--host-cache-dir` | XDG cache or `~/.cache/metahopper/host-index` | Shared content-keyed Bowtie2 index cache |
| `--host-keep-orphans` | `False` | Keep an unmapped mate as single when its partner aligns to host |

See [host subtraction](host-filtering.md) for reference choice and limitations.

### Contigs and prefilter

| Option | Default | Description / choices |
| --- | --- | --- |
| `--min-contig-len` | `1000` | Contig length filter (bp), preliminary and reassembled |
| `--prefilter` | `tiara` |  Choices: tiara, none. |
| `--rescue-coding-density` | `0.4` | Tiara unknown/organelle contigs are still searched if coding density is greater than this |
| `--rescue-eukarya` | `False` | Also apply --rescue-coding-density to Tiara eukarya |
| `--prefilter-audit` | `0.02` | Fraction of removed contigs searched anyway (same DIAMOND run) to measure losses |

### Diamond and taxonomy vote (7.4 algorithm)

| Option | Default | Description / choices |
| --- | --- | --- |
| `--max-orfs-per-contig` | `10` | ORFs searched per contig, or 'all' |
| `--orf-selection` | `spaced` | Which ORFs when a contig has more than the cap: evenly spaced along the contig, or the first N Choices: spaced, first. |
| `--bitscore-range` | `0.9` |  |
| `--max-hits-per-orf` | `5` |  |
| `--min-support` | `0.5` |  |
| `--support-denominator` | `all` |  Choices: all, named. |
| `--exclude-kingdoms` | `Metazoa,Viridiplantae` |  |

### Bins

| Option | Default | Description / choices |
| --- | --- | --- |
| `--ranks` | `['phylum', 'class', 'order', 'family', 'genus', 'species']` | Comma list of partition ranks |
| `--min-bin-length` | `50000` | Smaller bins cascade to the next called higher rank |
| `--min-bin-contigs` | `1` |  |

### Reassembly

| Option | Default | Description / choices |
| --- | --- | --- |
| `--skip-reassembly` | `False` |  |
| `--reassemble-rank` | `genus` |  |
| `--reassemble-categories` | `Bacteria,Archaea` |  |
| `--max-bin-mbp` | `20` |  |
| `--target-coverage` | `200` |  |
| `--reassembly-timeout-h` | `4` |  |
| `--mode` | `bold` |  Choices: bold, normal, conservative. |
| `--min-retained` | `0.95` |  |
| `--max-length-inflation` | `1.25` |  |
| `--bounded-kmer-walk BIN` | `[]` | Explicit small named bin; experimental and off by default; repeat for up to three bins |
| `--walk-rounds` | `1` | 1 or 2 bounded recruitment rounds |
| `--walk-timeout` | `120` | Shared time budget in seconds; at most 1800 |

### Additional genome bin versions

| Option | Default | Description |
| --- | --- | --- |
| `--binning metabat2 comebin taxvamb` | off | Run one or more chosen backends on retained prokaryotic contigs |
| `--binning-device cpu` | `cpu` | Device for neural backends; `cuda` requires a compatible installation |
| `--binning none` | — | Disable saved binning choices on resume |

See [binning](secondary-binning.md) for installation and outputs.

### Binarena and report

| Option | Default | Description / choices |
| --- | --- | --- |
| `--binarena-kmers` | `[4, 5, 6]` |  |
| `--binarena-methods` | `['pca']` |  |
| `--binarena-min-length` | `1000` |  |
| `--binarena-max-contigs` | `20000` |  |
| `--binarena-force` | `False` |  |
| `--binarena-seed` | `42` |  |
| `--binarena-include-excluded` | `False` | Also ordinate Tiara/kingdom-excluded contigs (they are always listed in the table) |
| `--inspect` | `endosymbionts` | 7.4 coverage/junction inspection (needs bowtie2 + samtools; trees need --references) Choices: endosymbionts, all, off. |
| `--references` | `None` | Reference-genome folder for inspection trees |
| `--report-max-points` | `25000` |  |
| `--skip-report` | `False` |  |
| `--skip-portable` | `False` | Skip the results-only ZIP |
| `--skip-phyloflash` | `False` |  |
| `--checkm` | `False` | Run CheckM on final bins (off by default) |

### Per-bin annotation

| Option | Default | Description / choices |
| --- | --- | --- |
| `--annotate` | `None` | Annotate final bacterial bins; requires config.bakta_db Choices: bakta. |
| `--annotation-rank` | `genus` | Annotate one rank to avoid duplicating nested bins |
| `--annotation-mode` | `meta` | Bakta CDS prediction mode Choices: meta, single. |
| `--annotation-translation-table` | `11` | Default code; recognized code-4 taxa and annotation_metadata can override it Choices: 4, 11, 25. |
| `--annotation-timeout-h` | `6` | Per-bin Bakta timeout; 0 disables it |
| `--pathways` | `None` | Run HMM pathway annotation before report generation Choices: pathwaygenie. |
| `--pathway-rank` | `genus` | One rank for HMM pathway annotation (default genus) |
| `--pathway-jobs` | `3` | Concurrent bins; shares the --threads worker budget |

## Important report/graph overrides

The report's `--graph-max-nodes` and catalogue command's `--max-nodes` default to
4,000,000 per source, separate from the interactive node limit. Large display
catalogues retain complete two-link mapped-contig neighborhoods. Embedded graph
JSON is limited to 32 MiB. `--skip-graphs` is a **report-generator** option, not a
main-pipeline flag. Add matching preliminary sources with report `--graph GFA`.
See [graphs](graphs.md) before increasing limits.

The report's `--apply-split TSV`, `--split-outdir` and `--contigs` support applying
exported manual assignments to FASTA. Read their installed `--help` and preserve
original results. Browser manual assignments do not automatically rewrite the
backend's bin FASTAs or launch downstream analyses.

## Development validation

Run Python regressions from the checkout:

```bash
python -m unittest discover -s tests -t . -p 'test_*.py' -v
node tests/test_bin_figures.cjs
node tests/test_annotation_browser.cjs
node tests/test_pathway_browser.cjs
node tests/test_report_controls.cjs
node tests/test_graph_interactions.cjs
node tests/test_gene_content_browser.cjs
```

`test_report_frontend.cjs` additionally accepts a generated report path; its
historical default fixture is not bundled in this checkout. Generate a suitable
fixture/report before invoking it. The tests exercise parsing, provenance,
matching, cache/failure isolation and report logic with fixtures/fake tools or
DOM/canvas harnesses. They do not establish real-tool installation, browser
visual correctness or biological validity. Use a representative real sample
before releasing changed scientific behavior.

Build [documentation](documentation.md) separately with `python -m mkdocs build --strict`.
