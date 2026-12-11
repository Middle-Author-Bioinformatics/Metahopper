# Server use and local reports

Run MetaHopper on your analysis server as described in [Running an analysis](usage.md).
Each completed run normally creates `metahopper_portable.zip` in its output folder.
For standalone tools and local batches, start with the
[helpers guide](helpers.md). Secondary candidate MAG versions are
covered in [MetaBAT2, COMEbin and TaxVAMB](secondary-binning.md).

## Refresh a local report

To rebuild the HTML and ZIP from saved results:

```bash
conda activate metahopper-lean
python "$HOME/bin/MetaHopper/helper_script/metahopper_report.py" -i /data/project/Sample01
```

This uses saved results and does not rerun assembly, classification, CheckM,
Bakta or PathwayGenie. To include new analysis results, run the relevant module
first, then refresh the report.

## Share the ZIP

Copy `/data/project/Sample01/metahopper_portable.zip` to your project’s shared
folder. Recipients extract the entire archive, keep the folder structure intact
and open `metahopper_report.html` in a browser. See [portable sharing](sharing.md)
for graph and sequence exports.

## Add analysis to saved final bins

Annotate selected current bacterial bins:

```bash
python "$HOME/bin/MetaHopper/helper_script/metahopper_annotate.py" \
  -i /data/project/Sample01 -c /data/config/metahopper.json \
  --rank genus --bin-set final --bins YOUR_BIN_STEM -t 24
```

Run/reuse pathways separately:

```bash
python "$HOME/bin/MetaHopper/helper_script/metahopper_pathways.py" run \
  -i /data/project/Sample01 -c /data/config/metahopper.json \
  --rank genus --bin-set final -t 24 -j 3
python "$HOME/bin/MetaHopper/helper_script/metahopper_report.py" -i /data/project/Sample01
```

For **CheckM only** across completed final genus bins:

```bash
python "$HOME/bin/MetaHopper/helper_script/metahopper_postprocess.py" \
  --source /data/project -c /data/config/metahopper.json \
  --checkm-only --skip-report -t 24 --memory 64
```

Use `-i /data/project/Sample01` instead of `--source` for one run, or repeat
`--sample NAME` with `--source`. CheckM checkpoints are reused. This mode leaves
assembly, NR, mapping and final bin FASTAs intact and does not run annotation or
pathways. It writes `postprocess_status.json` and `postprocess.log`.

Omitting `--checkm-only` runs the postprocessor's CheckM, Bakta and PathwayGenie
workflow on existing final genus bins, with all three tools configured. Use
`--skip-report` if you plan to refresh the HTML and ZIP separately.
A report refresh alone never supplies missing analysis results.

## Retention

Keep the complete run (FASTA, provenance, classification, bins, source graphs,
annotation/pathway output, status records and logs), its site configuration and
software/database versions. Retain input reads and reference data according to
your project policy. Keep the original run to support resume and reanalysis.
Deleted intermediates/logs cannot always be reconstructed from HTML.
