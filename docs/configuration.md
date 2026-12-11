# Configuration and databases

## Site configuration

Start with the numbered [full installation](installation.md): it installs all
tools, reuses or downloads/builds the databases, and writes one complete configuration at
`$HOME/.config/metahopper/config.json`. This page explains those settings; it is
not an additional installation checklist.

To create that file after preparing the databases, run:

```bash
python "$MH_INSTALL_DIR/helper_script/metahopper_config.py"
```

The helper creates missing parent folders, checks the database paths, and
preserves any existing configuration. It reads the `MH_*` database paths from
the installation steps, or defaults to `~/databases/metahopper`.
Use `--help` to select different database paths or an output filename.

Use an external JSON file and pass its absolute path with `-c`. Configuration
paths for databases and metadata expand `~`/environment variables and resolve
relative to the configuration file. Read/assembly/output paths on the command
line resolve from the current working directory. Executable strings in `tools`
are passed directly as argument arrays, not interpreted by a shell; use an
absolute executable path or a command on `PATH`.

A minimal configuration, **only for deliberately reduced workflows**, is:

```json
{
  "diamond_db": "/data/databases/nr/nr.dmnd",
  "taxdump": "/data/databases/taxdump",
  "diamond_args": ["--evalue", "1e-5", "--max-target-seqs", "25"]
}
```

This requires the disabling flags shown in the
[reduced workflow](usage.md#paired-short-reads). The default workflow additionally
needs the additional tool environments and phyloFlash database configured below.
`config.example.json` illustrates a fuller setup; edit every placeholder.
The historical repository-root `config.json` is specific to an existing server
and is not a client installation template. Always pass your own external JSON
file with `-c`.

## Databases

| Resource | Required when | Preparation and checks |
| --- | --- | --- |
| Taxonomy-enabled DIAMOND protein database | All main analyses | Use a prepared NR DIAMOND database with accession-to-taxid mapping. The `staxids` output must contain usable NCBI taxids; an ordinary taxonomy-free protein database is insufficient. |
| NCBI taxdump | All main analyses | Extract matching `nodes.dmp` and `names.dmp` into the configured directory; preserve `merged.dmp` when supplied. Record the taxonomy snapshot date. |
| phyloFlash database | Unless `--skip-phyloflash` | Reuse a compatible prepared database or download the preformatted archive; set `phyloflash_db` to the resulting version directory. |
| CheckM lineage database | `--checkm` | Set the CheckM **1** database root in its own environment. CheckM2 is not a replacement for this integration's `lineage_wf` interface. |
| Bakta standard database | `--annotate bakta` | Use a database schema compatible with the installed Bakta. Bakta 1.10.x requires schema 5.x; the directory name is not the schema version. |
| PathwayGenie HMM panel | `--pathways pathwaygenie` | Bundled in this checkout. No separate HMM download is needed. Keep its manifest, libraries, metadata and rules together. |

The [full installation guide](installation.md#3-download-taxonomy-and-build-the-nr-database)
gives the complete download/build commands. Primary references for those commands:
[DIAMOND taxonomy setup](https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options),
[NCBI taxonomy downloads](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/),
[phyloFlash](https://github.com/HRGV/phyloFlash),
[CheckM database setup](https://github.com/Ecogenomics/CheckM/wiki/Installation),
and [Bakta](https://github.com/oschwengers/bakta#database).

Examples for prepared databases:

```bash
conda run -n metahopper-lean diamond dbinfo --db /data/databases/nr/nr.dmnd
conda run -n checkm_env checkm data setRoot /data/databases/checkm
conda run -n bakta_env bakta_db list
```

Download a compatible Bakta database with `bakta_db download` following its
version-specific options. Do not substitute the newest database blindly for an
older Bakta executable. Record the software/database versions and retain the
original database metadata. If metadata are missing, use `helper_script/repair_bakta_db.py`
only after checking its help and the actual schema; it cannot upgrade a database.

## Tool environments

Merge these entries into a **single** `tools` object in your configuration for
the environments you created. Do not replace other settings with this fragment.

```json
{
  "phyloflash_db": "/data/databases/phyloflash/144",
  "bakta_db": "/data/databases/bakta/db",
  "bakta_args": ["--skip-plot"],
  "tools": {
    "tiara": ["conda", "run", "--no-capture-output", "-n", "mh-tiara", "tiara"],
    "phyloFlash.pl": ["conda", "run", "--no-capture-output", "-n", "mh-phyloflash", "phyloFlash.pl"],
    "unicycler": ["conda", "run", "--no-capture-output", "-n", "unicycler_env", "unicycler"],
    "checkm": ["conda", "run", "--no-capture-output", "-n", "checkm_env", "checkm"],
    "bakta": ["conda", "run", "--no-capture-output", "-n", "bakta_env", "bakta"]
  }
}
```

A tool absent from `tools` is invoked by its usual name on `PATH`. Scheduler and
service shells must initialize Conda or use an absolute launcher path. The
inspection module invokes its tools from `PATH`; the `tools` object is not a
universal override for every standalone module.

## Annotation metadata and pathways

Set `annotation_metadata` to a tab-delimited file for explicit per-bin domains
or translation codes. See [Bakta](annotation.md) for precedence and supported
codes. Vidania defaults to table 11. Nasuia, Zinderia and Spiroplasma provide
code-4 hints; verify the code for the actual lineage.

The bundled PathwayGenie defaults need no path overrides. Advanced configuration
keys are `pathwaygenie_script`, `pathwaygenie_hmm_dir`, `pathwaygenie_config`,
`pathwaygenie_env`, `pathwaygenie_args`, or a complete `tools.pathwaygenie`
launcher. See [PathwayGenie](pathways.md) before editing the assay definitions.

Keep database paths, server credentials and client data out of documentation
examples committed to Git. The saved run configuration is part of provenance;
keep credentials in normal server credential stores rather than this JSON.

## Additional genome binning

After the main installation, follow the [binning installation](secondary-binning.md#install-all-three-backends-on-an-existing-server)
for the `mh-metabat2`, `mh-comebin` and `mh-taxvamb` environments, the saved CheckM
reference-data setting, configuration update and verification commands. The
configuration keys are `tools.metabat2`, `tools.jgi_summarize_bam_contig_depths`,
`tools.comebin` and `tools.vamb`. They are used only for explicitly requested methods.
