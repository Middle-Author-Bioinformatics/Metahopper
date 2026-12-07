# Maintaining the documentation

## One source, two reading modes

The authoritative manual is Markdown under `docs/`, reviewed with the code.
The root README is a short entry point. MkDocs builds the same files into a
searchable website with navigation; they also remain readable on GitHub.
This avoids a separate wiki drifting from the implementation.

Use four documentation types consistently:

| Type | Content | Examples |
| --- | --- | --- |
| Getting started | A complete installation and first-run path | Installation, configuration, usage |
| How-to | A specific operational task with commands | Refresh reports, annotate saved bins, share ZIP reports |
| Explanation | What the results mean and their limits | Bin purity, graph coverage, pathway evidence |
| Reference | Exact flags, defaults, files and version behavior | Commands, result paths, release notes |

For a new feature document **purpose → prerequisites/inputs → command → outputs
→ interpretation/limits → reuse/rerun behavior**. Keep server paths and client
identifiers as placeholders. Verify examples against the actual parser and add
the page to `mkdocs.yml`. Update the relevant guide in the same PR as a behavior
change. Do not add parallel, conflicting instructions to the README.

## Build and preview

Documentation needs no analysis environment or biological databases:

```bash
python3 -m venv .venv-docs
. .venv-docs/bin/activate
python -m pip install -r requirements-docs.txt
python -m mkdocs build --strict
python -m mkdocs serve
```

Open the localhost URL printed by MkDocs. The build writes `site/`, excluded from
Git. Search/navigation use the built site; the preview is a local development
server, not the analysis backend. CI builds strictly and retains a site artifact;
there is no automatic GitHub Pages deployment in this configuration.

## Host on Read the Docs

The repository includes `.readthedocs.yaml`, `mkdocs.yml`, and pinned MkDocs build
requirements. It is **ready to import**, but these files do not create a hosted
account/project or guarantee a particular domain is available.

For a new hosting setup:

1. Sign into [Read the Docs](https://app.readthedocs.org/) and connect GitHub.
2. Import `Middle-Author-Bioinformatics/MetaHopper`, select `main`, and use the
   root `.readthedocs.yaml` configuration.
3. Build `latest`, verify navigation/search, and enable tagged versions when
   deliberate releases exist.
4. Add the actual successful documentation URL to the README and repository
   homepage. Set `site_url` in `mkdocs.yml` to the project's canonical URL.

After importing through the GitHub integration, pushes to the active `main`
branch trigger builds of `latest`. Check the project's Builds tab after a push;
a failed build does not publish the new documentation. No separate GitHub
Actions deployment or biological databases are needed. See the official
[Git integration guide](https://docs.readthedocs.com/platform/stable/reference/git-integration.html).

The hosting account connection is a one-time owner setup. Documentation is
public; never add private reports, credentials or client datasets to `docs/`.
This build installs MkDocs only and does not import MetaHopper or run tools.

Primary references: [MkDocs configuration](https://www.mkdocs.org/user-guide/configuration/)
and [Read the Docs MkDocs deployment](https://docs.readthedocs.com/platform/stable/intro/mkdocs.html).

## Verification

The GitHub Actions documentation workflow runs `mkdocs build --strict` on PRs
and `main` updates. It catches broken internal page/anchor links and configuration
warnings. This is a documentation build check, not installation validation of
Conda environments or biological workflows.

For pipeline development, run the repository's Python suites and relevant
JavaScript DOM/canvas tests. Real external tools and biological interpretation
need independent validation. See the [command reference](reference.md#development-validation).
