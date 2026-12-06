#!/usr/bin/env python3
"""Create a bounded, self-contained results ZIP without reads or analysis intermediates."""
import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path, PurePosixPath
import re
import tempfile
import zipfile

from metahopper_state import atomic_json


class AssetLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.paths = set()

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if tag == 'a' and values.get('data-sample-asset'):
            self.paths.add(values['data-sample-asset'])


def script_json(html, identifier):
    match = re.search(r'<script\b[^>]*\bid=["\']' + re.escape(identifier) + r'["\'][^>]*>([\s\S]*?)</script>', html, re.I)
    return json.loads(match[1]) if match else None


def safe_source(root, logical):
    parts = PurePosixPath(logical)
    if (not logical or parts.is_absolute() or any(p in ('', '.', '..') for p in logical.split('/'))
            or re.search(r'[\\%?#\x00-\x1f]', logical)):
        raise ValueError('Unsafe package asset path: ' + logical)
    path = root.joinpath(*parts.parts)
    if not path.resolve(strict=True).is_relative_to(root):
        raise ValueError('Package asset points outside this run: ' + logical)
    if not path.is_file():
        raise ValueError('Not a package file: ' + logical)
    return path.resolve(strict=True)


def digest(path):
    result = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b''):
            result.update(chunk)
    return result.hexdigest()


def create_package(root, report=None, output=None, max_bytes=1_000_000_000, log=print, graph_max_nodes=4000000):
    """All referenced assets or an explicit failure; never silently omit bins/graphs."""
    from metahopper_report import RunLayout
    from metahopper_graph import build_catalog
    from metahopper_run_info import run_files
    root = Path(root).resolve()
    report = Path(report or root / 'metahopper_report.html').resolve()
    output = Path(output or root / 'metahopper_portable.zip').resolve()
    if report == output or output.suffix.lower() != '.zip' or max_bytes < 1:
        raise ValueError('Choose a .zip output separate from the HTML and a positive size limit')
    status = root / 'portable_package.json'
    temporary = None
    try:
        html = report.read_text(encoding='utf-8')
        if 'metahopper:portable-ready' not in html:
            raise ValueError('Regenerate the HTML with the current metahopper_report.py before packaging')
        data = re.search(r'var DATA = (.*?);\s*/\*', html, re.S)
        if not data:
            raise ValueError('Unrecognized report; regenerate metahopper_report.html first')
        payload = json.loads(data[1])
        if payload.get('runName') != root.name:
            raise ValueError('Report belongs to a different run directory')
        stage = payload.get('assemblyGraphs', {}).get('stage', 'final')
        layout = RunLayout(root, stage)
        # Refresh local provenance after the scientific pipeline has completed.
        run_files(root, stage)
        paths = AssetLinks(); paths.feed(html)
        required = set(paths.paths)
        fasta = layout.default_contigs()
        if not fasta:
            raise ValueError('A matching assembly FASTA is required for the portable package')
        fasta_logical = fasta.relative_to(root).as_posix()
        required.add(fasta_logical)
        for path in layout.bins_dir.glob('*/*.fasta'):
            required.add(path.relative_to(root).as_posix())
        features = script_json(html, 'annotation-feature-data') or {}
        for item in features.get('bins', []):
            for key in ('features_path', 'protein_path', 'fasta_path', 'json_path'):
                if item.get(key) and (root / item[key]).is_file(): required.add(item[key])
        pathways = script_json(html, 'metahopper-pathways-data') or {}
        for item in pathways.get('files', []):
            required.add(item['path'])
        catalogue = payload.get('assemblyGraphs', {})
        if not catalogue.get('graphs') and any('32 MB' in w for w in catalogue.get('warnings', [])):
            catalogue = build_catalog(root, stage, contig_ids=(payload.get('scatter') or {}).get('ids', []), max_nodes=graph_max_nodes)
            if any('Graph exceeds ' in warning for warning in catalogue.get('warnings', [])):
                raise ValueError('Graph source exceeds the import limit; set a sufficient --graph-max-nodes before packaging')
        # The packaged catalogue must correspond to the topology embedded in this HTML.
        graph_name = f'assembly_graphs.{stage}.json'
        for graph in catalogue.get('graphs', []):
            required.add(graph['id'])
        for path in (root / 'reassembly').glob('*/bounded_walk.json'):
            required.add(path.relative_to(root).as_posix())
        for name in ('run.json', 'run_manifest.json', 'pipeline_status.json', 'postprocess_status.json',
                     'qc/fastp.html', 'qc/fastp.json', 'qc/read_manifest.json', 'host_filter/summary.json',
                     'report_support/run_info.json', 'report_support/full_run.log'):
            if (root / name).is_file(): required.add(name)
        for directory in (layout.base / 'annotation', layout.base / 'pathways', root / 'inspection', root / 'ai_summary'):
            for path in directory.rglob('*') if directory.is_dir() else ():
                if path.is_file() and path.suffix.lower() in {'.json', '.tsv', '.csv', '.txt', '.log', '.html', '.svg', '.png', '.pdf', '.faa', '.ffn', '.fna', '.gff', '.gff3', '.gbk', '.gbff', '.nwk', '.treefile'}:
                    required.add(path.relative_to(root).as_posix())
        sources = {logical: safe_source(root, logical) for logical in sorted(required)}
        if output in sources.values() or report in sources.values():
            raise ValueError('Output/report path collides with a required asset')
        manifest = dict(schema='metahopper-portable-1', run_name=root.name, stage=stage,
                        fasta=fasta_logical, files={}, max_bytes=max_bytes,
                        note='Results-only package; full source graphs retained. No raw reads, BAMs, databases or analysis work directory.')
        for logical, path in sources.items():
            manifest['files'][logical] = dict(path=logical, size=path.stat().st_size, sha256=digest(path))
        evidence = payload.get('sequenceEvidence') or {}
        for logical in [fasta_logical] + [p.relative_to(root).as_posix() for p in layout.bins_dir.glob('*/*.fasta')]:
            if evidence.get(logical) != manifest['files'][logical]['sha256']:
                raise ValueError('Assembly/bin sequences changed or lack report provenance; regenerate HTML before packaging: ' + logical)
        for graph in catalogue.get('graphs', []):
            if graph.get('source_sha256') != manifest['files'][graph['id']]['sha256']:
                raise ValueError('Source graph changed or lacks report provenance; regenerate HTML: ' + graph['id'])
        catalogue_text = json.dumps(catalogue, separators=(',', ':')).replace('<', '\\u003c')
        manifest['files'][graph_name] = dict(path=graph_name, size=len(catalogue_text.encode()),
                                            sha256=hashlib.sha256(catalogue_text.encode()).hexdigest())
        encoded = json.dumps(manifest, separators=(',', ':')).replace('<', '\\u003c').replace('&', '\\u0026')
        # An S3 manifest/bridge is deliberately not carried into an offline deliverable.
        html = re.sub(r'<script\b[^>]*\bid=["\']metahopper-assets["\'][^>]*>[\s\S]*?</script>', '', html, flags=re.I)
        portable_js = Path(__file__).with_name('metahopper_portable.js').read_text()
        inserted = '<script id="metahopper-portable-assets" type="application/json">' + encoded + '</script><script>' + portable_js + '</script>'
        html = re.sub(r'</body>', lambda _: inserted + '</body>', html, count=1, flags=re.I)
        instructions = ('MetaHopper portable report\n\nExtract this entire ZIP, then open metahopper_report.html.\n'
                        'Bin FASTA, annotation and log links work from the preserved folders.\n'
                        'For automatic graph/selected-sequence exports, choose the extracted folder using\n'
                        '“Open companion folder” in the report. Browsers require this local-file permission.\n'
                        'Alternatively choose the assembly FASTA/GFA in their individual file pickers.\n'
                        'NCBI BLAST buttons need internet and send only the clicked sequence to NCBI.\n'
                        'No MetaHopper installation, AWS credentials, account or web server is needed.\n')
        output.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=output.parent, prefix='.metahopper-package-', suffix='.zip', delete=False) as handle:
            temporary = Path(handle.name)
        with zipfile.ZipFile(temporary, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=9, allowZip64=True) as archive:
            for logical, text in [('metahopper_report.html', html), (graph_name, catalogue_text),
                                  ('portable_manifest.json', json.dumps(manifest, indent=2)), ('README.txt', instructions)]:
                archive.writestr(logical, text)
            for logical, path in sources.items():
                if logical == graph_name: continue
                before = path.stat()
                checksum = hashlib.sha256()
                with path.open('rb') as source, archive.open(logical, 'w', force_zip64=True) as target:
                    for chunk in iter(lambda: source.read(4 * 1024 * 1024), b''):
                        checksum.update(chunk); target.write(chunk)
                        if temporary.stat().st_size > max_bytes:
                            raise ValueError(f'Compressed package exceeds {max_bytes / 1e6:g} MB while writing {logical}; no files were omitted. Raise --portable-max-mb or deliver via the hosted viewer.')
                after = path.stat()
                if ((before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns)
                        or checksum.hexdigest() != manifest['files'][logical]['sha256']):
                    raise ValueError('An asset changed during packaging: ' + logical)
        size = temporary.stat().st_size
        if size > max_bytes:
            raise ValueError(f'Compressed package is {size / 1e6:.1f} MB, exceeding {max_bytes / 1e6:g} MB; no assets were dropped.')
        temporary.replace(output)
        result = dict(status='completed', archive=output.name, bytes=size, files=len(sources) + 4,
                      sha256=digest(output), source_report_sha256=digest(report), max_bytes=max_bytes, stage=stage)
        atomic_json(status, result)
        log(f'Portable report: {output} ({size / 1e6:.1f} MB; {len(sources)} companion files)')
        return result
    except (OSError, ValueError, KeyError, TypeError, zipfile.BadZipFile) as exc:
        atomic_json(status, dict(status='failed', error=str(exc), max_bytes=max_bytes,
                                note='No new package published. Any existing ZIP is from an earlier successful export.'))
        raise
    finally:
        if temporary is not None: temporary.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-i', '--input', type=Path, required=True)
    parser.add_argument('-o', '--output', type=Path)
    parser.add_argument('--report', type=Path)
    parser.add_argument('--portable-max-mb', type=float, default=1000)
    parser.add_argument('--graph-max-nodes', type=int, default=4000000)
    args = parser.parse_args()
    try:
        create_package(args.input, args.report, args.output, int(args.portable_max_mb * 1e6), graph_max_nodes=args.graph_max_nodes)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(1, 'Portable package not created: ' + str(exc) + '\n')


if __name__ == '__main__':
    main()
