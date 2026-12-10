#!/usr/bin/env python3
"""Local MetaHopper commands for one library or an explicit sample manifest."""
from __future__ import annotations
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
COMMANDS = {
    'run': ('MetaHopper.py', 'Analyze one library; --resume RUN reuses compatible work'),
    'postprocess': ('metahopper_postprocess.py', 'CheckM/Bakta/PathwayGenie on saved final genus bins'),
    'annotate': ('metahopper_annotate.py', 'Bakta on saved bacterial bins'),
    'pathways': ('metahopper_pathways.py', 'Check, run or import PathwayGenie'),
    'report': ('metahopper_report.py', 'Refresh local HTML and portable ZIP'),
    'package': ('metahopper_package.py', 'Package current HTML and results'),
    'graphs': ('metahopper_graph.py', 'Export source assembly graph catalogue'),
    'gene-content': ('metahopper_gene_content.py', 'Validate and compare a cohort of saved results'),
    'inspect': ('metahopper_inspect.py', 'Coverage/junction and reference inspection'),
    'diagnose': ('metahopper_diagnostics.py', 'Write installation checks to a named log'),
    'binning': ('metahopper_binning.py', 'Separate candidate bins: MetaBAT2, COMEbin, TaxVAMB'),
}


def manifest_rows(path, task):
    """Read an explicit list; never guess pairs or discover obsolete sample folders."""
    path = Path(path).resolve()
    with path.open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        required = {'sample', 'run'} | ({'read1'} if task == 'run' else set())
        if not required <= set(reader.fieldnames or []):
            raise ValueError('Manifest needs columns: ' + ', '.join(sorted(required)))
        if len(set(reader.fieldnames)) != len(reader.fieldnames): raise ValueError('Manifest has duplicate column names')
        raw = list(reader)
    if any(None in row for row in raw): raise ValueError('Manifest has rows with too many fields')
    if not raw:
        raise ValueError('Sample manifest is empty')
    samples, roots, result = set(), set(), []
    for row in raw:
        sample = (row.get('sample') or '').strip()
        if not sample or any(c in sample for c in '/\\') or any(ord(c) < 32 for c in sample) or sample in ('.', '..') or sample in samples:
            raise ValueError('Empty, unsafe or duplicate sample name: ' + sample)
        if not (row.get('run') or '').strip():
            raise ValueError(sample + ': run directory is empty')
        values = dict(sample=sample)
        for key in ('run', 'read1', 'read2', 'assembly', 'assembly_graph', 'host'):
            if task != 'run' and key != 'run': continue
            value = (row.get(key) or '').strip()
            if value:
                p = Path(value).expanduser()
                values[key] = str((path.parent / p).resolve())
                if key != 'run' and not Path(values[key]).is_file():
                    raise ValueError(sample + ': input missing: ' + values[key])
        if values['run'] in roots:
            raise ValueError('Two samples point to the same run directory')
        if task == 'run' and not values.get('read1'):
            raise ValueError(sample + ': read1 is empty')
        if task != 'run' and not (Path(values['run']) / 'run.json').is_file():
            raise ValueError(sample + ': saved run.json missing')
        if values.get('assembly_graph') and not values.get('assembly'):
            raise ValueError(sample + ': assembly_graph requires assembly')
        samples.add(sample); roots.add(values['run']); result.append(values)
    return result


def batch_command(row, task, extra):
    # Input ownership belongs to the manifest, not a second ambiguous CLI value.
    reserved = {'-1', '--read1', '-2', '--read2', '-o', '--out', '--output', '-i', '--input', '--resume',
                '--source', '--assembly', '--assembly-graph', '--host'}
    if any(token.split('=', 1)[0] in reserved or
           (token.startswith('--') and any(flag.startswith(token.split('=', 1)[0]) for flag in reserved if flag.startswith('--'))) or
           any(token.startswith(short) and len(token) > 2 for short in ('-1', '-2', '-o', '-i')) for token in extra):
        raise ValueError('Put per-sample input/output paths in the manifest, not after --')
    if task == 'run':
        args = ['-1', row['read1'], '-o', row['run']]
        for key, flag in [('read2', '-2'), ('assembly', '--assembly'), ('assembly_graph', '--assembly-graph'), ('host', '--host')]:
            if row.get(key): args += [flag, row[key]]
        script = 'MetaHopper.py'
    elif task == 'resume':
        script, args = 'MetaHopper.py', ['--resume', row['run']]
    elif task == 'binning':
        script, args = 'metahopper_binning.py', ['run', '-i', row['run']]
    else:
        script, args = COMMANDS[task][0], ['-i', row['run']]
    return [sys.executable, str(HERE / script), *args, *extra]


def batch(argv):
    parser = argparse.ArgumentParser(description='Sequential local batch; no uploads or cloud dependencies. Paths are relative to the manifest.')
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--task', choices=['run', 'resume', 'postprocess', 'report', 'binning'], required=True)
    parser.add_argument('--log-dir', type=Path, required=True)
    parser.add_argument('--plan', action='store_true', help='Validate the manifest and print commands without running jobs or writing logs')
    parser.add_argument('--keep-going', action='store_true', help='Try subsequent samples after an error; still exit nonzero if any failed')
    parser.add_argument('extra', nargs=argparse.REMAINDER, help='Arguments after -- are forwarded to each command')
    args = parser.parse_args(argv)
    extra = args.extra[1:] if args.extra[:1] == ['--'] else args.extra
    rows = manifest_rows(args.manifest, args.task)
    commands = [batch_command(row, args.task, extra) for row in rows]
    if args.plan:
        for command in commands: print(shlex.join(command))
        return 0
    args.log_dir.mkdir(parents=True, exist_ok=True)
    statuses = []
    for row, command in zip(rows, commands):
        status = dict(sample=row['sample'], run=row['run'], command=command, status='running',
                      started_utc=datetime.now(timezone.utc).isoformat())
        statuses.append(status)
        # Preserve previous invocations; do not overwrite a student's diagnostic log.
        stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
        log = args.log_dir / (row['sample'] + '.' + stamp + '.log')
        status['log'] = str(log.resolve())
        def save():
            temp = args.log_dir / 'batch_status.json.tmp'
            temp.write_text(json.dumps(statuses, indent=2) + '\n')
            temp.replace(args.log_dir / 'batch_status.json')
        save()
        print(row['sample'] + ': ' + shlex.join(command) + '\nLog: ' + str(log), flush=True)
        with log.open('x') as handle:
            handle.write('$ ' + shlex.join(command) + '\n'); handle.flush()
            code = subprocess.call(command, stdout=handle, stderr=subprocess.STDOUT)
        if code == 0 and args.task in ('run', 'resume'):
            statefile = Path(row['run']) / 'pipeline_status.json'
            if statefile.is_file():
                try:
                    pipeline = json.loads(statefile.read_text())
                    failed = [key for key, value in pipeline.get('steps', {}).items() if value.get('status') == 'failed']
                except (OSError, ValueError, AttributeError, TypeError):
                    pipeline, failed = {}, ['unreadable pipeline status']
                if pipeline.get('status') == 'failed' or failed:
                    code = 1
                    status['reason'] = 'Pipeline recorded failed stages: ' + ', '.join(failed)
        status.update(status='completed' if code == 0 else 'failed', returncode=code,
                      finished_utc=datetime.now(timezone.utc).isoformat())
        save()
        if code and not args.keep_going: break
    return int(any(row['status'] != 'completed' for row in statuses))


def provenance(argv):
    from metahopper_graph import fasta, table
    parser = argparse.ArgumentParser(description='Audit the ORIGINAL/REASSEMBLED sources in the consolidated final assembly')
    parser.add_argument('-i', '--input', type=Path, required=True)
    parser.add_argument('-o', '--output', type=Path, help='Optional TSV; otherwise print to the terminal')
    args = parser.parse_args(argv)
    root = args.input.resolve()
    rows = table(root / 'final/assembly/contig_provenance.tsv')
    assembly = root / 'final/assembly/consolidated_contigs.fasta'
    if not assembly.is_file(): assembly = root / 'final/assembly/contigs.fasta'
    lengths = {}
    for cid, sequence in fasta(assembly):
        if cid in lengths: raise ValueError('Duplicate final assembly identifier: ' + cid)
        lengths[cid] = len(sequence)
    if not rows or len({r['final_contig'] for r in rows}) != len(rows) or set(lengths) != {r['final_contig'] for r in rows}:
        raise ValueError('Final FASTA and provenance identifiers do not agree')
    grouped = {}
    for row in rows:
        key = row['source_rank'], row['source_bin'], row['source_type']
        item = grouped.setdefault(key, dict(rank=key[0], bin=key[1], source_type=key[2], contigs=0, total_length_bp=0, reassembly_outcome='', reason=''))
        item['contigs'] += 1; item['total_length_bp'] += lengths[row['final_contig']]
    for item in grouped.values():
        if sum(k[:2] == (item['rank'], item['bin']) for k in grouped) > 1:
            raise ValueError('Both original and reassembled sources occur for the same source bin: ' + item['bin'])
        safe = ''.join(c if c.isalnum() or c in '-._' else '_' for c in item['bin']).strip('_') or 'Unclassified'
        result = root / 'reassembly' / item['rank'] / safe / 'result.json'
        if result.is_file():
            record = json.loads(result.read_text())
            item.update(reassembly_outcome=record.get('outcome', ''), reason=record.get('reason', ''))
        elif item['source_type'] == 'original': item['reason'] = 'Original retained; no saved reassembly result for this source bin'
    handle = args.output.open('w', newline='') if args.output else sys.stdout
    try:
        writer = csv.DictWriter(handle, ['rank', 'bin', 'source_type', 'contigs', 'total_length_bp', 'reassembly_outcome', 'reason'], delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(grouped.values())
    finally:
        if args.output: handle.close()
    return 0


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ('-h', '--help'):
        print(__doc__ + '\n\nUsage: python metahopper_cli.py COMMAND [arguments]\n')
        for name, (_, help_text) in COMMANDS.items(): print(f'  {name:14} {help_text}')
        print('  batch          Explicit TSV manifest: local run/resume/postprocess/report/binning jobs')
        print('  provenance     Audit retained original versus accepted reassembled sources')
        print('\nUse COMMAND --help for its complete options. Existing script commands still work.')
        return 0
    if argv[0] == 'batch': return batch(argv[1:])
    if argv[0] == 'provenance': return provenance(argv[1:])
    if argv[0] not in COMMANDS: raise ValueError('Unknown command: ' + argv[0] + '; use --help')
    return subprocess.call([sys.executable, str(HERE / COMMANDS[argv[0]][0]), *argv[1:]])


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (ValueError, OSError) as exc:
        raise SystemExit('ERROR: ' + str(exc))
