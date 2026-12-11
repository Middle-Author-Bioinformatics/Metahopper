#!/usr/bin/env python3
"""Collect installation checks in a named log, continuing after failed checks."""

# Allow direct execution from any working directory.
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parents[1]
ENVIRONMENTS = {'tiara': 'mh-tiara', 'phyloFlash.pl': 'mh-phyloflash',
                'unicycler': 'unicycler_env', 'checkm': 'checkm_env', 'bakta': 'bakta_env'}

MAIN_PROBE = r'''
import importlib, shutil, sys
missing = []
for name in ('numpy', 'sklearn', 'pysam', 'matplotlib', 'umap'):
    try:
        module = importlib.import_module(name)
        print(name, getattr(module, '__version__', 'version not reported'))
    except Exception as error:
        print(name, type(error).__name__, str(error)); missing.append(name)
for tool in ('fastp', 'megahit', 'prodigal', 'diamond', 'bwa', 'bowtie2',
             'bowtie2-build', 'samtools', 'minimap2', 'hmmsearch', 'mafft'):
    path = shutil.which(tool)
    print(tool, path or 'MISSING')
    if not path: missing.append(tool)
tree = shutil.which('iqtree2') or shutil.which('iqtree')
print('IQ-TREE', tree or 'MISSING')
if not tree: missing.append('IQ-TREE')
sys.exit(bool(missing))
'''

CHECKM_PROBE = r'''
import importlib.util, json, os
from pathlib import Path
spec = importlib.util.find_spec('checkm')
if not spec or not spec.origin: raise SystemExit('CheckM Python package is missing')
source = Path(spec.origin).parent / 'DATA_CONFIG'
root = os.environ.get('CHECKM_DATA_PATH')
if root:
    print('Database location supplied by CHECKM_DATA_PATH')
else:
    print('CheckM registration file:', source)
    root = json.loads(source.read_text()).get('dataRoot')
if not root: raise SystemExit('CheckM database is not registered; complete step 5')
root = Path(root).expanduser()
print('CheckM database:', root)
if not root.is_dir(): raise SystemExit('Registered CheckM database directory is missing')
entries = sorted(p.name for p in root.iterdir())
print('Top-level contents:', ', '.join(entries))
marker = root / 'hmms/checkm.hmm'
if not marker.is_file() or marker.stat().st_size == 0:
    raise SystemExit('CheckM marker library is missing or empty: ' + str(marker))
with marker.open('rb') as handle: handle.read(1)
print('CheckM database registration and marker-library checks passed')
'''


def new_log(directory, name):
    slug = re.sub(r'[^\w.-]+', '_', name.strip()).strip('._')[:100]
    if not slug:
        raise ValueError('Please provide your name with --name "First Last".')
    directory.mkdir(parents=True, exist_ok=True)
    for attempt in range(1000):
        suffix = '' if attempt == 0 else '_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ') + '_' + str(attempt)
        path = directory / (slug + suffix + '_metahopper.log')
        try:
            return path, path.open('x', encoding='utf-8')
        except FileExistsError:
            continue
    raise OSError('Could not choose a new log filename.')


class Report:
    def __init__(self, handle, cwd, timeout):
        self.handle, self.cwd, self.timeout = handle, cwd, timeout
        self.results = []

    def write(self, message):
        self.handle.write(str(message) + '\n')
        self.handle.flush()

    def result(self, label, status, detail=''):
        self.results.append((label, status))
        self.write(f'[{status}] {label}' + (f': {detail}' if detail else ''))
        print(f'[{status}] {label}', flush=True)

    def command(self, label, command, warning=False, required=()):
        self.write('\n' + '=' * 70 + '\n' + label + '\n$ ' + shlex.join(command))
        print('Checking ' + label + ' ...', flush=True)
        start = time.monotonic()
        try:
            with subprocess.Popen(command, cwd=self.cwd, stdin=subprocess.DEVNULL,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  text=True, errors='replace', start_new_session=True) as proc:
                try:
                    output, _ = proc.communicate(timeout=self.timeout)
                except (subprocess.TimeoutExpired, KeyboardInterrupt) as error:
                    try:
                        os.killpg(proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    output, _ = proc.communicate()
                    self.write(output)
                    if isinstance(error, KeyboardInterrupt):
                        raise
                    self.result(label, 'WARN' if warning else 'FAIL', f'timed out after {self.timeout:g}s')
                    return False
            self.write(output)
            absent = [flag for flag in required if flag not in output]
            self.write(f'Exit code: {proc.returncode}; elapsed: {time.monotonic() - start:.1f}s')
            if absent:
                self.write('Required interface options missing: ' + ', '.join(absent))
            ok = proc.returncode == 0 and not absent
            self.result(label, 'PASS' if ok else ('WARN' if warning else 'FAIL'))
            return ok
        except OSError as error:
            self.result(label, 'WARN' if warning else 'FAIL', str(error))
            return False


def read_config(path, report):
    try:
        config = json.loads(path.read_text())
        if not isinstance(config, dict):
            raise ValueError('Configuration must be a JSON object')
        tools = config.get('tools', {})
        if not isinstance(tools, dict):
            raise ValueError('tools must be a JSON object')
        for tool, prefix in tools.items():
            if not isinstance(prefix, list) or not prefix or not all(isinstance(x, str) and x for x in prefix):
                raise ValueError(f'tools.{tool} must be a nonempty array of strings')
        report.result('Configuration JSON', 'PASS', str(path))
        return config
    except (OSError, ValueError) as error:
        report.result('Configuration JSON', 'FAIL', str(error) + '; run helper_script/metahopper_config.py after database setup')
        return {}


def check_paths(config, config_path, report):
    resolved = {}
    for key in ('diamond_db', 'taxdump', 'phyloflash_db', 'bakta_db'):
        try:
            value = config.get(key)
            if not isinstance(value, str) or not value.strip():
                raise ValueError('Missing setting: ' + key)
            path = Path(os.path.expandvars(value)).expanduser()
            path = (config_path.parent / path).resolve()
            resolved[key] = path
            targets = [path / x for x in ('nodes.dmp', 'names.dmp')] if key == 'taxdump' else [path]
            for target in targets:
                if key in ('phyloflash_db', 'bakta_db'):
                    if not target.is_dir() or not any(target.iterdir()):
                        raise ValueError('Missing or empty database directory: ' + str(target))
                else:
                    if not target.is_file() or target.stat().st_size == 0:
                        raise ValueError('Missing or empty database file: ' + str(target))
                    with target.open('rb') as handle:
                        handle.read(1)
            report.result(key, 'PASS', str(path))
            disk = shutil.disk_usage(path)
            report.write(f'Disk free at {path}: {disk.free / 2**30:.1f} GiB')
        except (OSError, ValueError) as error:
            report.result(key, 'FAIL', str(error))
    return resolved


def collect(args, report):
    report.write('MetaHopper installation diagnostic report')
    report.write('Student: ' + args.name)
    report.write('UTC: ' + datetime.now(timezone.utc).isoformat())
    report.write('System: ' + platform.platform())
    report.write('Architecture: ' + platform.machine())
    report.write('CPU count: ' + str(os.cpu_count()))
    report.write('Diagnostic Python: ' + sys.executable + ' ' + sys.version.replace('\n', ' '))
    report.write('MetaHopper directory: ' + str(HERE))
    report.write('Config file: ' + str(args.config))
    report.write('Current Conda environment: ' + os.environ.get('CONDA_DEFAULT_ENV', '(none)'))
    if Path('/proc/meminfo').is_file():
        report.write('\n'.join(line for line in Path('/proc/meminfo').read_text().splitlines()
                               if line.startswith(('MemTotal:', 'MemAvailable:'))))
    report.write('These installation checks do not run a full metagenome analysis or prove NR taxonomy assignments.')
    report.command('MetaHopper Git revision', ['git', '-C', str(HERE), 'rev-parse', 'HEAD'], warning=True)
    report.command('Local repository changes', ['git', '-C', str(HERE), 'status', '--short'], warning=True)
    config = read_config(args.config, report)
    paths = check_paths(config, args.config, report)
    conda = shutil.which('conda')
    if not conda:
        candidate = os.environ.get('CONDA_EXE', '')
        if candidate and Path(candidate).is_file() and os.access(candidate, os.X_OK):
            conda = candidate
    report.result('Conda executable', 'PASS' if conda else 'FAIL', conda or 'Conda is not initialized or installed')
    if conda:
        report.command('Conda version', [conda, '--version'])
        report.command('Conda environments', [conda, 'env', 'list'])
        report.command('Main environment package versions', [conda, 'list', '-n', args.main_env])
    main_prefix = [conda, 'run', '--no-capture-output', '-n', args.main_env] if conda else []
    python = main_prefix + (['python'] if conda else [sys.executable])

    def tool_prefix(tool):
        prefix = config.get('tools', {}).get(tool)
        if prefix:
            prefix = list(prefix)
            if prefix[0] == 'conda' and conda:
                prefix[0] = conda
            return prefix
        if tool in ENVIRONMENTS and conda:
            return [conda, 'run', '--no-capture-output', '-n', ENVIRONMENTS[tool], tool]
        return main_prefix + [tool]

    report.command('MetaHopper version', python + [str(HERE / 'MetaHopper.py'), '--version'])
    report.command('Core Python dependencies and tool paths', python + ['-c', MAIN_PROBE])
    panel_args = ['-c', str(args.config)] if config else []
    report.command('PathwayGenie panel and dependencies', python + [str(HERE / 'helper_script/metahopper_pathways.py'), 'check'] + panel_args)
    report.command('DIAMOND version', tool_prefix('diamond') + ['version'])
    if 'diamond_db' in paths:
        report.command('NR DIAMOND database opens', tool_prefix('diamond') + ['dbinfo', '--db', str(paths['diamond_db'])])
    else:
        report.result('NR DIAMOND database opens', 'SKIP', 'No configured database path')
    tiara = tool_prefix('tiara')
    tiara[-1] = str(Path(tiara[-1]).with_name('tiara-test'))
    report.command('Tiara bundled test', tiara)
    phylo_args = ['-check_env']
    if 'phyloflash_db' in paths:
        phylo_args += ['-dbhome', str(paths['phyloflash_db'])]
    report.command('phyloFlash dependencies', tool_prefix('phyloFlash.pl') + phylo_args)
    report.command('Unicycler version', tool_prefix('unicycler') + ['--version'])
    checkm = tool_prefix('checkm')
    report.command('CheckM lineage interface', checkm + ['lineage_wf', '-h'],
                   required=('--reduced_tree', '--pplacer_threads', '--tab_table'))
    checkm_python = checkm[:-1] + ['python']
    if len(checkm) == 1:
        executable = shutil.which(checkm[0])
        sibling = Path(executable).parent / 'python' if executable else Path('/nonexistent/python')
        checkm_python = [str(sibling)] if sibling.is_file() else [sys.executable]
    report.command('CheckM database registration', checkm_python + ['-c', CHECKM_PROBE])
    bakta = tool_prefix('bakta')
    report.command('Bakta version', bakta + ['--version'])
    if 'bakta_db' in paths:
        probe = 'import sys; from pathlib import Path; from bakta.db import check; print(check(Path(sys.argv[1])))'
        bakta_python = bakta[:-1] + ['python']
        if len(bakta) == 1:
            executable = shutil.which(bakta[0])
            sibling = Path(executable).parent / 'python' if executable else Path('/nonexistent/python')
            bakta_python = [str(sibling)] if sibling.is_file() else [sys.executable]
        report.command('Bakta database compatibility', bakta_python + ['-c', probe, str(paths['bakta_db'])])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--name', required=True, help='Your first and last name, in quotes')
    parser.add_argument('-c', '--config', type=Path, default=Path.home() / '.config/metahopper/config.json')
    parser.add_argument('--output-dir', type=Path, default=Path.cwd(), help='Log folder (default: current folder)')
    parser.add_argument('--main-env', default='metahopper-lean')
    parser.add_argument('--timeout', type=float, default=180, help='Maximum seconds per command (default: 180)')
    args = parser.parse_args(argv)
    if args.timeout <= 0:
        parser.error('--timeout must be positive')
    args.config = args.config.expanduser().resolve()
    try:
        path, handle = new_log(args.output_dir.expanduser().resolve(), args.name)
    except (OSError, ValueError) as error:
        parser.exit(2, str(error) + '\n')
    failed = True
    with handle, tempfile.TemporaryDirectory(prefix='metahopper-diagnostics-') as scratch:
        report = Report(handle, scratch, args.timeout)
        try:
            collect(args, report)
        except Exception as error:
            report.result('Diagnostic runner', 'FAIL', f'{type(error).__name__}: {error}')
        except KeyboardInterrupt:
            report.result('Diagnostic runner', 'FAIL', 'Interrupted by user')
        report.write('\n' + '=' * 70 + '\nSUMMARY')
        for label, status in report.results:
            report.write(f'[{status}] {label}')
        counts = {status: sum(s == status for _, s in report.results) for status in ('PASS', 'WARN', 'FAIL', 'SKIP')}
        summary = ', '.join(f'{count} {status}' for status, count in counts.items())
        report.write(summary)
        report.write('Finished UTC: ' + datetime.now(timezone.utc).isoformat())
        failed = counts['FAIL'] > 0
    print('\n' + summary + '\nLog saved: ' + str(path))
    print('Send this log even if some checks failed.')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
