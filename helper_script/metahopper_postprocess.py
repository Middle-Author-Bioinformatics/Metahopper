#!/usr/bin/env python3
"""Assess and annotate saved final bins without rebuilding them or remapping reads."""
from __future__ import annotations

# Allow direct execution from any working directory.
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import MetaHopper as pipeline
from helper_script import metahopper_annotate as annotation
from helper_script import metahopper_pathways as pathways
from helper_script._internal.metahopper_state import Checkpoints, fingerprint, output_lock

HERE = Path(__file__).resolve().parents[1]


def load_config(path):
    path = Path(path).expanduser().resolve()
    config = json.loads(path.read_text())
    for key in ('diamond_db', 'taxdump', 'phyloflash_db', 'bakta_db', 'annotation_metadata',
                'pathwaygenie_script', 'pathwaygenie_hmm_dir', 'pathwaygenie_config'):
        if config.get(key):
            value = Path(os.path.expandvars(config[key])).expanduser()
            config[key] = str((path.parent / value).resolve())
    return config


def validate_final(root):
    root = Path(root).resolve()
    manifest = json.loads((root / 'run.json').read_text())
    if manifest.get('status') != 'completed':
        raise ValueError('Existing-final mode requires a completed saved run: ' + str(root))
    if not isinstance(manifest.get('arguments'), dict):
        raise ValueError('Saved run arguments are missing: ' + str(root / 'run.json'))
    base = root / 'final'
    fastas = sorted((base / 'bins/genus').glob('*.fasta'))
    if not fastas or any(not p.stat().st_size for p in fastas):
        raise ValueError('Existing nonempty final genus FASTAs are required: ' + str(base / 'bins/genus'))
    for path in (base / 'bins').glob('*/*.fasta'):
        if not path.resolve().is_relative_to(root):
            raise ValueError('Final bin FASTA points outside the sample: ' + str(path))
    summaries = pipeline.read_summaries(base, ['genus'])
    if set(summaries['genus']) != {p.stem for p in fastas}:
        raise ValueError('Final genus summary and FASTA names do not agree: ' + str(base))
    for relative in ('classification/contig_classification.tsv', 'binarena/binarena_input.tsv'):
        if not (base / relative).is_file():
            raise ValueError('Saved final report input is missing: ' + str(base / relative))
    return fastas


def validate(config, threads=24, jobs=3, checkm_only=False):
    if not checkm_only:
        annotation.validate_config(config)
        pathways.preflight_runtime(config, threads, jobs)
    prefix = config.get('tools', {}).get('checkm', ['checkm'])
    if not isinstance(prefix, list) or not prefix or not all(isinstance(v, str) and v for v in prefix):
        raise ValueError('tools.checkm must be an executable-prefix array')
    result = subprocess.run(prefix + ['lineage_wf', '-h'], text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=60, check=True)
    if not all(flag in result.stdout for flag in ('--reduced_tree', '--pplacer_threads', '--tab_table')):
        raise ValueError('The configured CheckM must support the existing lineage_wf interface (as CheckM 1.2.3 does).')


def ensure_final_export(root, fastas):
    """Provide the report's canonical FASTA without changing any bin sequences."""
    canonical = root / 'final/assembly/consolidated_contigs.fasta'
    if canonical.is_file():
        return canonical
    canonical.parent.mkdir(parents=True, exist_ok=True)
    legacy = canonical.with_name('contigs.fasta')
    with tempfile.NamedTemporaryFile(dir=canonical.parent, delete=False) as handle:
        temporary = Path(handle.name)
    try:
        if legacy.is_file():
            shutil.copy2(legacy, temporary)
        else:
            seen = set()
            with temporary.open('w') as handle:
                for path in fastas:
                    for identifier, sequence in pipeline.fasta(path):
                        if identifier in seen:
                            raise ValueError('Duplicate contig ID across final genus bins: ' + identifier)
                        seen.add(identifier)
                        handle.write('>' + identifier + '\n' + sequence + '\n')
            if not seen:
                raise ValueError('Final genus FASTAs contain no sequences')
        temporary.replace(canonical)
    finally:
        temporary.unlink(missing_ok=True)
    return canonical


def sequence_snapshot(root):
    return {str(p.relative_to(root)): fingerprint(p) for p in sorted((root / 'final/bins').glob('*/*.fasta'))}


def prepare_report(root, max_nodes, max_links):
    graph_command = [sys.executable, str(HERE / 'helper_script/metahopper_graph.py'), '-i', str(root),
                     '--bin-set', 'final', '--max-nodes', str(max_nodes)]
    if (root / 'megahit/final.contigs.fa').is_file() and not (root / 'megahit/assembly.gfa').is_file():
        graph_command += ['--export-megahit-graph', '--megahit-max-links', str(max_links)]
    subprocess.run(graph_command, check=True)
    subprocess.run([sys.executable, str(HERE / 'helper_script/metahopper_report.py'), '-i', str(root),
                    '--bin-set', 'final', '--graph-max-nodes', str(max_nodes), '--pathways-rank', 'genus'], check=True)


def run(root, config_path, threads=24, jobs=3, memory=64, max_nodes=4000000, max_links=10000000,
        checkm_only=False, refresh_report=True):
    root = Path(root).resolve()
    config_path = Path(config_path).expanduser().resolve()
    config = load_config(config_path)
    with output_lock(root):
        fastas = validate_final(root)
        frozen = sequence_snapshot(root)
        validate(config, threads, jobs, checkm_only=checkm_only)
        ensure_final_export(root, fastas)
        options = pipeline.parse_args(['--resume', str(root), '-c', str(config_path),
                                      '-t', str(threads), '--memory', str(memory), '--checkm'])
        contexts = pipeline.checkpoint_context(options, config)
        summaries = pipeline.read_summaries(root / 'final', ['genus'])
        old_contexts = None
        previous = json.loads((root / 'run.json').read_text())
        try:
            old_contexts = pipeline.checkpoint_context(argparse.Namespace(**previous['arguments']), previous['config'])
        except (KeyError, TypeError, AttributeError):
            pass
        # A valid full-pipeline quality result can satisfy the genus assessment.
        main_checks = Checkpoints.read_only(root, contexts=contexts, previous_contexts=old_contexts)
        all_ranks = [rank for rank in options.ranks if (root / 'final/bins' / rank / 'summary.tsv').is_file()]
        table = root / 'final/checkm.tsv'
        inputs = [root / 'final/assembly/consolidated_contigs.fasta'] + [
            p for p in pipeline.bin_outputs(root / 'final', all_ranks) if p.suffix == '.fasta']
        existing_quality = main_checks.peek('checkm', inputs=inputs,
                                            required=[table] + [root / 'final/bins' / r / 'summary.tsv' for r in all_ranks],
                                            legacy_path=root / 'run.json')
        options.ranks = ['genus']
        contexts['checkm'] = dict(contexts['checkm'], ranks=['genus'])
        ck = Checkpoints(root, contexts=contexts, log=print, namespace='postprocess')
        ck.status.update(mode='existing_final_bins', bin_fastas=frozen)
        ck._save()
        warnings = []
        runner = pipeline.Runner(config, root, memory)
        try:
            print('Using saved final bin FASTAs; no QC, assembly, preliminary NR DIAMOND, mapping or Unicycler jobs.', flush=True)
            if existing_quality:
                ck.start('checkm', 'Reusing verified existing CheckM results')
                ck.done('checkm', [table, root / 'final/bins/genus/summary.tsv'])
            else:
                pipeline.run_checkm(runner, options, root, root / 'final/bins', ['genus'], summaries, warnings, ck,
                                    preserve_other_ranks=True)
            if ck.status['steps'].get('checkm', {}).get('status') == 'failed':
                raise RuntimeError('CheckM failed; inspect the sample CheckM log')
            if not checkm_only:
                ck.start('annotation', 'Bakta checks per-bin content caches')
                result = annotation.annotate_run(root, config, rank='genus', stage='final', threads=threads,
                                                 mode=options.annotation_mode, timeout_h=options.annotation_timeout_h,
                                                 translation_table=options.annotation_translation_table, log=print)
                if any(row['status'] == 'failed' for row in result['bins']):
                    raise RuntimeError('Bakta has failed bins; successful bin annotations remain cached')
                ck.done('annotation', [result['summary']])
                ck.start('pathways', 'PathwayGenie checks per-bin content caches')
                result = pathways.run_pathways(root, config, rank='genus', stage='final', threads=threads, jobs=jobs, log=print)
                if result['status'] != 'completed':
                    raise RuntimeError('PathwayGenie has failed bins; successful searches remain cached')
                ck.done('pathways', [result['manifest']])
            if sequence_snapshot(root) != frozen:
                raise RuntimeError('Final bin FASTAs changed during processing; publication is blocked')
            if refresh_report:
                ck.start('report')
                prepare_report(root, max_nodes, max_links)
                ck.done('report', [root / 'metahopper_report.html'])
            else:
                ck.skip('report', 'Report refresh deferred to the publisher')
            if sequence_snapshot(root) != frozen:
                raise RuntimeError('Final bin FASTAs changed during report generation')
            ck.finish('completed')
        except BaseException as exc:
            ck.fail(error=str(exc) or type(exc).__name__)
            ck.finish('failed')
            raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    locations = parser.add_mutually_exclusive_group(required=True)
    locations.add_argument('-i', '--input', type=Path, help='One completed sample directory')
    locations.add_argument('--source', type=Path, help='Parent directory of completed sample folders (CheckM-only mode)')
    parser.add_argument('--sample', action='append', help='Folder name within --source; may be repeated')
    parser.add_argument('--checkm-only', action='store_true',
                        help='Assess saved final genus bins and refresh the report; skip Bakta and PathwayGenie')
    parser.add_argument('--skip-report', action='store_true',
                        help='With --checkm-only, defer HTML/graph refresh to publish_reports.py')
    parser.add_argument('-c', '--config', type=Path, required=True)
    parser.add_argument('-t', '--threads', type=int, default=24)
    parser.add_argument('--memory', type=int, default=64)
    parser.add_argument('--pathway-jobs', type=int, default=3)
    parser.add_argument('--graph-max-nodes', type=int, default=4000000)
    parser.add_argument('--megahit-max-links', type=int, default=10000000)
    args = parser.parse_args()
    if args.source and not args.checkm_only:
        parser.error('--source requires --checkm-only')
    if args.skip_report and not args.checkm_only:
        parser.error('--skip-report requires --checkm-only')
    if args.sample and not args.source:
        parser.error('--sample requires --source')
    if (args.memory < 4 or args.threads < 1 or (not args.checkm_only and not 1 <= args.pathway_jobs <= args.threads)
            or min(args.graph_max_nodes, args.megahit_max_links) < 1):
        parser.error('Invalid thread, memory or graph limits')
    try:
        roots = [args.input]
        if args.source:
            if not args.source.is_dir():
                raise ValueError('--source must be an existing directory')
            roots = sorted(p.parent.parent.parent for p in args.source.glob('*/final/bins/genus') if p.is_dir())
            if args.sample:
                roots = [p for p in roots if p.name in set(args.sample)]
                missing = set(args.sample) - {p.name for p in roots}
                if missing:
                    raise ValueError('No saved final genus bins for: ' + ', '.join(sorted(missing)))
            if not roots:
                raise ValueError('No direct sample folders with final genus bins were found')
        failures = []
        for root in roots:
            print('\nUpdating ' + str(root), flush=True)
            try:
                run(root, args.config, args.threads, args.pathway_jobs, args.memory,
                    args.graph_max_nodes, args.megahit_max_links, checkm_only=args.checkm_only,
                    refresh_report=not args.skip_report)
            except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
                failures.append(root.name)
                print('ERROR: ' + root.name + ': ' + str(exc), file=sys.stderr, flush=True)
        if failures:
            raise RuntimeError('Failed samples (successful updates are retained): ' + ', '.join(failures))
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        parser.exit(1, 'ERROR: ' + str(exc) + '\n')


if __name__ == '__main__':
    main()
