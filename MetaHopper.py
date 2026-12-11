#!/usr/bin/env python3
"""MetaHopper 1.226: taxonomy partitions, assembly-graph review and optional functional annotation.

Workflow
  1  phyloFlash SSU survey                     (context only)
  2  fastp read QC
 2b  optional host-reference read subtraction
  3  MEGAHIT (or a supplied assembly) + contig length filter
  4  Prodigal ORFs + Tiara domain prefilter (eukarya/organelle contigs are not searched)
  5  DIAMOND vs NR on the first/spaced N ORFs per contig
  6  7.4 bitscore-weighted per-rank vote; Metazoa/Viridiplantae exclusion; fallback names
  7  one stringent BWA pass: coverage/breadth for every contig + competitive read pools
  8  rank partitions (phylum..species) -> bins/<rank>/*.fasta, summaries, BinaRena table
  9  guarded per-bin Unicycler reassembly at one rank, with the 7.4 retention gate
 10  consolidated final assembly, inherited taxonomy, final bins/BinaRena, optional CheckM
 11  optional inspection and a three-tab interactive HTML report

Composition is exported to BinaRena for manual curation, without automatic composition
splitting. Bounded end-k-mer read recruitment is experimental and explicitly opt-in.
"""
from __future__ import annotations
import argparse, contextlib, csv, gzip, json, os, shutil, signal, subprocess, sys, time, zlib
from collections import Counter, defaultdict
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ.setdefault(key, '1')
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from helper_script._internal.core import Taxonomy, fasta, tsv, phyloflash_abundance, Pools, stream_mapping, downsample_pool, opn  # noqa: E402
from helper_script._internal import taxbin as tb  # noqa: E402
from helper_script._internal.metahopper_state import Checkpoints, fingerprint, sequence_digest, atomic_json, write_if_changed, output_lock  # noqa: E402
from helper_script._internal.metahopper_reads import ReadSet, read_set, qc_paths, finish_qc, load_qc  # noqa: E402

VERSION = '1.226'
PROKARYOTIC_TIARA = {'bacteria', 'archaea', 'prokarya'}
DEFAULT_DIAMOND_ARGS = ['--evalue', '1e-5', '--max-target-seqs', '25']


def note(message):
    print(time.strftime('[%H:%M:%S] ') + message, flush=True)


# ---------------------------------------------------------------------------------------
# Command runner (process-group kill on timeout / Ctrl-C)
# ---------------------------------------------------------------------------------------
class Runner:
    def __init__(self, config, out, memory):
        self.config, self.logdir = config, out / 'logs'
        self.logdir.mkdir(parents=True, exist_ok=True)
        self.env = dict(os.environ)
        self.env['JAVA_TOOL_OPTIONS'] = f'-Xms256m -Xmx{max(1, memory // 4)}g'
        self.commands = self.logdir / 'commands.jsonl'

    def command(self, tool, args):
        prefix = self.config.get('tools', {}).get(tool, [tool])
        if not isinstance(prefix, list) or not prefix: raise ValueError(f'tools.{tool} must be a nonempty JSON string array')
        return prefix + list(map(str, args))

    def record(self, cmd):
        with open(self.commands, 'a') as f:
            f.write(json.dumps(dict(time=time.strftime('%FT%T%z'), command=cmd)) + '\n')

    def run(self, tool, args, label, cwd=None, timeout=None, stdout=None):
        cmd = self.command(tool, args); self.record(cmd)
        log = self.logdir / (label + '.log')
        with open(log, 'wb') as f, contextlib.ExitStack() as stack:
            out = stack.enter_context(open(stdout, 'wb')) if stdout else f
            proc = subprocess.Popen(cmd, stdout=out, stderr=subprocess.STDOUT if not stdout else f,
                                    cwd=cwd, env=self.env, start_new_session=True)
            try:
                code = proc.wait(timeout=timeout)
            except BaseException as e:
                with contextlib.suppress(ProcessLookupError): os.killpg(proc.pid, signal.SIGTERM)
                try: proc.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    with contextlib.suppress(ProcessLookupError): os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
                if isinstance(e, subprocess.TimeoutExpired):
                    raise RuntimeError(f'{tool} exceeded {timeout / 3600:.1f} h; killed. See {log}') from None
                raise
        if code: raise RuntimeError(f'{tool} exited {code}; see {log}')
        with open(self.commands, 'a') as f:
            f.write(json.dumps(dict(time=time.strftime('%FT%T%z'), label=label,
                                   status='completed', return_code=code, command=cmd)) + '\n')


def checkpoint_context(args, config):
    """Settings that change each result; resources such as threads do not invalidate successes."""
    def options(*names):
        return {name: getattr(args, name, None) for name in names}
    def tool(name):
        command = config.get('tools', {}).get(name, [name])
        return [command, fingerprint(shutil.which(command[0])) if command else None]
    vote = options('bitscore_range', 'max_hits_per_orf', 'min_support', 'support_denominator')
    vote['taxdump'] = fingerprint(config.get('taxdump'))
    partitions = dict(vote, **options('exclude_kingdoms', 'ranks', 'min_bin_length', 'min_bin_contigs',
                                     'reassemble_rank', 'reassemble_categories', 'max_bin_mbp', 'skip_reassembly'))
    ordination = options('binarena_kmers', 'binarena_methods', 'binarena_min_length',
                         'binarena_max_contigs', 'binarena_force', 'binarena_seed', 'binarena_include_excluded')
    filtering = options('prefilter', 'rescue_coding_density', 'rescue_eukarya', 'prefilter_audit')
    contexts = {
        'dbinfo': {'database': fingerprint(config.get('diamond_db')), 'tool': tool('diamond')},
        'phyloflash': {'database': fingerprint(config.get('phyloflash_db')), 'tool': tool('phyloFlash.pl')},
        'qc': dict(options('qc_min_length', 'no_merge_reads'), tool=tool('fastp'), retention_schema=2),
        'host_filter': dict(options('host_keep_orphans'), reference=fingerprint(getattr(args, 'host', None)),
                            aligner=tool('bowtie2'), builder=tool('bowtie2-build'), schema=1),
        'assembly': dict(options('min_contig_len'), tool=tool('megahit') if not args.assembly else None),
        'preliminary_prodigal': {'tool': tool('prodigal')},
        'tiara': dict(options('min_contig_len'), tool=tool('tiara')),
        'preliminary_diamond': dict(filtering, **options('max_orfs_per_contig', 'orf_selection'),
                                    database=fingerprint(config.get('diamond_db')),
                                    arguments=config.get('diamond_args', DEFAULT_DIAMOND_ARGS), tool=tool('diamond')),
        'preliminary_votes': vote,
        'mapping': dict(partitions, **options('bounded_kmer_walk', 'walk_rounds', 'walk_timeout'), tool=tool('bwa'), read_stream_schema=2),
        'preliminary_bins': dict(partitions, **ordination),
        'reassembly': dict(partitions, **options('min_contig_len', 'target_coverage', 'mode',
                                               'min_retained', 'max_length_inflation', 'bounded_kmer_walk', 'walk_rounds', 'walk_timeout'),
                            unicycler=tool('unicycler'), minimap2=tool('minimap2'),
                            raw_reads=[fingerprint(args.read1), fingerprint(args.read2)]),
        'final': dict(partitions, **ordination, bwa=tool('bwa'), prodigal=tool('prodigal')),
        'checkm': {'tool': tool('checkm'), 'ranks': args.ranks, 'enabled': args.checkm},
        'inspection': dict(options('inspect', 'reassemble_rank'),
                           references=fingerprint(getattr(args, 'references', None), recursive=True),
                           tools={name: tool(name) for name in ('bowtie2', 'bowtie2-build', 'samtools',
                                                                'prodigal', 'diamond', 'mafft', 'iqtree2', 'iqtree')}),
    }
    # Per-bin reuse must also change when host filtering changes, even if a
    # supplied assembly and aggregate coverage/pool counts happen to be equal.
    if getattr(args, 'host', None): contexts['reassembly']['host_filter'] = contexts['host_filter']
    return contexts


# ---------------------------------------------------------------------------------------
# FASTA helpers
# ---------------------------------------------------------------------------------------
def audit_reuse(args, config, out):
    """Predict early-stage reuse with the pipeline's real checks, without writes."""
    out = Path(out).resolve()
    previous = json.loads((out / 'run.json').read_text())
    old_config = previous.get('config')
    old_arguments = previous.get('arguments')
    previous_contexts = None
    if old_config and old_arguments:
        try:
            previous_contexts = checkpoint_context(argparse.Namespace(**old_arguments), old_config)
        except (AttributeError, TypeError, KeyError):
            # Missing old settings are not evidence for modern defaults.
            previous_contexts = None
    ck = Checkpoints.read_only(out, force=getattr(args, 'force_overwrite', False),
                               contexts=checkpoint_context(args, config), previous_contexts=previous_contexts)
    qdir = out / 'qc'
    qc_outputs = qc_paths(out, bool(args.read2))
    reads = list(load_qc(out)) if (qdir / 'read_manifest.json').is_file() else [qdir / 'qc.R1.fq.gz'] + ([qdir / 'qc.R2.fq.gz', qdir / 'qc.single.fq.gz'] if args.read2 else [])
    assembly = out / ('assembly/preliminary_contigs.fasta' if args.assembly else 'megahit/final.contigs.fa')
    assembly_outputs = [assembly]
    if getattr(args, 'assembly_graph', None):
        suffix = '.gfa.gz' if str(args.assembly_graph).endswith('.gz') else '.gfa'
        assembly_outputs.append(out / 'assembly' / ('preliminary_graph' + suffix))
    cdir = out / 'classification'
    specs = [('qc', [args.read1, args.read2], qc_outputs, [])]
    host = getattr(args, 'host', None)
    if host:
        from helper_script._internal.metahopper_host import host_outputs, load_host_reads
        try: host_reads = list(load_host_reads(out))
        except (OSError, ValueError, KeyError, TypeError): host_reads = host_outputs(out)[:-1]
        specs.append(('host_filter', [*reads, host], host_outputs(out), ['qc']))
        reads = host_reads
    specs += [('assembly', ([args.assembly] if args.assembly else reads) + [getattr(args, 'assembly_graph', None)],
               assembly_outputs, [] if args.assembly else ['host_filter' if host else 'qc']),
              ('preliminary_prodigal', [assembly], [cdir / 'orfs.faa', cdir / 'orfs.gff'], ['assembly'])]
    if args.prefilter == 'tiara':
        specs.append(('tiara', [assembly], [cdir / 'tiara.tsv'], ['assembly']))
    specs.append(('preliminary_diamond', [cdir / 'orfs.faa'] + ([cdir / 'tiara.tsv'] if args.prefilter == 'tiara' else []),
                  [out / 'diamond/hits.tsv'], ['preliminary_prodigal'] + (['tiara'] if args.prefilter == 'tiara' else [])))
    rows, statuses = [], {}
    for stage, inputs, outputs, dependencies in specs:
        missing = [str(path) for path in outputs if not path.is_file()]
        changed_upstream = [name for name in dependencies if statuses[name] != 'REUSE']
        record = ck.peek(stage, inputs=inputs, required=outputs, legacy_path=out / 'run.json')
        if record and not changed_upstream:
            status, reason = 'REUSE', 'Completion proof, settings, input and output metadata match'
        else:
            status = 'RECOMPUTE' if any(path.is_file() for path in outputs) else 'NEW'
            if getattr(args, 'force_overwrite', False):
                reason = '--force-overwrite was selected'
            elif missing:
                reason = 'Missing required output: ' + ', '.join(missing)
            elif changed_upstream:
                reason = 'Upstream stage would run again: ' + ', '.join(changed_upstream)
            else:
                reason = 'No matching successful checkpoint or eligible completed legacy run; settings, files or tools may have changed'
        statuses[stage] = status
        rows.append(dict(stage=stage, status=status, reason=reason, outputs=list(map(str, outputs)),
                         retained=any(path.is_file() for path in outputs)))
    return rows


def write_fasta(path, records, wrap=70):
    """7.4 write_fasta: plain, 70-column."""
    with open(path, 'w') as fh:
        for sid, seq in records:
            fh.write(f'>{sid}\n')
            for i in range(0, len(seq), wrap): fh.write(seq[i:i + wrap] + '\n')


def length_filter(source, dest, min_len):
    """Keep contigs >= min_len; ID = first header token (MEGAHIT names kept)."""
    stats = Counter(); seen = set()
    with open(dest, 'w') as f:
        for name, seq in fasta(source):
            sid = name.split()[0]
            if sid in seen: raise ValueError(f'Duplicate contig ID in assembly: {sid}')
            seen.add(sid)
            if len(seq) < min_len:
                stats['removed'] += 1; stats['removed_bp'] += len(seq); continue
            stats['kept'] += 1; stats['kept_bp'] += len(seq)
            f.write(f'>{sid}\n{seq}\n')
    return dict(stats, min_len=min_len)


def load_sequences(path):
    return {name.split()[0]: seq.upper() for name, seq in fasta(path)}


# ---------------------------------------------------------------------------------------
# ORFs, Tiara prefilter, DIAMOND query
# ---------------------------------------------------------------------------------------
def orf_table(faa):
    coding, orfs = Counter(), Counter()
    with open(faa) as f:
        for line in f:
            if line.startswith('>'):
                p = line[1:].split(' # ')
                c = tb.contig_of(p[0])
                coding[c] += abs(int(p[2]) - int(p[1])) + 1; orfs[c] += 1
    return coding, orfs


def tiara_calls(path):
    calls = {}
    with open(path) as f:
        next(f, None)
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) >= 3: calls[p[0].split()[0]] = (p[1], p[2])
    return calls


def prefilter_decisions(seqs, tiara, coding, orfs, rescue, rescue_eukarya, audit_fraction):
    """Tiara bacteria/archaea/prokarya -> search. Tiara eukarya -> removed (unless
    --rescue-eukarya and coding density > --rescue-coding-density). Unknown/organelle ->
    searched when coding density > threshold. A deterministic audit sample of removed
    contigs is searched in the same DIAMOND run and classified normally."""
    cut = int(audit_fraction * 2 ** 32); rows = {}
    for c, seq in seqs.items():
        n = len(seq); c1, c2 = tiara.get(c, ('unknown', 'n/a'))
        dens = min(1.0, coding[c] / n) if n else 0.0
        if c1 in PROKARYOTIC_TIARA: d = 'search'
        elif c1 == 'eukarya' and not rescue_eukarya: d = 'skip_eukarya'
        elif dens > rescue: d = 'search_rescued_coding_density'
        elif c1 == 'organelle': d = 'skip_organelle'
        elif c1 == 'eukarya': d = 'skip_eukarya'
        else: d = 'skip_unknown'
        audit = d.startswith('skip') and orfs[c] > 0 and zlib.crc32(c.encode(), 17) < cut
        rows[c] = dict(contig=c, length=n, tiara=c1, tiara_stage2=c2, orfs=orfs[c],
                       coding_density=round(dens, 4), decision=d, audited=audit)
    return rows


def select_orfs(n, cap, mode):
    if cap is None or n <= cap: return None   # all
    if mode == 'first': return set(range(1, cap + 1))
    if cap == 1: return {1 + (n - 1) // 2}
    return {1 + round(i * (n - 1) / (cap - 1)) for i in range(cap)}


def write_query(faa, dest, contigs, orf_counts, cap, mode):
    total = sent = 0; chosen = {}
    with open(faa) as f, open(dest, 'w') as o:
        write = False
        for line in f:
            if line.startswith('>'):
                total += 1
                orf = line[1:].split(' # ', 1)[0]; c, idx = orf.rsplit('_', 1)
                if contigs is not None and c not in contigs: write = False
                else:
                    if c not in chosen: chosen[c] = select_orfs(orf_counts[c], cap, mode)
                    sel = chosen[c]; write = sel is None or int(idx) in sel
                sent += write
            if write: o.write(line)
    return total, sent


def orf_limit(value):
    if str(value).lower() == 'all': return 'all'
    try: n = int(value)
    except ValueError: raise argparse.ArgumentTypeError("must be a positive integer or 'all'")
    if n < 1: raise argparse.ArgumentTypeError("must be a positive integer or 'all'")
    return n


# ---------------------------------------------------------------------------------------
# Tables (7.4 formats)
# ---------------------------------------------------------------------------------------
CLASS_HEADER = (['contig', 'length_bp', 'GC_percent', 'coding_density', 'n_cds', 'mean_depth', 'covered_fraction',
                 'triage_call', 'excluded_gene_density', 'refinement_status', 'n_orfs', 'n_orfs_with_hits']
                + [x for r in tb.ORDER for x in (r, f'{r}_support')]
                + ['excluded_animal_plant', 'tiara_class', 'prefilter_decision', 'diamond_searched'])


def fmt(v, spec, na='NA'):
    return na if v is None else format(v, spec)


def write_classification(path, ids, seqs, calls, cov, breadth, coding, orfs, hits, pre, excluded_kingdom, prefilter_excluded):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(CLASS_HEADER)
        for c in ids:
            s = seqs[c]; n = len(s); p = pre.get(c, {})
            res = calls.get(c, {}).get('calls') or tb.empty_calls()
            gc = 100.0 * (s.count('G') + s.count('C')) / n if n else 0.0
            row = [c, n, f'{gc:.3f}', fmt(min(1.0, coding[c] / n) if n and c in coding else None, '.5f'),
                   orfs.get(c, 'NA'), fmt(cov.get(c), '.5f'), fmt(breadth.get(c), '.5f'),
                   p.get('decision', 'not_evaluated'), c in prefilter_excluded, 'not_evaluated',
                   orfs.get(c, 0), hits.get(c, 0)]
            for r in tb.ORDER: row += list(res[r])
            row += [c in excluded_kingdom, p.get('tiara', 'NA'), p.get('decision', 'NA'),
                    bool(p) and (p.get('decision', '').startswith('search') or p.get('audited', False))]
            w.writerow(row)


def write_binarena(path, ids, seqs, calls, labels_by_rank, bin_rank, part, cov, breadth, coding, orfs,
                   pre, excluded, columns, bin_ranks):
    names = list(columns)
    header = (['ID', 'length', 'GC', 'coverage', 'covered_fraction', 'coding_density', 'n_cds']
              + [f'taxon_{r}' for r in bin_ranks]
              + ['bin', 'taxon_support', 'triage', 'refinement_status', 'gc_outlier', 'coverage_outlier',
                 'joint_outlier', 'retained'] + names)
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(header)
        for c in ids:
            s = seqs[c]; n = len(s)
            res = calls.get(c, {}).get('calls') or tb.empty_calls()
            d = cov.get(c); b = breadth.get(c)
            row = [c, n, f'{100.0 * tb.gc_degenerate(s) / n:.2f}' if n else '0.00',
                   f'{d:.4f}' if d is not None else '', f'{b:.4f}' if b is not None else '',
                   f'{min(1.0, coding[c] / n):.4f}' if n and c in coding else 'NA', orfs.get(c, 'NA')]
            row += [labels_by_rank[r].get(c, tb.UNCLASSIFIED) for r in bin_ranks]
            row += [tb.sanitize(part.get(c, 'excluded') if c not in excluded else 'excluded'),
                    f'{res[bin_rank][1]:.4f}', pre.get(c, {}).get('decision', 'NA'), 'not_evaluated',
                    'false', 'false', 'false', 'false' if c in excluded else 'true']
            for nm in names:
                v = columns[nm].get(c); row.append(f'{v:.6f}' if v is not None else '')
            w.writerow(row)


def write_rank_bins(base, bin_ranks, partitions, seqs, unclassified_shared):
    """bins/<rank>/<bin>.fasta + bin_membership.tsv + summary.tsv; Unclassified shared via symlink."""
    gc = {c: s.count('G') + s.count('C') for c, s in seqs.items()}
    lengths = {c: len(s) for c, s in seqs.items()}
    unclassified_sets = {r: frozenset(c for c, l in partitions[r].items() if l == tb.UNCLASSIFIED) for r in bin_ranks}
    common = None
    if len(set(unclassified_sets.values())) == 1 and next(iter(unclassified_sets.values())):
        common = next(iter(unclassified_sets.values()))
        write_fasta(unclassified_shared, ((c, seqs[c]) for c in seqs if c in common))
    summaries = {}
    for r in bin_ranks:
        d = base / r
        if d.exists(): shutil.rmtree(d)
        d.mkdir(parents=True)
        groups = defaultdict(list)
        for c, l in partitions[r].items(): groups[tb.sanitize(l)].append(c)
        rows = []
        for name in sorted(groups):
            members = groups[name]; path = d / f'{name}.fasta'
            if name == tb.UNCLASSIFIED and common is not None:
                path.symlink_to(os.path.relpath(unclassified_shared, d))
            else:
                write_fasta(path, ((c, seqs[c]) for c in members))
            st = tb.bin_stats(members, lengths, gc)
            rows.append(dict(bin=name, **st, completeness_percent='NA', contamination_percent='NA',
                             strain_heterogeneity_percent='NA', marker_lineage='NA'))
        with open(d / 'bin_membership.tsv', 'w') as fh:
            fh.write('contig\tbin\n')
            for c, l in partitions[r].items(): fh.write(f'{c}\t{tb.sanitize(l)}\n')
        tsv(d / 'summary.tsv', rows, tb.SUMMARY_FIELDS)
        summaries[r] = {row['bin']: row for row in rows}
        note(f'     {r:<8} {len(groups):>4} bins ({sum(1 for g in groups if g != tb.UNCLASSIFIED)} named), '
             f'Unclassified {sum(lengths[c] for c in groups.get(tb.UNCLASSIFIED, [])) / 1e6:,.2f} Mbp')
    return summaries


def paf_retention(paf, original_lengths, min_identity=0.95):
    """7.4 paf_retention: union of aligned original spans at >= min_identity."""
    intervals = defaultdict(list)
    with open(paf) as fh:
        for line in fh:
            f = line.rstrip().split('\t')
            if len(f) < 12 or f[0] not in original_lengths: continue
            if int(f[10]) <= 0 or int(f[9]) / int(f[10]) < min_identity: continue
            lo, hi = max(0, int(f[2])), min(original_lengths[f[0]], int(f[3]))
            if hi > lo: intervals[f[0]].append((lo, hi))
    aligned = 0
    for spans in intervals.values():
        end = 0
        for lo, hi in sorted(spans):
            aligned += max(0, hi - max(lo, end)); end = max(end, hi)
    return aligned / max(1, sum(original_lengths.values()))


def candidate_decision(before, after, retained, min_retained=0.95, max_inflation=1.25):
    """7.4 candidate_decision without marker comparison."""
    ratio = after['total_length_bp'] / max(1, before['total_length_bp'])
    if retained < min_retained or ratio < min_retained: return 'rejected_sequence_loss'
    if ratio > max_inflation: return 'rejected_length_inflation'
    if after['num_contigs'] <= before['num_contigs'] * 0.9 or after['N50'] >= max(1, before['N50']) * 1.2:
        return 'accepted'
    return 'rejected_no_gain'


# ---------------------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------------------
def validate(args, config):
    for p in [args.read1, args.read2, args.assembly, getattr(args, 'assembly_graph', None), getattr(args, 'host', None)]:
        if p and not Path(p).is_file(): raise ValueError(f'Input file does not exist: {p}')
    for key in ('diamond_db', 'taxdump'):
        if not config.get(key): raise ValueError(f'Missing config key: {key}')
        if not Path(config[key]).exists(): raise ValueError(f'{key} does not exist: {config[key]}')
    for name in ('nodes.dmp', 'names.dmp'):
        if not (Path(config['taxdump']) / name).is_file(): raise ValueError(f'Missing taxdump/{name}')
    bad = [r for r in args.ranks if r not in tb.ORDER[2:]]
    if bad: raise ValueError(f'--ranks must be drawn from {",".join(tb.ORDER[2:])}; got {bad}')
    if not args.skip_reassembly and args.reassemble_rank not in args.ranks:
        raise ValueError('--reassemble-rank must be one of --ranks')
    required = ['fastp', 'prodigal', 'diamond', 'bwa']
    if getattr(args, 'host', None): required += ['bowtie2', 'bowtie2-build']
    if not args.skip_phyloflash:
        required.append('phyloFlash.pl')
        if not config.get('phyloflash_db') or not Path(config['phyloflash_db']).exists():
            raise ValueError('phyloflash_db missing from config (or use --skip-phyloflash)')
    if args.prefilter == 'tiara': required.append('tiara')
    if not args.assembly: required.append('megahit')
    if not args.skip_reassembly: required += ['unicycler', 'minimap2']
    if args.checkm: required.append('checkm')
    for name in required:
        command = config.get('tools', {}).get(name, [name])
        if not isinstance(command, list) or not command or not all(isinstance(x, str) for x in command):
            raise ValueError(f'tools.{name} must be an executable/prefix array')
        if not shutil.which(command[0]): raise ValueError(f'Missing executable for {name}: {command[0]}')
    if args.inspect != 'off' and not (HERE / 'helper_script/metahopper_inspect.py').is_file():
        raise ValueError('helper_script/metahopper_inspect.py is missing from this checkout (or use --inspect off)')
    if not (HERE / 'helper_script/metahopper_report.py').is_file() and not args.skip_report:
        raise ValueError('helper_script/metahopper_report.py is missing from this checkout (or use --skip-report)')
    if args.threads < 1 or args.memory < 4: raise ValueError('Use at least 1 thread and 4 GB memory.')
    if getattr(args, 'qc_min_length', 50) < 30: raise ValueError('--qc-min-length must be at least 30 bp')
    if getattr(args, 'annotate', None) == 'bakta':
        from helper_script.metahopper_annotate import validate_config
        validate_config(config)
        if args.annotation_rank not in args.ranks:
            raise ValueError('--annotation-rank must be one of --ranks')
        if args.annotation_timeout_h < 0:
            raise ValueError('--annotation-timeout-h must be nonnegative')
    if getattr(args, 'pathways', None) == 'pathwaygenie':
        from helper_script.metahopper_pathways import preflight_runtime
        preflight_runtime(config, args.threads, args.pathway_jobs)
        if args.pathway_rank not in args.ranks:
            raise ValueError('--pathway-rank must be one of --ranks')
    if getattr(args, 'binning', []):
        from helper_script.metahopper_binning import check_method
        for method in args.binning: check_method(config.get('tools', {}), method)
    import pysam, sklearn, numpy  # noqa: F401  (fail early if missing)


# ---------------------------------------------------------------------------------------
# Stages
# ---------------------------------------------------------------------------------------
def stage_phyloflash(runner, args, config, out, ck):
    if args.skip_phyloflash:
        ck.skip('phyloflash', 'Disabled by --skip-phyloflash'); note('1    phyloFlash skipped'); return
    completed = out / 'phyloflash' / 'phyloflash_all.tsv'
    if ck.get('phyloflash', inputs=[args.read1, args.read2], required=[completed]): return
    note('1    phyloFlash SSU survey')
    directory = out / 'work' / 'phyloflash'
    if directory.exists(): shutil.rmtree(directory)
    directory.mkdir(parents=True)
    with opn(args.read1) as f:
        f.readline(); length = len(f.readline().strip())
    cmd = ['-lib', 'sample', '-read1', args.read1, '-dbhome', config['phyloflash_db'], '-CPUs', args.threads,
           '-readlength', min(max(length, 50), 500), '-skip_spades', '-noemirge']
    if args.read2: cmd += ['-read2', args.read2]
    runner.run('phyloFlash.pl', cmd, 'phyloflash', cwd=directory)
    source = directory / 'sample.phyloFlash.NTUfull_abundance.csv'
    if not source.exists(): raise RuntimeError('phyloFlash produced no NTU abundance CSV; see logs/phyloflash.log')
    abundance = phyloflash_abundance(source)
    (out / 'phyloflash').mkdir(exist_ok=True)
    shutil.copy(source, out / 'phyloflash' / 'NTUfull_abundance.csv')
    tsv(out / 'phyloflash' / 'phyloflash_all.tsv', abundance,
        ['lineage', 'ssu_count', 'retained', 'reason', 'rank_retained', 'fraction_all_ssu', 'fraction_retained_ssu'])
    shutil.rmtree(directory)
    ck.done('phyloflash', [out / 'phyloflash' / 'phyloflash_all.tsv'])


def stage_qc(runner, args, out, ck):
    qdir = out / 'qc'; qc1, qc2 = qdir / 'qc.R1.fq.gz', qdir / 'qc.R2.fq.gz'
    outputs = qc_paths(out, bool(args.read2))
    if ck.get('qc', inputs=[args.read1, args.read2], required=outputs,
              legacy_path=out / 'logs/previous_run.json'): return load_qc(out)
    note('2    Read QC (fastp): retain pairs, merged fragments and passing orphans')
    qdir.mkdir(exist_ok=True)
    cmd = ['-i', args.read1, '-o', qc1, '--thread', min(args.threads, 16), '--qualified_quality_phred', '20',
           '--unqualified_percent_limit', '40', '--length_required', str(getattr(args, 'qc_min_length', 50)), '--cut_right', '--cut_right_mean_quality', '20',
           '--json', qdir / 'fastp.json', '--html', qdir / 'fastp.html']
    if args.read2:
        for path in outputs:
            path.unlink(missing_ok=True)
        cmd += ['-I', args.read2, '-O', qc2, '--detect_adapter_for_pe',
                '--unpaired1', qdir / 'qc.orphan.R1.fq.gz', '--unpaired2', qdir / 'qc.orphan.R2.fq.gz']
        if not getattr(args, 'no_merge_reads', False):
            cmd += ['--merge', '--merged_out', qdir / 'qc.merged.fq.gz',
                    '--overlap_len_require', '30', '--overlap_diff_limit', '5', '--overlap_diff_percent_limit', '10']
    runner.run('fastp', cmd, 'fastp')
    reads = finish_qc(out, bool(args.read2))
    ck.done('qc', outputs)
    return reads


def stage_host_filter(runner, args, out, reads, ck):
    host = getattr(args, 'host', None)
    if not host:
        ck.skip('host_filter', 'Disabled; no --host FASTA')
        return reads
    from helper_script._internal.metahopper_host import filter_host, host_outputs, load_host_reads
    inputs = [*reads, host]
    if ck.get('host_filter', inputs=inputs, required=host_outputs(out)):
        return load_host_reads(out)
    note('2b   Host read subtraction (Bowtie2); before assembly')
    cache = getattr(args, 'host_cache_dir', None) or (Path(os.environ.get('XDG_CACHE_HOME', str(Path.home() / '.cache'))) / 'metahopper/host-index')
    retained = filter_host(runner, host, reads, out, args.threads, cache, getattr(args, 'host_keep_orphans', False))
    summary = json.loads((out / 'host_filter/summary.json').read_text())
    counts = summary['counts']
    note(f'     host subtraction removed {counts["removed_reads"]:,} / {counts["input_reads"]:,} post-QC records ({summary["removed_fraction"]:.1%})')
    ck.done('host_filter', host_outputs(out))
    return retained


def stage_megahit_graph(out, ck, force=False):
    """Save the optional graph independently of the expensive assembly cache."""
    from helper_script.metahopper_graph import export_megahit_graph
    directory = out / 'megahit'
    outputs = [directory / 'assembly.gfa', directory / 'assembly_graph.json']
    cached = ck.get('megahit_graph', inputs=[directory / 'final.contigs.fa'],
                    options={'export_schema': 2}, required=outputs)
    if cached and not force:
        return True
    if cached:
        ck.start('megahit_graph', 'Explicit graph rebuild')
    try:
        exported = export_megahit_graph(out, force=force)
        ck.done('megahit_graph', outputs)
        note(f'     MEGAHIT graph: {exported["segments"]:,} segments; {exported["links"]:,} links '
             f'({exported["source_scope"]})')
        return True
    except (OSError, ValueError) as exc:
        ck.fail('megahit_graph', str(exc))
        note(f'WARNING: MEGAHIT graph export failed: {exc}. Assembly retained; work/megahit preserved for retry.')
        return False


def stage_assembly(runner, args, out, reads, ck):
    if args.assembly: path = out / 'assembly' / 'preliminary_contigs.fasta'
    else: path = out / 'megahit' / 'final.contigs.fa'
    inputs = ([args.assembly] if args.assembly else list(reads)) + [getattr(args, 'assembly_graph', None)]
    outputs = [path]
    if getattr(args, 'assembly_graph', None):
        suffix = '.gfa.gz' if str(args.assembly_graph).endswith('.gz') else '.gfa'
        outputs.append(out / 'assembly' / ('preliminary_graph' + suffix))
    if ck.get('assembly', inputs=inputs, required=outputs, legacy_path=out / 'logs/previous_run.json'):
        # Backfill graphs for completed runs without assembling reads again.
        if not args.assembly and stage_megahit_graph(out, ck, getattr(args, 'force_overwrite', False)):
            shutil.rmtree(out / 'work/megahit', ignore_errors=True)
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    if args.assembly:
        note('3    Preliminary assembly: supplied FASTA'); source = Path(args.assembly)
    else:
        note('3    Preliminary assembly (MEGAHIT)')
        mdir = out / 'work' / 'megahit'
        if mdir.exists(): shutil.rmtree(mdir)
        dataset = read_set(reads)
        cmd = (['-1', dataset.paired[0], '-2', dataset.paired[1]] if dataset.paired else [])
        if dataset.singles: cmd += ['-r', ','.join(map(str, dataset.singles))]
        runner.run('megahit', cmd + ['-o', mdir, '-t', args.threads, '-m', args.memory * 1024 ** 3,
                                     '--min-contig-len', args.min_contig_len], 'megahit')
        source = mdir / 'final.contigs.fa'
    tmp = path.with_suffix('.tmp')
    stats = length_filter(source, tmp, args.min_contig_len)
    if not stats.get('kept'): raise RuntimeError(f'No preliminary contigs >= {args.min_contig_len} bp.')
    tmp.replace(path)
    graph = getattr(args, 'assembly_graph', None)
    if graph:
        gdir = out / 'assembly'; gdir.mkdir(exist_ok=True)
        suffix = '.gfa.gz' if str(graph).endswith('.gz') else '.gfa'
        shutil.copy2(graph, gdir / ('preliminary_graph' + suffix))
    (path.parent / 'length_filter.json').write_text(json.dumps(stats, indent=2) + '\n')
    note(f'     length filter (>= {args.min_contig_len:,} bp): kept {stats.get("kept", 0):,} contigs '
         f'({stats.get("kept_bp", 0) / 1e6:,.1f} Mbp), removed {stats.get("removed", 0):,} ({stats.get("removed_bp", 0) / 1e6:,.1f} Mbp)')
    ck.done('assembly', outputs)
    if not args.assembly and stage_megahit_graph(out, ck, getattr(args, 'force_overwrite', False)):
        shutil.rmtree(out / 'work/megahit', ignore_errors=True)
    return path


def run_diamond(runner, args, config, query, hits, temp, label):
    temp.mkdir(parents=True, exist_ok=True)
    tmp_hits = hits.with_suffix('.partial')
    extra = config.get('diamond_args', DEFAULT_DIAMOND_ARGS)
    runner.run('diamond', ['blastp', '--db', config['diamond_db'], '--query', query, '--out', tmp_hits,
                           '--threads', args.threads, *extra, '--tmpdir', temp,
                           '--outfmt', '6', 'qseqid', 'sseqid', 'pident', 'length', 'evalue', 'bitscore', 'staxids'], label)
    tmp_hits.replace(hits)
    shutil.rmtree(temp, ignore_errors=True)


def classify_assembly(runner, args, config, out, assembly, seqs, tax, ck, warnings, label='preliminary'):
    """Prodigal -> Tiara prefilter -> DIAMOND -> per-rank vote. Returns everything downstream needs."""
    cdir = out / ('classification' if label == 'preliminary' else 'final/classification')
    cdir.mkdir(parents=True, exist_ok=True)
    faa = cdir / 'orfs.faa'
    if not ck.get(f'{label}_prodigal', inputs=[assembly], required=[faa, cdir / 'orfs.gff'],
                  legacy_path=out / 'logs/previous_run.json'):
        note(f'4    {label}: Prodigal ORFs')
        runner.run('prodigal', ['-i', assembly, '-a', faa, '-o', cdir / 'orfs.gff', '-f', 'gff', '-p', 'meta', '-q'],
                   f'{label}_prodigal')
        ck.done(f'{label}_prodigal', [faa, cdir / 'orfs.gff'])
    coding, orfs = orf_table(faa)
    pre, selected = {}, None
    if args.prefilter == 'tiara' and label == 'preliminary':
        tpath = cdir / 'tiara.tsv'
        if not ck.get('tiara', inputs=[assembly], required=[tpath], legacy_path=out / 'logs/previous_run.json'):
            note('4    Tiara domain prefilter')
            runner.run('tiara', ['-i', assembly, '-o', tpath, '-m', args.min_contig_len, '-t', args.threads, '--probabilities'],
                       'tiara')
            ck.done('tiara', [tpath])
        pre = prefilter_decisions(seqs, tiara_calls(tpath), coding, orfs, args.rescue_coding_density,
                                  args.rescue_eukarya, args.prefilter_audit)
        selected = {c for c, r in pre.items() if r['decision'].startswith('search') or r['audited']}
        by = defaultdict(lambda: [0, 0])
        for r in pre.values(): by[r['decision']][0] += 1; by[r['decision']][1] += r['length']
        for k, (n, bp) in sorted(by.items()): note(f'       {k}: {n:,} contigs, {bp / 1e6:,.2f} Mbp')
        note(f'       audit sample: {sum(r["audited"] for r in pre.values()):,} removed contigs searched anyway')
    hits = (out / 'diamond' / 'hits.tsv') if label == 'preliminary' else (out / 'final' / 'diamond' / 'hits.tsv')
    hits.parent.mkdir(parents=True, exist_ok=True)
    diamond_inputs = [faa] + ([cdir / 'tiara.tsv'] if args.prefilter == 'tiara' and label == 'preliminary' else [])
    if not ck.get(f'{label}_diamond', inputs=diamond_inputs, required=[hits],
                  legacy_path=out / 'logs/previous_run.json'):
        query = cdir / 'diamond_query.faa'
        cap = None if args.max_orfs_per_contig == 'all' else int(args.max_orfs_per_contig)
        total, sent = write_query(faa, query, selected, orfs, cap, args.orf_selection)
        note(f'5    {label}: DIAMOND on {sent:,}/{total:,} proteins ({100 * sent / max(1, total):.1f}%), '
             f'ORF cap {args.max_orfs_per_contig} ({args.orf_selection})')
        if sent: run_diamond(runner, args, config, query, hits, out / 'work' / f'{label}_diamond_tmp', f'{label}_diamond')
        else: hits.write_text('')
        query.unlink(missing_ok=True)
        ck.done(f'{label}_diamond', [hits], proteins_total=total, proteins_sent=sent)
    vote_cache = cdir / 'votes.json.gz'
    if ck.get(f'{label}_votes', inputs=[hits], required=[vote_cache]):
        with gzip.open(vote_cache, 'rt') as handle:
            result = json.load(handle)
        calls, stats = result['calls'], result['stats']
    else:
        note(f'6    {label}: per-rank bitscore vote')
        calls, stats = tb.classify_hits(hits, tax, tb.ORDER, args.bitscore_range, args.max_hits_per_orf,
                                      args.min_support, args.support_denominator)
        if stats.get('hits') and not calls:
            raise RuntimeError('DIAMOND hits carried no usable taxids: the database needs taxonomy (makedb --taxonmap/--taxonnodes).')
        temporary = vote_cache.with_suffix('.tmp.gz')
        with gzip.open(temporary, 'wt') as handle:
            json.dump(dict(calls=calls, stats=stats), handle, separators=(',', ':'))
        temporary.replace(vote_cache)
        ck.done(f'{label}_votes', [vote_cache])
    if stats.get('noncontiguous_orfs'):
        warnings.append(f'{label} DIAMOND output had {stats["noncontiguous_orfs"]} non-contiguous ORF groups.')
    if stats.get('hits') and not calls:
        raise RuntimeError('DIAMOND hits carried no usable taxids: the database needs taxonomy (makedb --taxonmap/--taxonnodes).')
    (cdir / 'vote_stats.json').write_text(json.dumps(stats, indent=2) + '\n')
    return calls, pre, coding, orfs


def main(args):
    config_path = Path(args.config).resolve(); config = json.loads(config_path.read_text())
    for key in ('diamond_db', 'taxdump', 'phyloflash_db', 'bakta_db', 'annotation_metadata',
                'pathwaygenie_script', 'pathwaygenie_hmm_dir', 'pathwaygenie_config'):
        if config.get(key):
            p = Path(os.path.expandvars(config[key])).expanduser()
            config[key] = str((config_path.parent / p).resolve())
    for key in ('read1', 'read2', 'assembly', 'assembly_graph', 'references', 'host', 'host_cache_dir'):
        if getattr(args, key, None): setattr(args, key, str(Path(getattr(args, key)).resolve()))
    validate(args, config)
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    with output_lock(out):
        return run_pipeline(args, config, out)


def run_pipeline(args, config, out):
    previous = None
    try:
        previous = json.loads((out / 'run.json').read_text())
        if not isinstance(previous, dict): previous = None
    except (OSError, ValueError):
        pass
    previous_contexts = None
    if previous and previous.get('arguments') and previous.get('config'):
        try:
            previous_contexts = checkpoint_context(argparse.Namespace(**previous['arguments']), previous['config'])
        except (AttributeError, TypeError, KeyError):
            previous_contexts = None
    runner = Runner(config, out, args.memory)
    # Preserve the previous manifest's timestamp: old completed runs can supply a
    # success proof for stages that had no individual checkpoint in older releases.
    legacy_run = out / 'logs' / 'previous_run.json'
    if previous:
        shutil.copy2(out / 'run.json', legacy_run)
    ck = Checkpoints(out, force=getattr(args, 'force_overwrite', False),
                     contexts=checkpoint_context(args, config), previous_contexts=previous_contexts, log=note)
    ck.status['steps'].pop('ai_summary', None)
    if not getattr(args, 'binning', []): ck.status['steps'].pop('binning', None)
    manifest = dict(version=VERSION, arguments={k: v for k, v in vars(args).items()}, config=config,
                    start=time.strftime('%FT%T%z'), status='running')
    atomic_json(out / 'run.json', manifest)
    warnings = []
    t0 = time.time()
    try:
        if not ck.get('dbinfo'):
            runner.run('diamond', ['dbinfo', '--db', config['diamond_db']], 'database_preflight'); ck.done('dbinfo')
        stage_phyloflash(runner, args, config, out, ck)
        reads = stage_qc(runner, args, out, ck)
        reads = stage_host_filter(runner, args, out, reads, ck)
        assembly = stage_assembly(runner, args, out, reads, ck)
        seqs = load_sequences(assembly)
        ids = list(seqs); lengths = {c: len(s) for c, s in seqs.items()}
        tax = Taxonomy(config['taxdump'])
        calls, pre, coding, orfs = classify_assembly(runner, args, config, out, assembly, seqs, tax, ck, warnings)

        # Exclusions: Tiara-removed eukarya/organelles (unless DIAMOND on the audit sample
        # showed otherwise) and Metazoa/Viridiplantae by kingdom vote (7.4 rule).
        exclude_kingdoms = {k.strip() for k in args.exclude_kingdoms.split(',') if k.strip()}
        excluded_kingdom = {c for c, r in calls.items() if r['calls']['kingdom'][0] in exclude_kingdoms}
        prefilter_excluded = set()
        audit_rows = []
        for c, r in pre.items():
            if r['decision'] in ('skip_eukarya', 'skip_organelle'):
                if r['audited']:
                    dom = calls.get(c, {}).get('calls', tb.empty_calls())['domain'][0]
                    audit_rows.append(dict(r, audit_domain=dom,
                                           audit_genus=calls.get(c, {}).get('calls', tb.empty_calls())['genus'][0]))
                    if dom in ('Bacteria', 'Archaea'): continue   # DIAMOND evidence overrides Tiara
                prefilter_excluded.add(c)
            elif r['decision'] == 'skip_unknown' and r['audited']:
                dom = calls.get(c, {}).get('calls', tb.empty_calls())['domain'][0]
                audit_rows.append(dict(r, audit_domain=dom,
                                       audit_genus=calls.get(c, {}).get('calls', tb.empty_calls())['genus'][0]))
        excluded = excluded_kingdom | prefilter_excluded
        if pre:
            tsv(out / 'classification' / 'prefilter.tsv', list(pre.values()),
                ['contig', 'length', 'tiara', 'tiara_stage2', 'orfs', 'coding_density', 'decision', 'audited'])
            if audit_rows:
                tsv(out / 'classification' / 'prefilter_audit.tsv', audit_rows,
                    ['contig', 'length', 'tiara', 'coding_density', 'decision', 'audit_domain', 'audit_genus'])
            removed = [r for r in pre.values() if r['decision'] in ('skip_eukarya', 'skip_organelle')]
            aud = [r for r in audit_rows if r['decision'] in ('skip_eukarya', 'skip_organelle')]
            prok = [r for r in aud if r['audit_domain'] in ('Bacteria', 'Archaea')]
            if aud:
                frac = sum(r['length'] for r in prok) / max(1, sum(r['length'] for r in aud))
                est = frac * sum(r['length'] for r in removed)
                msg = (f'Tiara audit: {len(prok)}/{len(aud)} sampled removed contigs were prokaryotic by DIAMOND '
                       f'(~{est / 1e6:.2f} Mbp of removed sequence estimated prokaryotic; top genera: '
                       f'{", ".join(g for g, _ in Counter(r["audit_genus"] for r in prok).most_common(4))}).')
                note('     ' + msg)
                if prok: warnings.append(msg + ' Consider --rescue-eukarya or --prefilter none for this sample.')
        if excluded:
            write_fasta(out / 'classification' / 'excluded_animal_plant_contamination.fasta',
                        ((c, seqs[c]) for c in ids if c in excluded_kingdom))
            write_fasta(out / 'classification' / 'excluded_tiara_eukarya_organelle.fasta',
                        ((c, seqs[c]) for c in ids if c in prefilter_excluded))

        binnable = {c: (calls[c]['calls'] if c in calls else tb.empty_calls()) for c in ids if c not in excluded}
        partitions = {r: tb.partition(binnable, r, lengths, args.min_bin_length, args.min_bin_contigs) for r in args.ranks}
        labels = {r: {c: tb.fallback_label(v, r) for c, v in binnable.items()} for r in args.ranks}
        hits_n = {c: calls[c]['orfs_with_hits'] for c in calls}
        R = args.reassemble_rank
        part = partitions.get(R) or partitions[args.ranks[-1]]

        # Eligible bins for reassembly: named, prokaryotic majority, under the size cap.
        groups = defaultdict(list)
        for c, l in part.items(): groups[tb.sanitize(l)].append(c)
        eligible = {}
        if not args.skip_reassembly:
            cats = {x.strip() for x in args.reassemble_categories.split(',')}
            for name, members in groups.items():
                if name == tb.UNCLASSIFIED: continue
                if name.startswith('unclassified_'):   # domain-only catch-all: a mixture by construction
                    eligible[name] = dict(members=members, bp=sum(lengths[c] for c in members), domain='mixed',
                                          skip='domain-only catch-all bin (mixed lineages)'); continue
                bp = sum(lengths[c] for c in members); dom = tb.majority_domain(members, binnable, lengths)
                eligible[name] = dict(members=members, bp=bp, domain=dom,
                                      skip=(f'domain {dom} not in --reassemble-categories' if dom not in cats else
                                            f'{bp / 1e6:.1f} Mbp exceeds --max-bin-mbp {args.max_bin_mbp:g}'
                                            if bp > args.max_bin_mbp * 1e6 else None))
        contig_bins = {c: n for n, e in eligible.items() if not e['skip'] for c in e['members']}

        # 7: one stringent mapping pass for coverage, breadth and competitive pools.
        covfile = out / 'work' / 'coverage.tsv'; poolfile = out / 'work' / 'pool_counts.json'
        pool = Pools(out / 'work' / 'read_pools') if contig_bins else None
        mapping_inputs = [assembly, *reads, out / 'diamond/hits.tsv']
        if args.prefilter == 'tiara': mapping_inputs.append(out / 'classification/tiara.tsv')
        cpt = ck.get('mapping', inputs=mapping_inputs, required=[covfile, poolfile])
        if cpt and pool:
            # Completed candidates have deliberately discarded their read pools.
            # Only regenerate mapping when an unfinished candidate needs a missing pool.
            pc = json.loads(poolfile.read_text())
            missing = [name for name, e in eligible.items() if not e['skip']
                       and not cached_reassembly(ck, out, R, name, e, seqs, assembly)
                       and pc.get('counts', {}).get(name, 0) > 0
                       and any(count and not (pool.directory / f'{name}.{suffix}.fq.gz').is_file()
                               for suffix, count in pc.get('suffix_counts', {}).get(name, dict(R1=1, R2=1) if args.read2 else dict(SE=1)).items())]
            if missing:
                ck.start('mapping', 'Regenerating missing read pools for unfinished bins')
                cpt = None
        if cpt:
            cov, breadth = {}, {}
            with open(covfile) as f:
                next(f)
                for line in f:
                    c, d, b = line.rstrip('\n').split('\t'); cov[c] = float(d); breadth[c] = float(b)
            pc = json.loads(poolfile.read_text()) if poolfile.exists() else {}
            if pool:
                pool.counts.update(pc.get('counts', {})); pool.bases.update(pc.get('bases', {}))
                for name, values in pc.get('suffix_counts', {}).items(): pool.suffix_counts[name].update(values)
            routing = pc.get('routing', {})
        else:
            note(f'7    Stringent BWA mapping of all QC reads: coverage + read pools for {len(set(contig_bins.values()))} bins')
            if pool:
                for path in pool.directory.glob('*.fq.gz'): path.unlink()
                for path in (out / 'reassembly' / R).glob('*/downsampled.json'): path.unlink()
            cov, routing, breadth = stream_mapping(runner, assembly, reads, args.threads, 'mapping', strict=True,
                                                   contig_bins=contig_bins, pools=pool, breadth=True)
            if getattr(args, 'bounded_kmer_walk', None):
                if not pool: raise ValueError('Bounded walk requires competitive seed read pools')
                from helper_script._internal.metahopper_recruit import bounded_walk
                note('     Experimental bounded end-k-mer recruitment for explicitly selected bins')
                bounded_walk(reads, pool, eligible, seqs, args.bounded_kmer_walk,
                             out / 'reassembly' / R / 'bounded_walk.json',
                             rounds=args.walk_rounds, timeout=args.walk_timeout)
            write_if_changed(covfile, 'contig\tmean_depth\tcovered_fraction\n' + ''.join(
                f'{c}\t{cov.get(c, 0.0)}\t{breadth.get(c, 0.0)}\n' for c in ids))
            write_if_changed(poolfile, json.dumps(dict(counts=dict(pool.counts) if pool else {},
                                                       bases=dict(pool.bases) if pool else {},
                                                       suffix_counts={n:dict(v) for n,v in pool.suffix_counts.items()} if pool else {}, routing=routing), sort_keys=True))
            ck.done('mapping', [covfile, poolfile])
        write_classification(out / 'classification' / 'contig_classification.tsv', ids, seqs, calls, cov, breadth,
                             coding, orfs, hits_n, pre, excluded_kingdom, prefilter_excluded)

        bdir = out / 'binarena'; bdir.mkdir(exist_ok=True)
        preliminary_outputs = bin_outputs(out, args.ranks) + [bdir / 'binarena_input.tsv']
        if not ck.get('preliminary_bins', inputs=mapping_inputs + [covfile],
                      required=preliminary_outputs, legacy_path=legacy_run):
            note('8    Taxonomic rank partitions (fallback names; small bins cascade upward)')
            write_rank_bins(out / 'bins', args.ranks, partitions, {c: seqs[c] for c in binnable},
                            out / 'classification' / 'unclassified_contigs.fasta')
            orient = {c: seqs[c] for c in ids if (args.binarena_include_excluded or c not in excluded)}
            columns = tb.ordinate(orient, args.binarena_kmers, args.binarena_methods, args.binarena_min_length,
                                  args.binarena_max_contigs, args.binarena_force, args.binarena_seed, outdir=bdir, log=note)
            write_binarena(bdir / 'binarena_input.tsv', ids, seqs, calls, labels, R if R in args.ranks else args.ranks[-1],
                           part, cov, breadth, coding, orfs, pre, excluded, columns, args.ranks)
            ck.done('preliminary_bins', bin_outputs(out, args.ranks) + [bdir / 'binarena_input.tsv'])

        # 9: guarded Unicycler reassembly at one rank.
        accepted = {}
        if not args.skip_reassembly:
            accepted = stage_reassembly(runner, args, out, R, eligible, groups, seqs, pool, cov, warnings, ck, assembly)
        else:
            note('9    Reassembly skipped'); ck.skip('reassembly', 'Disabled by --skip-reassembly')

        # 10: consolidated final assembly.
        summaries = stage_final(runner, args, config, out, R, groups, seqs, binnable, calls, accepted, cov, breadth,
                                coding, orfs, pre, excluded, reads, warnings, ck, legacy_run)
        if args.checkm:
            run_checkm(runner, args, out, out / 'final/bins', args.ranks, summaries, warnings, ck, legacy_run)
        else:
            ck.skip('checkm', 'Disabled; use --checkm to assess final bins')
        if getattr(args, 'annotate', None) == 'bakta':
            from helper_script.metahopper_annotate import annotate_run
            ck.start('annotation', 'Per-bin Bakta caches are checked individually')
            note(f'     Bakta annotation at {args.annotation_rank} rank')
            annotation = annotate_run(out, config, args.annotation_rank, 'final', args.threads,
                                      args.annotation_mode, args.annotation_timeout_h,
                                      force=getattr(args, 'force_overwrite', False),
                                      translation_table=args.annotation_translation_table, runner=runner, log=note)
            warnings.extend(annotation['warnings'])
            if any(row['status'] == 'failed' for row in annotation['bins']):
                ck.fail('annotation', 'One or more bins failed; successful bins remain cached')
            else:
                ck.done('annotation', [annotation['summary']])
        else:
            ck.skip('annotation', 'Disabled; use --annotate bakta')
        if getattr(args, 'pathways', None) == 'pathwaygenie':
            from helper_script.metahopper_pathways import run_pathways
            ck.start('pathways', 'PathwayGenie validates per-bin Prodigal/HMMER caches')
            pathways = run_pathways(out, config, args.pathway_rank, 'final', args.threads,
                                    args.pathway_jobs, force=getattr(args, 'force_overwrite', False), log=note)
            warnings.extend(pathways['warnings'])
            if pathways['status'] == 'partial':
                ck.fail('pathways', 'Some bins failed; available evidence remains reportable')
            else:
                ck.done('pathways', [pathways['manifest']])
        else:
            ck.skip('pathways', 'Disabled; use --pathways pathwaygenie')
        if args.inspect != 'off': stage_inspect(args, out, R, reads, ck)
        else: ck.skip('inspection', 'Disabled by --inspect off')
        if not args.skip_report:
            ck.start('report')
            if write_report(out, args): ck.done('report', [out / 'metahopper_report.html'])
            else: ck.fail('report', 'Report generation failed; see terminal output')
        else: ck.skip('report', 'Disabled by --skip-report')
        manifest.update(status='completed')
    except BaseException as e:
        manifest.update(status='failed', error=str(e) or type(e).__name__)
        ck.fail(error=str(e) or type(e).__name__)
        raise
    finally:
        manifest.update(end=time.strftime('%FT%T%z'), hours=round((time.time() - t0) / 3600, 3), warnings=warnings)
        atomic_json(out / 'run.json', manifest)
        failed = any(step.get('status') == 'failed' for step in ck.status['steps'].values())
        ck.finish('failed' if manifest['status'] == 'failed' else 'completed_with_warnings' if warnings or failed else 'completed')
        if warnings: (out / 'logs' / 'warnings.txt').write_text('\n'.join(warnings) + '\n')
    for w in warnings: note('WARNING: ' + w)
    if getattr(args, 'binning', []):
        stage_binning(args, config, out, ck, manifest, t0)
    if not args.skip_report and not getattr(args, 'skip_portable', False) and (out / 'metahopper_report.html').is_file():
        try:
            from helper_script.metahopper_package import create_package
            create_package(out, log=note)
        except (OSError, ValueError, TypeError, KeyError) as exc:
            message = 'Portable package not created: ' + str(exc) + '; HTML and scientific outputs retained. See portable_package.json.'
            warnings.append(message); manifest['warnings'] = warnings
            atomic_json(out / 'run.json', manifest); ck.finish('completed_with_warnings')
            note('WARNING: ' + message)
    note(f'Done in {(time.time() - t0) / 3600:.2f} h: {out}')


def read_summaries(base, ranks):
    result = {}
    for rank in ranks:
        with open(base / 'bins' / rank / 'summary.tsv') as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if not {'bin', 'num_contigs', 'total_length_bp'}.issubset(reader.fieldnames or []):
                raise ValueError('Incomplete bin summary at ' + rank)
            result[rank] = {row['bin']: row for row in reader}
    return result


def bin_outputs(base, ranks):
    outputs = []
    for rank in ranks:
        directory = base / 'bins' / rank
        outputs += [directory / 'summary.tsv', directory / 'bin_membership.tsv']
        if (directory / 'summary.tsv').is_file():
            with open(directory / 'summary.tsv') as handle:
                outputs += [directory / (row['bin'] + '.fasta') for row in csv.DictReader(handle, delimiter='\t') if row.get('bin')]
    return outputs


def reassembly_cache_args(out, rank, name, entry, seqs, assembly):
    directory = out / 'reassembly' / rank / name
    result = directory / 'result.json'
    required = [result]
    try:
        row = json.loads(result.read_text())
        if row.get('outcome') == 'accepted': required.append(directory / 'assembly.fasta')
    except (OSError, ValueError, TypeError, AttributeError):
        pass
    return dict(inputs=[assembly, out / 'work/coverage.tsv', out / 'work/pool_counts.json'],
                options=dict(sequence_sha256=sequence_digest((c, seqs[c]) for c in entry['members']), skip=entry['skip']),
                required=required, legacy_path=result)


def cached_reassembly(ck, out, rank, name, entry, seqs, assembly):
    return ck.peek(f'reassembly__{rank}__{name}', **reassembly_cache_args(out, rank, name, entry, seqs, assembly))


def pool_suffix_counts(pool, name, paired):
    if not pool: return {}
    return dict(pool.suffix_counts.get(name) or (dict(R1=pool.counts[name] // 2, R2=pool.counts[name] // 2)
                                                if paired else dict(SE=pool.counts[name])))


def stage_reassembly(runner, args, out, R, eligible, groups, seqs, pool, cov, warnings, ck, assembly):
    note(f'9    Unicycler reassembly at {R} rank (one bin at a time)')
    rroot = out / 'reassembly' / R; rroot.mkdir(parents=True, exist_ok=True)
    started = time.time(); rows = {}; accepted = {}
    order = sorted(eligible, key=lambda n: eligible[n]['bp'])
    lengths = {c: len(s) for c, s in seqs.items()}
    gcn = {c: s.count('G') + s.count('C') for c, s in seqs.items()}
    for i, name in enumerate(order, 1):
        e = eligible[name]; wdir = rroot / name; done = wdir / 'result.json'
        stage = f'reassembly__{R}__{name}'
        if ck.get(stage, **reassembly_cache_args(out, R, name, e, seqs, assembly)):
            row = json.loads(done.read_text()); rows[name] = row
            if row['outcome'] == 'accepted': accepted[name] = wdir / 'assembly.fasta'
            continue
        wdir.mkdir(exist_ok=True)
        for filename in ('assembly.fasta', 'assembly.gfa', 'contig_graph_aliases.tsv', 'original_to_candidate.paf'):
            (wdir / filename).unlink(missing_ok=True)
        # A stale downsampling marker cannot describe freshly recreated read pools.
        if getattr(args, 'force_overwrite', False): (wdir / 'downsampled.json').unlink(missing_ok=True)
        before = tb.bin_stats(e['members'], lengths, gcn)
        row = dict(bin=name, outcome='', elapsed_seconds=0.0, contigs_before=before['num_contigs'],
                   total_length_before_bp=before['total_length_bp'], N50_before=before['N50'],
                   contigs_after='', total_length_after_bp='', N50_after='', original_sequence_retained='',
                   recovered_fraction='', marker_check='not evaluated', extension_rounds=0,
                   seed_templates=sum(v for s,v in pool_suffix_counts(pool, name, bool(args.read2)).items() if s != 'R2'), accepted_templates='',
                   recruitment_seconds='', assembly_seconds='', polish_seconds='', polish_outcome='not_run', reason='')
        audit = rroot / 'bounded_walk.json'
        if getattr(args, 'bounded_kmer_walk', None) and audit.is_file():
            walk = json.loads(audit.read_text()); entry = walk.get('bins', {}).get(name, {})
            row['extension_rounds'] = entry.get('rounds', 0)
            row['seed_templates'] = entry.get('seed_templates', row['seed_templates'])
            row['walk_added_templates'] = entry.get('added_templates', 0)
            row['walk_added_bases'] = entry.get('added_bases', 0)
            row['walk_stop_reason'] = entry.get('stop_reason', 'not_requested')
            row['recruitment_seconds'] = walk.get('elapsed_seconds', 0)
        note(f'  {i}/{len(order)} {name}: {before["total_length_bp"] / 1e6:.2f} Mbp, {before["num_contigs"]:,} contigs')
        t = time.time(); udir = out / 'work' / f'unicycler_{name}'
        try:
            if e['skip']: raise ValueError('skipped: ' + e['skip'])
            if not pool or not pool.counts.get(name): raise ValueError('skipped: no unambiguous recruited reads')
            suffix_counts = pool_suffix_counts(pool, name, bool(args.read2))
            depth = pool.bases.get(name, 0) / max(1, before['total_length_bp'])
            templates = sum(v for s,v in suffix_counts.items() if s != 'R2')
            marker = wdir / 'downsampled.json'
            if marker.is_file():
                sampled = json.loads(marker.read_text()); templates = sampled['templates']
                suffix_counts = sampled.get('suffix_counts', suffix_counts)
            elif args.target_coverage and depth > args.target_coverage:
                fraction = args.target_coverage / depth
                if suffix_counts.get('R1'):
                    kept = downsample_pool(pool.directory, name, ['R1', 'R2'], fraction)
                    suffix_counts.update(R1=kept, R2=kept)
                if suffix_counts.get('SE'):
                    suffix_counts['SE'] = downsample_pool(pool.directory, name, ['SE'], fraction)
                templates = sum(v for s,v in suffix_counts.items() if s != 'R2')
                marker.write_text(json.dumps(dict(templates=templates, depth=depth, suffix_counts=suffix_counts)))
                note(f'     recruited depth ~{depth:,.0f}x -> downsampled to ~{args.target_coverage:g}x ({templates:,} templates)')
            row['accepted_templates'] = templates
            ureads = (['-1', pool.directory / f'{name}.R1.fq.gz', '-2', pool.directory / f'{name}.R2.fq.gz']
                      if suffix_counts.get('R1') else [])
            if suffix_counts.get('SE'): ureads += ['-s', pool.directory / f'{name}.SE.fq.gz']
            if not ureads: raise ValueError('skipped: no reads remain after coverage downsampling')
            if udir.exists(): shutil.rmtree(udir)
            runner.run('unicycler', ureads + ['-o', udir, '-t', args.threads, '--mode', args.mode, '--keep', '0',
                                              '--spades_options', f'-m {args.memory}'], f'{name}_unicycler',
                       timeout=args.reassembly_timeout_h * 3600 or None)
            row['assembly_seconds'] = round(time.time() - t, 1)
            original_candidates = [x for x in fasta(udir / 'assembly.fasta') if len(x[1]) >= args.min_contig_len]
            cand = [(f'{name}_reassembled_{k:05d}', s.upper()) for k, (n_, s) in enumerate(original_candidates, 1)]
            if not cand: raise ValueError(f'no reassembled contigs >= {args.min_contig_len} bp')
            write_fasta(wdir / 'assembly.fasta', cand)
            tsv(wdir / 'contig_graph_aliases.tsv',
                [dict(contig=c[0], gfa_record=original[0]) for c, original in zip(cand, original_candidates)],
                ['contig', 'gfa_record'])
            if (udir / 'assembly.gfa').exists(): shutil.copy(udir / 'assembly.gfa', wdir / 'assembly.gfa')
            write_fasta(wdir / 'original.fasta', ((c, seqs[c]) for c in e['members']))
            runner.run('minimap2', ['-x', 'asm5', '-c', '--secondary=no', '-t', args.threads,
                                    wdir / 'assembly.fasta', wdir / 'original.fasta'], f'{name}_retention',
                       stdout=wdir / 'original_to_candidate.paf')
            retained = paf_retention(wdir / 'original_to_candidate.paf', {c: lengths[c] for c in e['members']})
            clen = {c: len(s) for c, s in cand}; cgc = {c: s.count('G') + s.count('C') for c, s in cand}
            after = tb.bin_stats(list(clen), clen, cgc)
            row.update(contigs_after=after['num_contigs'], total_length_after_bp=after['total_length_bp'],
                       N50_after=after['N50'], original_sequence_retained=round(retained, 4),
                       recovered_fraction=round(after['total_length_bp'] / max(1, before['total_length_bp']), 4))
            row['outcome'] = candidate_decision(before, after, retained, args.min_retained, args.max_length_inflation)
            row['reason'] = f'retained {retained:.1%}; length ratio {row["recovered_fraction"]:.2f}'
            (wdir / 'original.fasta').unlink(missing_ok=True)
            if row['outcome'] == 'accepted': accepted[name] = wdir / 'assembly.fasta'
            note(f'     {row["outcome"]}: {row["reason"]}; contigs {before["num_contigs"]}->{after["num_contigs"]}, '
                 f'N50 {before["N50"]:,}->{after["N50"]:,}')
        except (RuntimeError, ValueError, FileNotFoundError) as ex:
            msg = str(ex)
            row['outcome'] = 'skipped' if msg.startswith('skipped') else 'failed_fallback_original'
            row['reason'] = msg
            if not msg.startswith('skipped'): warnings.append(f'{name}: {msg}')
            note(f'     {msg}' if row['outcome'] == 'skipped' else f'     {row["outcome"]}: {msg}')
        finally:
            if udir.exists(): shutil.rmtree(udir)
        row['elapsed_seconds'] = round(time.time() - t, 1)
        for side in ('before', 'after'):   # 7.4 historical aliases
            row[f'total_length_{side}'] = row[f'total_length_{side}_bp']
        atomic_json(done, row); rows[name] = row
        if row['outcome'].startswith('failed'):
            ck.fail(stage, row['reason'])
        else:
            outputs = [done]
            if row['outcome'] == 'accepted':
                outputs += [wdir / 'assembly.fasta']
                outputs += [wdir / name_ for name_ in ('assembly.gfa', 'contig_graph_aliases.tsv') if (wdir / name_).is_file()]
            ck.done(stage, outputs)
        if pool and not row['outcome'].startswith('failed'):
            for p in pool.directory.glob(f'{name}.*.fq.gz'): p.unlink()
    fields = list(dict.fromkeys(k for r in rows.values() for k in r))
    with open(out / 'bins' / R / 'reassembly_summary.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fields, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows.values())
    (rroot / 'rank_timing.json').write_text(json.dumps(dict(
        elapsed_seconds=time.time() - started, candidate_quality_seconds=0,
        note='Rank time covers Unicycler and retention checks; the shared mapping pass is excluded.'), indent=2))
    return accepted


def stage_final(runner, args, config, out, R, groups, seqs, binnable, calls, accepted, cov, breadth,
                coding, orfs, pre, excluded, reads, warnings, ck, legacy_run=None):
    fdir = out / 'final'
    outputs = [fdir / name for name in ('assembly/consolidated_contigs.fasta', 'assembly/contig_provenance.tsv',
                                       'classification/contig_classification.tsv', 'binarena/binarena_input.tsv')]
    mutable = [fdir / 'bins' / rank / 'summary.tsv' for rank in args.ranks]
    inputs = [out / 'diamond/hits.tsv', out / 'work/coverage.tsv', *reads,
              out / ('assembly/preliminary_contigs.fasta' if args.assembly else 'megahit/final.contigs.fa')]
    inputs += [accepted[name] for name in sorted(accepted)]
    if ck.get('final', inputs=inputs, options={'accepted': sorted(accepted)},
              required=outputs + bin_outputs(fdir, args.ranks), legacy_path=legacy_run, mutable_files=mutable):
        try:
            return read_summaries(fdir, args.ranks)
        except (OSError, ValueError, KeyError):
            ck.start('final', 'Regenerating incomplete bin summaries')
    note('10   Consolidated final assembly and final bins')
    # Assessment of an old final bin set must not be shown for regenerated bins.
    (fdir / 'checkm.tsv').unlink(missing_ok=True)
    (ck.dir / 'checkm.json').unlink(missing_ok=True)
    fdir = out / 'final'; adir = fdir / 'assembly'; adir.mkdir(parents=True, exist_ok=True)
    records, prov, final_calls = [], [], {}
    consensus = {n: tb.bin_consensus(m, binnable) for n, m in groups.items() if n in accepted}
    for name in sorted(groups):
        safe = tb.sanitize(name)
        if name in accepted:
            src = list((n_.split()[0], s.upper()) for n_, s in fasta(accepted[name])); typ = 'reassembled'
            src_path = accepted[name]
        else:
            src = [(c, seqs[c]) for c in groups[name]]; typ = 'original'; src_path = out / 'bins' / R / f'{safe}.fasta'
        for k, (sid, s) in enumerate(src, 1):
            fid = f'MH_{typ}_{safe}_{k:07d}'
            records.append((fid, s)); prov.append([fid, R, name, typ, str(src_path), sid])
            if typ == 'original': final_calls[fid] = binnable[sid]
            else: final_calls[fid] = consensus[name]
    write_fasta(adir / 'consolidated_contigs.fasta', records)
    with open(adir / 'contig_provenance.tsv', 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['final_contig', 'source_rank', 'source_bin', 'source_type', 'source_fasta', 'source_record'])
        w.writerows(prov)
    fseqs = dict(records); fids = list(fseqs); flen = {c: len(s) for c, s in fseqs.items()}
    src_of = {p[0]: p[5] for p in prov if p[3] == 'original'}
    # Coverage: reuse preliminary values unless reassembled sequence exists (then remap).
    if accepted:
        note('     remapping QC reads to the consolidated assembly (reassembled bins present)')
        fcov, _, fbreadth = stream_mapping(runner, adir / 'consolidated_contigs.fasta', reads, args.threads,
                                           'final_mapping', strict=True, breadth=True)
        reas = [(c, fseqs[c]) for c in fids if c not in src_of]
        rdir = out / 'work' / 'final_prodigal'; rdir.mkdir(parents=True, exist_ok=True)
        write_fasta(rdir / 're.fasta', reas)
        runner.run('prodigal', ['-i', rdir / 're.fasta', '-a', rdir / 're.faa', '-o', rdir / 're.gff', '-f', 'gff',
                                '-p', 'meta', '-q'], 'final_prodigal')
        rcod, rorf = orf_table(rdir / 're.faa'); shutil.rmtree(rdir)
    else:
        fcov = {c: cov.get(src_of[c]) for c in fids}; fbreadth = {c: breadth.get(src_of[c]) for c in fids}
        rcod, rorf = Counter(), Counter()
    fcoding = Counter({c: (coding[src_of[c]] if c in src_of else rcod[c]) for c in fids})
    forfs = {c: (orfs.get(src_of[c], 0) if c in src_of else rorf.get(c, 0)) for c in fids}
    fpre = {c: pre[src_of[c]] for c in fids if c in src_of and src_of[c] in pre}
    fcalls = {c: dict(calls=v, orfs_with_hits=(calls.get(src_of[c], {}).get('orfs_with_hits', 0) if c in src_of else 0))
              for c, v in final_calls.items()}
    write_classification(fdir / 'classification' / 'contig_classification.tsv', fids, fseqs, fcalls, fcov, fbreadth,
                         fcoding, forfs, {c: v['orfs_with_hits'] for c, v in fcalls.items()}, fpre, set(), set())
    fparts = {r: tb.partition(final_calls, r, flen, args.min_bin_length, args.min_bin_contigs) for r in args.ranks}
    flabels = {r: {c: tb.fallback_label(v, r) for c, v in final_calls.items()} for r in args.ranks}
    summaries = write_rank_bins(fdir / 'bins', args.ranks, fparts, fseqs, fdir / 'classification' / 'unclassified_contigs.fasta')
    fb = fdir / 'binarena'; fb.mkdir(exist_ok=True)
    columns = tb.ordinate(fseqs, args.binarena_kmers, args.binarena_methods, args.binarena_min_length,
                          args.binarena_max_contigs, args.binarena_force, args.binarena_seed, outdir=fb, log=note)
    write_binarena(fb / 'binarena_input.tsv', fids, fseqs, fcalls, flabels, R if R in args.ranks else args.ranks[-1],
                   fparts.get(R) or fparts[args.ranks[-1]], fcov, fbreadth, fcoding, forfs, fpre, set(), columns, args.ranks)
    produced = outputs + bin_outputs(fdir, args.ranks)
    ck.done('final', [path for path in produced if path not in mutable], mutable_files=mutable)
    return summaries


def run_checkm(runner, args, out, bins_dir, ranks, summaries, warnings, ck, legacy_run=None,
               preserve_other_ranks=False):
    """One CheckM run over every distinct named final bin (Unclassified excluded)."""
    table = out / 'final/checkm.tsv'
    scored = [bins_dir / rank / 'summary.tsv' for rank in ranks]
    inputs = [out / 'final/assembly/consolidated_contigs.fasta'] + [
        path for path in bin_outputs(out / 'final', ranks) if path.suffix == '.fasta']
    if ck.get('checkm', inputs=inputs, required=[table] + scored, legacy_path=legacy_run): return
    note('     CheckM (lineage_wf, reduced tree) on named final bins')
    inp = out / 'work' / 'checkm_input'; dest = out / 'work' / 'checkm_work'
    for d in (inp, dest):
        if d.exists(): shutil.rmtree(d)
    inp.mkdir(parents=True)
    keymap = {}
    for r in ranks:
        for name in summaries[r]:
            if name == tb.UNCLASSIFIED: continue
            key = f'{r}__{name}'; keymap[key] = (r, name)
            (inp / f'{key}.fasta').symlink_to(bins_dir / r / f'{name}.fasta')
    if not keymap:
        ck.skip('checkm', 'No named final bins to assess'); shutil.rmtree(inp); return
    partial = table.with_suffix('.partial.tsv'); partial.unlink(missing_ok=True)
    try:
        runner.run('checkm', ['lineage_wf', '-x', 'fasta', '-t', args.threads, '--pplacer_threads', min(args.threads, 4),
                              '--reduced_tree', '--tab_table', '-f', partial, inp, dest], 'checkm')
        if not partial.is_file(): raise RuntimeError('CheckM exited without a results table')
        with partial.open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if not {'Bin Id', 'Completeness', 'Contamination'}.issubset(reader.fieldnames or []):
                raise RuntimeError('CheckM results lack the required quality columns')
            results = list(reader)
        if {row.get('Bin Id') for row in results} != set(keymap):
            raise RuntimeError('CheckM did not report every submitted bin')
        if preserve_other_ranks and table.is_file():
            with table.open() as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                fields = reader.fieldnames
                selected_names = {name for rank, name in keymap.values()}
                retained = [row for row in reader if row.get('Bin Id') and (
                    row['Bin Id'].split('__', 1)[0] not in ranks if '__' in row['Bin Id']
                    else row['Bin Id'] not in selected_names)]
            if retained:
                # A genus-only update must not discard saved results for other ranks.
                fields = list(dict.fromkeys((fields or []) + list(results[0])))
                with partial.open('w', newline='') as handle:
                    writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
                    writer.writeheader()
                    writer.writerows(retained + results)
        partial.replace(table)
    except RuntimeError as e:
        warnings.append(f'CheckM failed: {e}'); ck.fail('checkm', str(e)); return
    finally:
        shutil.rmtree(inp, ignore_errors=True)
    with open(table) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            r, name = keymap.get(row.get('Bin Id'), (None, None))
            if not r: continue
            summaries[r][name].update(completeness_percent=row.get('Completeness', 'NA'),
                                      contamination_percent=row.get('Contamination', 'NA'),
                                      strain_heterogeneity_percent=row.get('Strain heterogeneity', 'NA'),
                                      marker_lineage=row.get('Marker lineage', 'NA'))
    for r in ranks:
        summary = bins_dir / r / 'summary.tsv'
        temporary = summary.with_suffix('.tmp.tsv')
        tsv(temporary, list(summaries[r].values()), tb.SUMMARY_FIELDS)
        temporary.replace(summary)
    shutil.rmtree(dest, ignore_errors=True)
    ck.done('checkm', [table] + scored)


def stage_inspect(args, out, R, reads, ck):
    """7.4 inspection (metahopper_inspect.py, unchanged): coverage profiles, terminal-junction
    support and optional reference trees for the endosymbiont panel + bins >=10% complete."""
    import importlib.util
    fasm = out / 'final/assembly/consolidated_contigs.fasta'
    required = [out / 'inspection/inspection.json']
    if ck.get('inspection', inputs=[fasm, out / 'final/classification/contig_classification.tsv',
                                     out / 'final/checkm.tsv', *reads], required=required,
              legacy_path=out / 'inspection/inspection.json'): return
    note(f'11   Inspection ({args.inspect}) with metahopper_inspect.py')
    try:
        spec = importlib.util.spec_from_file_location('metahopper_inspect', HERE / 'helper_script/metahopper_inspect.py')
        module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
        dataset = read_set(reads)
        result = module.inspect_run(out, mode=args.inspect, references=args.references, threads=args.threads,
                                    rank=R, assembly=fasm, r1=dataset.paired[0] if dataset.paired else None,
                                    r2=dataset.paired[1] if dataset.paired else None, single_reads=dataset.singles,
                                    assembly_sequences={n: s for n, s in fasta(fasm)},
                                    force=getattr(args, 'force_overwrite', False))
        for issue in result.get('errors', []): note(f'WARNING: inspection: {issue}')
        if result.get('errors') or any(row.get('status') == 'failed' for row in result.get('trees', [])):
            ck.fail('inspection', 'Inspection has incomplete analyses; see inspection/inspection.json')
        else:
            ck.done('inspection', [path for path in (out / 'inspection').rglob('*') if path.is_file()])
    except (RuntimeError, ValueError, OSError) as e:
        note(f'WARNING: inspection could not complete: {e}')
        (out / 'inspection').mkdir(exist_ok=True)
        (out / 'inspection' / 'inspection.json').write_text(json.dumps({'errors': [str(e)]}))
        ck.fail('inspection', str(e))


def write_report(out, args):
    """Always refresh report presentation, including on a fully cached run."""
    import importlib.util
    script = HERE / 'helper_script/metahopper_report.py'
    try:
        spec = importlib.util.spec_from_file_location('metahopper_report', script)
        module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
        layout = module.RunLayout(out, 'auto')
        opts = argparse.Namespace(input=out, output=out / 'metahopper_report.html', bin_set='auto', title=None,
                                  min_length=args.binarena_min_length, max_points=args.report_max_points,
                                  include_uncoordinated=False, no_fasta_stats=False, apply_split=None,
                                  split_outdir=None, contigs=None, pathways_rank=getattr(args, 'pathway_rank', 'genus'))
        (out / 'metahopper_report.html').write_text(module.build_report(layout, opts), encoding='utf-8')
        note(f'12   HTML report: {out / "metahopper_report.html"}')
        return True
    except Exception as e:  # a report failure must not fail a finished run
        note(f'WARNING: report not written ({type(e).__name__}: {e}); run metahopper_report.py -i {out}')
        return False


def stage_binning(args, config, out, ck, manifest, started):
    """Alternative candidate bins are an explicit stage of the normal run command."""
    from helper_script.metahopper_binning import run_pipeline_methods
    ck.status['status'] = 'running'
    ck.status.pop('finished_at', None)
    manifest['binning'] = dict(status='running', methods=args.binning)
    atomic_json(out / 'run.json', manifest)
    ck.start('binning', 'Candidate bin versions: ' + ', '.join(args.binning))
    try:
        record = run_pipeline_methods(out, config, args.binning, args.threads, args.binning_device,
                                      force=getattr(args, 'force_overwrite', False))
        ck.done('binning', [record])
        manifest['binning']['status'] = 'completed'
    except BaseException as exc:
        manifest['binning']['status'] = 'failed'
        manifest.update(status='failed', error='Binning: ' + str(exc))
        ck.fail('binning', str(exc)); ck.finish('failed')
        raise
    finally:
        manifest.update(end=time.strftime('%FT%T%z'), hours=round((time.time() - started) / 3600, 3))
        atomic_json(out / 'run.json', manifest)
    failed = any(step.get('status') == 'failed' for step in ck.status['steps'].values())
    ck.finish('completed_with_warnings' if manifest.get('warnings') or failed else 'completed')


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0], formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--version', action='version', version=f'MetaHopper {VERSION}')
    p.add_argument('-1', '--read1'); p.add_argument('-2', '--read2')
    p.add_argument('-o', '--out'); p.add_argument('-c', '--config')
    p.add_argument('--assembly', help='Skip MEGAHIT and use this FASTA')
    p.add_argument('--assembly-graph', help='GFA1 (.gfa or .gfa.gz) matching --assembly; retained for report graphs')
    host = p.add_mutually_exclusive_group()
    host.add_argument('--host', metavar='FASTA', help='Subtract reads aligned to this host reference after QC and before MEGAHIT (.gz supported)')
    host.add_argument('--no-host', dest='host', action='store_const', const=None, help='Disable a saved host reference on resume')
    p.add_argument('--host-cache-dir', help='Shared host-index cache directory (default XDG_CACHE_HOME or ~/.cache, under metahopper/host-index)')
    p.add_argument('--host-keep-orphans', action='store_true', help='Keep an unmapped mate as a single read when its partner aligns to the host; default removes the entire host-positive pair')
    p.add_argument('--resume', metavar='RUN_DIR', help='Continue a run; finished stages are reused')
    p.add_argument('--force-overwrite', action='store_true',
                   help='Rerun enabled stages, ignoring successful checkpoints and per-bin caches')
    p.add_argument('-t', '--threads', type=int, default=16); p.add_argument('--memory', type=int, default=64, help='GB')
    g = p.add_argument_group('read QC and retention')
    g.add_argument('--qc-min-length', type=int, default=50, help='Minimum passing read/merged-fragment length; quality thresholds are unchanged')
    g.add_argument('--no-merge-reads', action='store_true', help='Keep all passing pairs unmerged; passing orphans are still retained')
    g = p.add_argument_group('contigs and prefilter')
    g.add_argument('--min-contig-len', type=int, default=1000, help='Contig length filter (bp), preliminary and reassembled')
    g.add_argument('--prefilter', choices=['tiara', 'none'], default='tiara')
    g.add_argument('--rescue-coding-density', type=float, default=0.40,
                   help='Tiara unknown/organelle contigs are still searched if coding density is greater than this')
    g.add_argument('--rescue-eukarya', action='store_true', help='Also apply --rescue-coding-density to Tiara eukarya')
    g.add_argument('--prefilter-audit', type=float, default=0.02,
                   help='Fraction of removed contigs searched anyway (same DIAMOND run) to measure losses')
    g = p.add_argument_group('DIAMOND and taxonomy vote (7.4 algorithm)')
    g.add_argument('--max-orfs-per-contig', type=orf_limit, default=10, help="ORFs searched per contig, or 'all'")
    g.add_argument('--orf-selection', choices=['spaced', 'first'], default='spaced',
                   help='Which ORFs when a contig has more than the cap: evenly spaced along the contig, or the first N')
    g.add_argument('--bitscore-range', type=float, default=0.9)
    g.add_argument('--max-hits-per-orf', type=int, default=5)
    g.add_argument('--min-support', type=float, default=0.5)
    g.add_argument('--support-denominator', choices=['all', 'named'], default='all')
    g.add_argument('--exclude-kingdoms', default='Metazoa,Viridiplantae')
    g = p.add_argument_group('bins')
    g.add_argument('--ranks', type=lambda s: [x.strip() for x in s.split(',') if x.strip()],
                   default=list(tb.DEFAULT_BIN_RANKS), help='Comma list of partition ranks')
    g.add_argument('--min-bin-length', type=int, default=50000, help='Smaller bins cascade to the next called higher rank')
    g.add_argument('--min-bin-contigs', type=int, default=1)
    g = p.add_argument_group('reassembly')
    g.add_argument('--skip-reassembly', action='store_true')
    g.add_argument('--reassemble-rank', default='genus')
    g.add_argument('--reassemble-categories', default='Bacteria,Archaea')
    g.add_argument('--max-bin-mbp', type=float, default=20)
    g.add_argument('--target-coverage', type=float, default=200)
    g.add_argument('--reassembly-timeout-h', type=float, default=4)
    g.add_argument('--bounded-kmer-walk', action='append', default=[], metavar='BIN',
                   help='Experimental: end-seeded exact-k-mer recruitment for an explicit named bin (repeat for up to 3 bins <=5 Mbp); off by default')
    g.add_argument('--walk-rounds', type=int, choices=[1, 2], default=1, help='Bounded walk rounds; adds at most 25 percent of original pool bases and 10 Mbp per bin')
    g.add_argument('--walk-timeout', type=float, default=120, help='Shared bounded-walk time budget in seconds (maximum 1800)')
    g.add_argument('--mode', choices=['bold', 'normal', 'conservative'], default='bold')
    g.add_argument('--min-retained', type=float, default=0.95)
    g.add_argument('--max-length-inflation', type=float, default=1.25)
    g = p.add_argument_group('BinaRena and report')
    g.add_argument('--binarena-kmers', type=lambda s: [int(x) for x in s.split(',')], default=[4, 5, 6])
    g.add_argument('--binarena-methods', type=lambda s: [x.strip() for x in s.split(',')], default=['pca'])
    g.add_argument('--binarena-min-length', type=int, default=1000)
    g.add_argument('--binarena-max-contigs', type=int, default=20000)
    g.add_argument('--binarena-force', action='store_true')
    g.add_argument('--binarena-seed', type=int, default=42)
    g.add_argument('--binarena-include-excluded', action='store_true',
                   help='Also ordinate Tiara/kingdom-excluded contigs (they are always listed in the table)')
    g.add_argument('--inspect', choices=['endosymbionts', 'all', 'off'], default='endosymbionts',
                   help='7.4 coverage/junction inspection (needs bowtie2 + samtools; trees need --references)')
    g.add_argument('--references', type=Path, help='Reference-genome folder for inspection trees')
    g.add_argument('--report-max-points', type=int, default=25000)
    g.add_argument('--skip-report', action='store_true')
    g.add_argument('--skip-portable', action='store_true', help='Do not create the results-only ZIP after the report')
    g.add_argument('--skip-phyloflash', action='store_true')
    g.add_argument('--checkm', action='store_true', help='Run CheckM on final bins (off by default)')
    g = p.add_argument_group('per-bin annotation')
    g.add_argument('--annotate', choices=['bakta'], help='Annotate final bacterial bins; requires config.bakta_db')
    g.add_argument('--annotation-rank', default='genus', help='Annotate one rank to avoid duplicating nested bins')
    g.add_argument('--annotation-mode', choices=['meta', 'single'], default='meta', help='Bakta CDS prediction mode')
    g.add_argument('--annotation-translation-table', choices=[4, 11, 25], type=int, default=11,
                   help='Default code; recognized code-4 taxa and annotation_metadata can override it')
    g.add_argument('--annotation-timeout-h', type=float, default=6, help='Per-bin Bakta timeout; 0 disables it')
    g.add_argument('--pathways', choices=['pathwaygenie'], help='Run HMM pathway annotation before report generation')
    g.add_argument('--pathway-rank', default='genus', help='One rank for HMM pathway annotation (default genus)')
    g.add_argument('--pathway-jobs', type=int, default=3, help='Concurrent bins; shares the --threads worker budget')
    g = p.add_argument_group('additional genome bin versions')
    g.add_argument('--binning', nargs='+', choices=['none', 'metabat2', 'comebin', 'taxvamb'], default=[],
                   help='Generate candidate bins from retained prokaryotic contigs; off by default. Use none to disable on resume.')
    g.add_argument('--binning-device', choices=['cpu', 'cuda'], default='cpu', help='Device for neural binners')
    tokens = list(sys.argv[1:] if argv is None else argv)
    args = p.parse_args(tokens)
    try:
        if args.resume:
            saved = json.loads((Path(args.resume) / 'run.json').read_text())['arguments']
            prev = dict(vars(p.parse_args([])), **saved)
            for retired in ('ai_summary', 'ai_summary_config', 'ai_summary_rank'):
                prev.pop(retired, None)
            prev.pop('portable_max_mb', None)  # Discard the retired archive limit from older runs.
            # Force applies only to this invocation, and explicit CLI choices can
            # add optional stages or adjust resources on a resumed run.
            prev['force_overwrite'] = False
            explicit = set()
            for token in tokens:
                action = p._option_string_actions.get(token.split('=', 1)[0])
                if action is None and token.startswith('-') and not token.startswith('--') and len(token) > 2:
                    action = p._option_string_actions.get(token[:2])
                if action: explicit.add(action.dest)
            prev.update({key: getattr(args, key) for key in explicit})
            prev.update(resume=str(Path(args.resume).resolve()), out=str(Path(args.resume).resolve()))
            args = argparse.Namespace(**prev)
        elif not (args.read1 and args.out and args.config):
            p.error('-1, -o and -c are required unless using --resume RUN_DIR')
        if 'none' in args.binning:
            if len(args.binning) != 1: p.error('--binning none cannot be combined with a method')
            args.binning = []
        args.binning = list(dict.fromkeys(args.binning))
        if args.assembly_graph and not args.assembly:
            p.error('--assembly-graph requires --assembly with its matching FASTA')
        if args.bounded_kmer_walk and args.skip_reassembly:
            p.error('--bounded-kmer-walk requires reassembly')
        if args.bounded_kmer_walk and not 0 < args.walk_timeout <= 1800:
            p.error('--walk-timeout must be within (0, 1800] seconds')
        if args.bounded_kmer_walk and (not .95 <= args.min_retained <= 1 or not 1 <= args.max_length_inflation <= 1.25):
            p.error('Bounded walking requires --min-retained >=0.95 and --max-length-inflation <=1.25')
        return args
    except (ValueError, RuntimeError, OSError, ImportError) as e:
        p.exit(1, 'ERROR: ' + str(e) + '\n')


def cli(argv=None):
    try:
        return main(parse_args(argv))
    except (ValueError, RuntimeError, OSError, ImportError) as e:
        raise SystemExit('ERROR: ' + str(e)) from None


if __name__ == '__main__':
    cli()


