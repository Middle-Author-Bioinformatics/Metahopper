#!/usr/bin/env python3
"""Explain retained original and accepted reassembled contigs in a saved run."""
from __future__ import annotations
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import shlex
import subprocess
import sys
HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

def provenance(argv):
    from helper_script.metahopper_graph import fasta, table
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


if __name__ == '__main__':
    try: raise SystemExit(provenance(sys.argv[1:]))
    except (OSError, ValueError) as exc: raise SystemExit('ERROR: ' + str(exc))
