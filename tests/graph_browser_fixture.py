from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))

"""Small synthetic assembly/report for graph and scatter interaction regressions."""
import argparse
from pathlib import Path

from helper_script.metahopper_report import RunLayout, build_report


def fixture(root):
    root = Path(root)

    def write(name, text):
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    records = [(f'MH_original_Test_{i}', f'seg_{i}', 'ACGT' * (250 * i)) for i in range(1, 5)]
    fasta = ''.join(f'>{cid}\n{seq}\n' for cid, _, seq in records)
    write('final/assembly/consolidated_contigs.fasta', fasta)
    write('assembly/preliminary_contigs.fasta', ''.join(f'>{sid}\n{seq}\n' for _, sid, seq in records))
    write('final/bins/phylum/Test.fasta', fasta)
    write('final/bins/phylum/bin_membership.tsv', 'contig\tbin\n' + ''.join(f'{cid}\tTest\n' for cid, _, _ in records))
    write('final/assembly/contig_provenance.tsv',
          'final_contig\tsource_type\tsource_rank\tsource_bin\tsource_record\n' +
          ''.join(f'{cid}\toriginal\tphylum\tTest\t{sid}\n' for cid, sid, _ in records))
    write('final/classification/contig_classification.tsv', 'contig\tlength_bp\tmean_depth\n' +
          ''.join(f'{cid}\t{len(seq)}\t{i * 10}\n' for i, (cid, _, seq) in enumerate(records)))
    write('final/binarena/binarena_input.tsv', 'ID\tlength\tGC\tcoverage\t4PC1\t4PC2\tbin\tcoding_density\ttriage\tretained\n' +
          ''.join(f'{cid}\t{len(seq)}\t50\t{i * 10}\t{i}\t{i*i}\tTest\t{i/10}\tsearch\ttrue\n' for i, (cid, _, seq) in enumerate(records)))
    write('assembly/preliminary_graph.gfa', 'H\tVN:Z:1.0\n' +
          ''.join(f'S\t{sid}\t{seq}' + ('\tdp:f:50' if sid == 'seg_2' else '') + '\n' for _, sid, seq in records) +
          'S\tcontext\t' + 'G' * 500 + '\n' +
          'L\tseg_1\t+\tseg_2\t+\t0M\nL\tseg_2\t+\tseg_3\t+\t0M\nL\tseg_3\t+\tseg_4\t+\t0M\nL\tseg_4\t+\tcontext\t+\t0M\n')
    args = argparse.Namespace(min_length=0, max_points=25000, include_uncoordinated=False,
                              no_fasta_stats=False, title=None, graph=[], graph_max_nodes=4000000)
    return write('metahopper_report.html', build_report(RunLayout(root, 'final'), args))


if __name__ == '__main__':
    import sys
    print(fixture(Path(sys.argv[1])))
