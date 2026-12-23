"""tools/check_vcf_lossless.py: a row is placed in any run holding its point."""
from pathlib import Path
import random
import subprocess
import sys

CHECKER = Path(__file__).resolve().parents[1] / 'tools' / 'check_vcf_lossless.py'
SV = ('GT:TYPE:SIZE:EXTENDGRAPHCIGAR:ASSEMBLYCONTIG:QUERYCOORD:TEMPLATEOFFSET:'
      'LIFTCATEGORY:ALLELENAME:LABEL_H')
SNPF = 'GT:TYPE:SIZE:BASE:ASSEMBLYCONTIG:QUERYCOORD:ALLELENAME:LABEL_H'


def fasta(path, name, sequence):
    path.write_text(f'>{name}\n{sequence}\n')
    Path(str(path) + '.fai').write_text(
        f'{name}\t{len(sequence)}\t{len(name) + 2}\t{len(sequence)}\t{len(sequence) + 1}\n')


def mapping(number, query, reference, category):
    return (f'##pseudoLinearMapping=<ID="{number}",Sample="s1",Query="{query}",'
            f'Reference="{reference}",Category="{category}",Path="pri">\n')


def test_every_deletion_at_one_point_is_placed(tmp_path):
    # Assembly: 10 bp head, ref[0:100], ref[2000:2100] with one SNP, 10 bp
    # tail. The nine reference spans between the two PRIMARY pieces are
    # deleted at one assembly point, each its own run (not adjacent on the
    # reference), as at an orientation switch in NA19239_h2.
    rng = random.Random(5)
    ref = ''.join(rng.choice('ACGT') for _ in range(3000))
    alt = next(base for base in 'ACGT' if base != ref[2050])
    hap = ref[:100] + ref[2000:2050] + alt + ref[2051:2100]
    head, tail = 'A' * 10, 'C' * 10
    fasta(tmp_path / 'c.fa', 'c', ref)
    fasta(tmp_path / 's1.fa', 'qs1', head + hap + tail)
    point = len(head) + 100
    deletions = [(200 + 200 * index, 300 + 200 * index) for index in range(9)]
    header = (
        '##fileformat=VCFv4.2\n##contig=<ID=c,length=3000>\n'
        '##pseudoLinearMappingCoordinateSystem=0-based-half-open\n'
        + mapping(0, 'qs1:0-10+', '.', 'UNMAPPED')
        + mapping(1, f'qs1:10-{point}+', 'c:0-100+', 'PRIMARY')
        + ''.join(mapping(2 + index, f'qs1:{point}-{point}+', f'c:{start}-{end}+', 'DELETION')
                  for index, (start, end) in enumerate(deletions))
        + mapping(11, f'qs1:{point}-{point + 100}+', 'c:2000-2100+', 'PRIMARY')
        + mapping(12, f'qs1:{point + 100}-{point + 110}+', '.', 'UNMAPPED')
        + '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n'
    )
    rows = [
        f'c\t{start}\tDEL_c_{start}\t{ref[start - 1]}\t<DEL>\t.\tPASS\t'
        f'SVTYPE=DEL;END={end};SVLEN=-{end - start};SEQ=.;EXTENDGRAPHCIGAR=>{end - start}D\t'
        f'{SV}\t1:DEL:{end - start}:>{end - start}D:qs1:{point}+:0:.:.:.\n'
        for start, end in deletions
    ]
    rows.append(f'c\t2051\tSNP_c_2051_{alt}\t{ref[2050]}\t{alt}\t.\tPASS\tNSUP=1\t{SNPF}\t'
                f'1:SNP:1:{alt}:qs1:{point + 50}+:.:.\n')
    (tmp_path / 's1.vcf').write_text(header + ''.join(rows))
    result = subprocess.run(
        [sys.executable, str(CHECKER), '-v', str(tmp_path / 's1.vcf'),
         '-r', str(tmp_path / 'c.fa'), '-q', str(tmp_path / 's1.fa'),
         '-o', str(tmp_path / 'report.tsv')],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert 'lossless\tyes' in result.stdout, result.stdout
    assert 'unassigned_sv_observations' not in result.stdout, result.stdout
