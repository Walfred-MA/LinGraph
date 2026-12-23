"""tools/merge_grvcfs.py and tools/convert_merged_grvcf.py: merged grVCFs split
back into individual grVCFs that rebuild every sample's assembly exactly."""
import gzip
from pathlib import Path
import random
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
TOOLS, CHECKER = ROOT / 'tools', ROOT / 'tools' / 'check_vcf_lossless.py'
SV = ('GT:TYPE:SIZE:EXTENDGRAPHCIGAR:ASSEMBLYCONTIG:QUERYCOORD:TEMPLATEOFFSET:'
      'LIFTCATEGORY:ALLELENAME:LABEL_H')
SNPF = 'GT:TYPE:SIZE:BASE:ASSEMBLYCONTIG:QUERYCOORD:ALLELENAME:LABEL_H'
HEAD, TAIL = 'A' * 10, 'C' * 10


def revcomp(text):
    return text[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def fasta(path, name, sequence):
    path.write_text(f'>{name}\n{sequence}\n')
    Path(str(path) + '.fai').write_text(
        f'{name}\t{len(sequence)}\t{len(name) + 2}\t{len(sequence)}\t{len(sequence) + 1}\n')


def write_sample(out, sample, ref, hap, rows, reverse=False):
    """Assembly HEAD + haplotype (reverse-complemented on '-') + TAIL, and its grVCF."""
    contig, q0 = 'q' + sample, len(HEAD)
    fasta(out / f'{sample}.fa', contig, HEAD + (revcomp(hap) if reverse else hap) + TAIL)
    (out / f'{sample}.vcf').write_text(
        f'##fileformat=VCFv4.2\n##contig=<ID=c,length={len(ref)}>\n'
        f'##referenceCoverage=<Sample="{sample}",Chrom="c",Start=0,End={len(ref)}>\n'
        '##pseudoLinearMappingCoordinateSystem=0-based-half-open\n'
        f'##pseudoLinearMapping=<ID="0",Sample="{sample}",Query="{contig}:0-{q0}+",'
        'Reference=".",Category="UNMAPPED",Path="pri">\n'
        f'##pseudoLinearMapping=<ID="1",Sample="{sample}",Query="{contig}:{q0}-{q0 + len(hap)}+",'
        f'Reference="c:0-{len(ref)}{"-" if reverse else "+"}",Category="PRIMARY",Path="pri">\n'
        f'##pseudoLinearMapping=<ID="2",Sample="{sample}",'
        f'Query="{contig}:{q0 + len(hap)}-{q0 + len(hap) + len(TAIL)}+",'
        'Reference=".",Category="UNMAPPED",Path="pri">\n'
        f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n' + ''.join(rows))


def deletion_cohort(out):
    """Deletions of 40-75 bp at staggered starts, and one sample's SNP."""
    rng = random.Random(7)
    ref = ''.join(rng.choice('ACGT') for _ in range(3000))
    for sample, start, size in (('s1', 1000, 60), ('s2', 1000, 70), ('s3', 995, 70),
                                ('s4', 1002, 75), ('s5', 2000, 40), ('s6', 2003, 52)):
        hap = ref[:start] + ref[start + size:]
        rows = [f'c\t{start}\tDEL_c_{start}_{sample}\t{ref[start - 1]}\t<DEL>\t.\tPASS\t'
                f'SVTYPE=DEL;END={start + size};SVLEN=-{size};SEQ=.;EXTENDGRAPHCIGAR=>{size}D\t{SV}\t'
                f'1:DEL:{size}:>{size}D:q{sample}:{len(HEAD) + start}+:0:.:.:.\n']
        if sample == 's1':
            alt = 'A' if ref[2500] != 'A' else 'C'
            hap = hap[:2500 - size] + alt + hap[2500 - size + 1:]
            rows.append(f'c\t2501\tSNP_c_2501_{alt}\t{ref[2500]}\t{alt}\t.\tPASS\tNSUP=1\t{SNPF}\t'
                        f'1:SNP:1:{alt}:q{sample}:{len(HEAD) + 2500 - size}+:.:.\n')
        write_sample(out, sample, ref, hap, rows)
    fasta(out / 'c.fa', 'c', ref)
    return ref


def insertion_cohort(out):
    """A shared insertion with internal SNPs, deletion and insertion, members
    a few bases off its breakpoint, one on the reverse strand, and SNPs."""
    rng = random.Random(3)
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))  # noqa: E731
    ref, template = seq(5000), seq(400)

    def mutate(text, at):
        return text[:at] + next(b for b in 'ACGT' if b != text[at]) + text[at + 1:]
    variants = {
        's1': (1500, template), 's2': (1500, mutate(mutate(template, 50), 300)),
        's3': (1503, template[:100] + template[130:]),
        's4': (1498, template[:200] + seq(25) + template[200:]),
        's5': (1500, mutate(template[:100] + template[130:], 250)),
        's6': (3000, seq(80)), 's7': (1501, mutate(template, 10)),
    }
    for sample, (pos, ins) in variants.items():
        reverse = sample == 's7'
        hap = ref[:pos] + ins + ref[pos:]
        q0 = len(HEAD)
        if reverse:
            coord = f'{q0 + len(hap) - pos - len(ins)}-{q0 + len(hap) - pos}-'
        else:
            coord = f'{q0 + pos}-{q0 + pos + len(ins)}+'
        rows = [f'c\t{pos}\tINS_c_{pos}_{sample}\t{ref[pos - 1]}\t<INS>\t.\tPASS\t'
                f'SVTYPE=INS;END={pos};SVLEN={len(ins)};MAXSIZE={len(ins)};SEQ={ins};'
                f'EXTENDGRAPHCIGAR=>{len(ins)}I\t{SV}\t'
                f'1:INS:{len(ins)}:>{len(ins)}I:q{sample}:{coord}:0:.:.:.\n']
        if sample in ('s2', 's4', 's7'):
            alt = next(b for b in 'ACGT' if b != ref[4000])
            at = 4000 + len(ins)
            hap = hap[:at] + alt + hap[at + 1:]
            point = f'{q0 + len(hap) - at}-' if reverse else f'{q0 + at}+'
            rows.append(f'c\t4001\tSNP_c_4001_{alt}\t{ref[4000]}\t{alt}\t.\tPASS\tNSUP=1\t{SNPF}\t'
                        f'1:SNP:1:{alt}:q{sample}:{point}:.:.\n')
        write_sample(out, sample, ref, hap, rows, reverse)
    fasta(out / 'c.fa', 'c', ref)
    return ref


def substitution_cohort(out):
    """Deletions sharing a row with substitutions (DEL + INS from one record)
    as at HBA: s4 deletes from 33 bp after the row's start (its own insertion
    then lies inside the row's deleted interval once the deletion moves; s9
    is the same on the reverse strand), s5/s6 carry one insertion at the
    row's start with deletions ending 8 and 18 bp apart, and s7/s8 carry
    similar insertions 300 bp apart whose deletions overlap."""
    rng = random.Random(11)
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))  # noqa: E731
    ref = seq(6000)
    ins40, ins50, ins60 = seq(40), seq(50), seq(60)
    ins60b = ins60[:30] + ('A' if ins60[30] != 'A' else 'C') + ins60[31:]
    cases = [('s1', 1000, 600, None, False), ('s2', 1000, 600, None, False),
             ('s3', 1000, 600, None, False), ('s4', 1033, 649, ins40, False),
             ('s5', 1000, 690, ins50, False), ('s6', 1000, 700, ins50, False),
             ('s7', 3000, 1500, ins60, False), ('s8', 3300, 1300, ins60b, False),
             ('s9', 1033, 649, ins40, True)]
    for sample, start, size, ins, reverse in cases:
        hap = ref[:start] + (ins or '') + ref[start + size:]
        q0, n = len(HEAD), len(hap)
        if ins is None:
            point = f'{q0 + n - start}-' if reverse else f'{q0 + start}+'
            row = (f'c\t{start}\tDEL_c_{start}_{sample}\t{ref[start - 1]}\t<DEL>\t.\tPASS\t'
                   f'SVTYPE=DEL;END={start + size};SVLEN=-{size};SEQ=.;EXTENDGRAPHCIGAR=>{size}D\t'
                   f'{SV}\t1:DEL:{size}:>{size}D:q{sample}:{point}:0:.:.:.\n')
        else:
            coord = (f'{q0 + n - start - len(ins)}-{q0 + n - start}-' if reverse
                     else f'{q0 + start}-{q0 + start + len(ins)}+')
            row = (f'c\t{start}\tSUB_c_{start}_{sample}\t{ref[start - 1]}\t<SUB>\t.\tPASS\t'
                   f'SVTYPE=SUB;END={start + size};SVLEN=-{size - len(ins)};SEQ={ins};'
                   f'EXTENDGRAPHCIGAR=>{size}D{len(ins)}I\t{SV}\t'
                   f'1:SUB:{size}:>{size}D{len(ins)}I:q{sample}:{coord}:0:.:.:.\n')
        write_sample(out, sample, ref, hap, [row], reverse)
        if reverse:
            # Mapped as real reverse runs are: the query strand is '-'
            # (--exact looks up coverage by the calls' QUERYCOORD strand).
            vcf = out / f'{sample}.vcf'
            vcf.write_text(vcf.read_text().replace(
                f'Query="q{sample}:{q0}-{q0 + n}+",Reference="c:0-{len(ref)}-"',
                f'Query="q{sample}:{q0}-{q0 + n}-",Reference="c:0-{len(ref)}+"'))
    fasta(out / 'c.fa', 'c', ref)
    return ref


def run(*command):
    result = subprocess.run([sys.executable, *map(str, command)], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    return result


def merge(inputs, out, exact=False):
    extra = ['--exact', inputs / 'queries.txt', '--reference-fasta', inputs / 'c.fa'] if exact else []
    run(TOOLS / 'merge_grvcfs.py', '-i', *sorted(inputs.glob('s*.vcf')), '-O', out, *extra)
    return [out / f'cohort.{kind}.vcf' for kind in ('sv', 'indel', 'snp')]


def lossless(vcf, inputs, tmp):
    sample = vcf.stem
    report = run(CHECKER, '-v', vcf, '-r', inputs / 'c.fa', '-q', inputs / f'{sample}.fa',
                 '-o', tmp / f'{sample}.{vcf.parent.name}.report')
    return 'lossless\tyes' in report.stdout


@pytest.fixture(params=['deletions', 'insertions'])
def cohort(request, tmp_path):
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    (deletion_cohort if request.param == 'deletions' else insertion_cohort)(inputs)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    assert all(lossless(vcf, inputs, tmp_path) for vcf in inputs.glob('s*.vcf'))
    return inputs


@pytest.mark.parametrize('exact', [False, True], ids=['cigar', 'exact'])
def test_split_rebuilds_every_sample_losslessly(cohort, tmp_path, exact):
    merged = merge(cohort, tmp_path / 'merged', exact)
    version = [line for line in merged[0].read_text().splitlines()
               if line.startswith('##graphvcfmergeVersion=')]
    assert version == [f'##graphvcfmergeVersion={"exact" if exact else "cigar"}']
    with gzip.open(tmp_path / 'merged' / 'cohort.samples.headers.gz', 'rt') as handle:
        headers = handle.read()
    assert '##pseudoLinearMapping=' in headers and '##referenceCoverage=' in headers
    split = tmp_path / 'split'
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *merged, '-r', cohort / 'c.fa', '-o', split)
    vcfs = sorted(split.glob('s*.vcf'))
    assert [vcf.stem for vcf in vcfs] == sorted(path.stem for path in cohort.glob('s*.vcf'))
    assert all(lossless(vcf, cohort, tmp_path) for vcf in vcfs)
    assert (split / 'vcfs.list').read_text().count('\n') == len(vcfs)


def calls(vcf):
    return [line.split('\t')[:2] + [line.split('\t')[7].split(';')[2]]
            for line in vcf.read_text().splitlines() if not line.startswith('#')]


def test_exact_pieces_join_back_into_one_call(tmp_path):
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    deletion_cohort(inputs)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    merged = merge(inputs, tmp_path / 'merged', exact=True)
    assert '_F1\t' in merged[1].read_text()      # s3: the row plus flank pieces
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *merged, '-r', inputs / 'c.fa',
        '-o', tmp_path / 'split')
    assert calls(tmp_path / 'split' / 's3.vcf') == [['c', '995', 'SVLEN=-70']]
    assert calls(tmp_path / 'split' / 's6.vcf') == [['c', '2003', 'SVLEN=-52']]  # its SNP joined


def test_no_realignment_no_shift_keeps_shifted_members_on_their_own_rows(tmp_path):
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    deletion_cohort(inputs)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    run(TOOLS / 'merge_grvcfs.py', '-i', *sorted(inputs.glob('s*.vcf')), '-O', tmp_path / 'merged',
        '--exact', inputs / 'queries.txt', '--reference-fasta', inputs / 'c.fa', '--no-realignment',
        '--no-shift')
    merged = [tmp_path / 'merged' / f'cohort.{kind}.vcf' for kind in ('sv', 'indel', 'snp')]
    assert '_F1\t' not in merged[0].read_text() + merged[1].read_text()
    # No member is moved onto another's breakpoint: one row per deletion,
    # e.g. s3's 70 bp deletion 5 bp left of s2's.
    assert [call[:2] for call in calls(merged[0])] == [
        ['c', '995'], ['c', '1000'], ['c', '1000'], ['c', '1002'], ['c', '2000'], ['c', '2003']]
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *merged, '-r', inputs / 'c.fa',
        '-o', tmp_path / 'split')
    assert calls(tmp_path / 'split' / 's3.vcf') == [['c', '995', 'SVLEN=-70']]
    assert all(lossless(vcf, inputs, tmp_path) for vcf in sorted((tmp_path / 'split').glob('s*.vcf')))
    result = subprocess.run([sys.executable, TOOLS / 'merge_grvcfs.py', '-i', *sorted(inputs.glob('s*.vcf')),
                             '-O', tmp_path / 'cigar', '--no-realignment'], capture_output=True, text=True)
    assert result.returncode and '--no-realignment applies to --exact only' in result.stderr
    result = subprocess.run([sys.executable, TOOLS / 'merge_grvcfs.py', '-i', *sorted(inputs.glob('s*.vcf')),
                             '-O', tmp_path / 'cigar', '--no-shift'], capture_output=True, text=True)
    assert result.returncode and '--no-shift applies to --exact only' in result.stderr


def test_no_realignment_still_shifts_small_breakpoint_moves(tmp_path):
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    deletion_cohort(inputs)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    run(TOOLS / 'merge_grvcfs.py', '-i', *sorted(inputs.glob('s*.vcf')), '-O', tmp_path / 'merged',
        '--exact', inputs / 'queries.txt', '--reference-fasta', inputs / 'c.fa', '--no-realignment')
    merged = [tmp_path / 'merged' / f'cohort.{kind}.vcf' for kind in ('sv', 'indel', 'snp')]
    # The forced shift moves s3's 70 bp deletion (5 bp left of s2's) onto
    # s2's row; the shift comes back as flank pieces.
    assert '_F1\t' in merged[0].read_text() + merged[1].read_text()
    assert ['c', '995'] not in [call[:2] for call in calls(merged[0])]
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *merged, '-r', inputs / 'c.fa',
        '-o', tmp_path / 'split')
    assert calls(tmp_path / 'split' / 's3.vcf') == [['c', '995', 'SVLEN=-70']]
    assert all(lossless(vcf, inputs, tmp_path) for vcf in sorted((tmp_path / 'split').glob('s*.vcf')))


def test_deletion_far_from_its_row_is_the_row_plus_new_svs(tmp_path):
    """DEL2 (1033-1682) and DEL3 (1030-1690) next to DEL1 (1000-1600, three
    samples): one row with DEL1 for all five; the kept bases are a nested
    insertion and the extra bases new deletions (no 50 bp cap for
    deletions). The new deletions 1600-1682 and 1600-1690 are merged again:
    one row, DEL3's extra 8 bp a new deletion of the next round."""
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    rng = random.Random(11)
    ref = ''.join(rng.choice('ACGT') for _ in range(3000))
    for sample, start, size in (('s1', 1000, 600), ('s2', 1000, 600), ('s3', 1000, 600),
                                ('s4', 1033, 649), ('s5', 1030, 660)):
        rows = [f'c\t{start}\tDEL_c_{start}_{sample}\t{ref[start - 1]}\t<DEL>\t.\tPASS\t'
                f'SVTYPE=DEL;END={start + size};SVLEN=-{size};SEQ=.;EXTENDGRAPHCIGAR=>{size}D\t{SV}\t'
                f'1:DEL:{size}:>{size}D:q{sample}:{len(HEAD) + start}+:0:.:.:.\n']
        write_sample(inputs, sample, ref, ref[:start] + ref[start + size:], rows)
    fasta(inputs / 'c.fa', 'c', ref)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    merged = merge(inputs, tmp_path / 'merged', exact=True)
    rows = [line.split('\t') for vcf in merged[:2] for line in vcf.read_text().splitlines()
            if line and not line.startswith('#')]
    assert [(row[0], row[1], row[4], row[7].split(';')[2]) for row in rows] == [
        ('c', '1000', '<DEL>', 'NSUP=5'), ('c', '1600', '<DEL>', 'NSUP=2'),
        ('D_c_1000_s1', '1', '<INS>', 'NSUP=2'), ('c', '1682', '<DEL>', 'NSUP=1'),
        ('I_D_c_1000_s1_1_33', '31', '<DEL>', 'NSUP=1')]
    assert 'SVLEN=-82' in rows[1][7] and 'SVLEN=33' in rows[2][7] and 'SVLEN=-8' in rows[3][7]
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *merged, '-r', inputs / 'c.fa',
        '-o', tmp_path / 'split')
    assert all(lossless(vcf, inputs, tmp_path) for vcf in sorted((tmp_path / 'split').glob('s*.vcf')))


def test_separated_members_merge_again_as_a_new_group(tmp_path):
    """s3's 300 bp and s4's 302 bp insertions (s3's plus 2 bp) at 1800 are
    linked with the 400 bp row at 1500 but 300 bp from it: they cannot move
    there. Instead of one separated _S row each, they are merged again in
    size order: s4's is a new group of its own, named after itself, and s3's
    joins it as its allele plus a 2 bp nested insertion."""
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    rng = random.Random(5)
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))  # noqa: E731
    ref, template = seq(4000), seq(400)
    small = template[:300]
    for sample, pos, ins in (('s1', 1500, template), ('s2', 1500, template),
                             ('s3', 1800, small), ('s4', 1800, small[:200] + 'GA' + small[200:])):
        q0 = len(HEAD)
        rows = [f'c\t{pos}\tINS_c_{pos}_{sample}\t{ref[pos - 1]}\t<INS>\t.\tPASS\t'
                f'SVTYPE=INS;END={pos};SVLEN={len(ins)};MAXSIZE={len(ins)};SEQ={ins};'
                f'EXTENDGRAPHCIGAR=>{len(ins)}I\t{SV}\t'
                f'1:INS:{len(ins)}:>{len(ins)}I:q{sample}:{q0 + pos}-{q0 + pos + len(ins)}+:0:.:.:.\n']
        write_sample(inputs, sample, ref, ref[:pos] + ins + ref[pos:], rows)
    fasta(inputs / 'c.fa', 'c', ref)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    samples = sorted(inputs.glob('s*.vcf'))
    merged = merge(inputs, tmp_path / 'merged', exact=True)
    rows = [line.split('\t') for vcf in merged[:2] for line in vcf.read_text().splitlines()
            if line and not line.startswith('#')]
    assert [(row[0], row[1], row[2], row[7].split(';')[2]) for row in rows] == [
        ('c', '1500', 'I_c_1500_s2', 'NSUP=2'), ('c', '1800', 'I_c_1800_s4', 'NSUP=2'),
        ('I_c_1800_s4', '201', 'D_I_c_1800_s4_201_2', 'NSUP=1')]
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *merged, '-r', inputs / 'c.fa',
        '-o', tmp_path / 'split')
    assert all(lossless(vcf, inputs, tmp_path) for vcf in sorted((tmp_path / 'split').glob('s*.vcf')))
    run(TOOLS / 'check_merge_lossless.py', '-v', *merged, '-s', *samples, '-r', inputs / 'c.fa',
        '-q', inputs / 'queries.txt', '-o', tmp_path / 'check')
    summary = next((tmp_path / 'check').glob('*summary*')).read_text().splitlines()
    header = summary[0].split('\t')
    verdicts = [dict(zip(header, line.split('\t'))) for line in summary[1:]]
    assert [(v['lossless'], v['unified']) for v in verdicts] == [('yes', 'yes')] * len(samples)


def test_substitution_halves_merge_separately(tmp_path):
    """A substitution's DEL and INS are judged separately: the DEL joins the
    deletion row as the row plus new SVs although its own insertion sits
    next to it, and the INS links with other insertions by the interval its
    deletion replaces. Split back and checked straight from the merged rows,
    every sample is exact."""
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    substitution_cohort(inputs)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    samples = sorted(inputs.glob('s*.vcf'))
    assert all(lossless(vcf, inputs, tmp_path) for vcf in samples)
    merged = merge(inputs, tmp_path / 'merged', exact=True)
    rows = {line.split('\t')[2]: line.split('\t') for vcf in merged[:2]
            for line in vcf.read_text().splitlines() if line and not line.startswith('#')}
    row = rows['D_c_1000_s1']
    assert 'NSUP=7' in row[7]                       # s1-s6 and s9 on the deletion row
    assert 'NSUP=2' in rows['I_c_SUB_c_1000_s6_INS'][7]   # s5 and s6's identical insertion
    # s7's and s8's insertions (points 300 bp apart) were linked through their
    # deletions' intervals: s8's cannot move 300 bp onto s7's, so it is a new
    # group of its own, named after itself (no separated _S row).
    assert 'I_c_SUB_c_3300_s8_INS' in rows
    assert not any('_S' in row_id.rsplit('_', 1)[-1][:2] for row_id in rows)
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *merged, '-r', inputs / 'c.fa',
        '-o', tmp_path / 'split')
    assert all(lossless(vcf, inputs, tmp_path) for vcf in sorted((tmp_path / 'split').glob('s*.vcf')))
    run(TOOLS / 'check_merge_lossless.py', '-v', *merged, '-s', *samples, '-r', inputs / 'c.fa',
        '-q', inputs / 'queries.txt', '-o', tmp_path / 'check')
    summary = next((tmp_path / 'check').glob('*summary*')).read_text().splitlines()
    header = summary[0].split('\t')
    verdicts = [dict(zip(header, line.split('\t'))) for line in summary[1:]]
    assert [(v['lossless'], v['unified']) for v in verdicts] == [('yes', 'yes')] * len(samples)


def test_to_cigar_matches_a_direct_merge_up_to_placement(tmp_path):
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    insertion_cohort(inputs)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    exact = merge(inputs, tmp_path / 'exact', exact=True)
    direct = merge(inputs, tmp_path / 'direct')
    run(TOOLS / 'convert_merged_grvcf.py', 'to-cigar', '-v', *exact, '-r', inputs / 'c.fa',
        '-O', tmp_path / 'converted')
    converted = [tmp_path / 'converted' / path.name for path in direct]
    assert '##graphvcfmergeVersion=cigar' in converted[0].read_text()
    for mine, theirs in zip(converted, direct):
        ids = lambda path: [line.split('\t')[2] for line in path.read_text().splitlines()  # noqa: E731
                            if not line.startswith('#')]
        assert ids(mine) == ids(theirs)
    assert not (tmp_path / 'converted' / 'tmp').exists()
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *converted, '-r', inputs / 'c.fa',
        '-o', tmp_path / 'split')
    assert all(lossless(vcf, inputs, tmp_path) for vcf in sorted((tmp_path / 'split').glob('s*.vcf')))


@pytest.mark.parametrize('realignment', [True, False], ids=['realign', 'no-realign'])
def test_to_exact_matches_a_direct_exact_merge(cohort, tmp_path, realignment):
    flags = [] if realignment else ['--no-realignment']
    direct = tmp_path / 'direct'
    run(TOOLS / 'merge_grvcfs.py', '-i', *sorted(cohort.glob('s*.vcf')), '-O', direct,
        '--exact', cohort / 'queries.txt', '--reference-fasta', cohort / 'c.fa', *flags)
    cigar = merge(cohort, tmp_path / 'cigar')
    run(TOOLS / 'convert_merged_grvcf.py', 'to-exact', '-v', *cigar, '-r', cohort / 'c.fa',
        '-q', cohort / 'queries.txt', '-O', tmp_path / 'converted', *flags)
    converted = [tmp_path / 'converted' / path.name for path in cigar]
    assert '##graphvcfmergeVersion=exact' in converted[0].read_text()
    for mine, theirs in zip(converted, [direct / path.name for path in cigar]):
        rows = lambda path: [line.split('\t')[:2] for line in path.read_text().splitlines()  # noqa: E731
                             if not line.startswith('#')]
        assert rows(mine) == rows(theirs)
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *converted, '-r', cohort / 'c.fa',
        '-o', tmp_path / 'split')
    assert all(lossless(vcf, cohort, tmp_path) for vcf in sorted((tmp_path / 'split').glob('s*.vcf')))


def test_split_without_sidecar_warns_and_needs_a_version(tmp_path):
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    deletion_cohort(inputs)
    merged = merge(inputs, tmp_path / 'merged')
    (tmp_path / 'merged' / 'cohort.samples.headers.gz').unlink()
    for path in merged:            # a merge from before the version line existed
        path.write_text(''.join(line for line in path.read_text().splitlines(keepends=True)
                                if not line.startswith('##graphvcfmergeVersion=')))
    command = [sys.executable, TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *merged,
               '-r', inputs / 'c.fa', '-o', tmp_path / 'split']
    refused = subprocess.run(command, capture_output=True, text=True)
    assert refused.returncode == 1 and '--input-version' in refused.stderr
    result = run(*command[1:], '--input-version', 'cigar')
    assert 'cohort.samples.headers.gz' in result.stderr and 'warning' in result.stderr
    text = (tmp_path / 'split' / 's3.vcf').read_text()
    assert '##referenceCoverage' not in text and '\tD_c_995_s3\t' not in text
    assert calls(tmp_path / 'split' / 's3.vcf') == [['c', '995', 'SVLEN=-70']]


def test_chain_placed_insertions_group_only_with_each_other(tmp_path):
    """Insertions with PACLASS=consecutivedup (chain-placed) never share a
    row with other insertions, however alike: the 400 bp insertion at 1500
    gives one row per class (s5's two mismatches stay on the chain row), the
    identical 80 bp insertions at 3000 give two rows, and the separated
    members at 1800 (300 bp and the same plus 2 bp, as in
    test_separated_members_merge_again_as_a_new_group) stay apart instead of
    one joining the other. Every sample is still rebuilt exactly."""
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    rng = random.Random(5)
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))  # noqa: E731
    ref, template, short = seq(4000), seq(400), seq(80)
    small = template[:300]

    def mutate(text, at):
        return text[:at] + next(b for b in 'ACGT' if b != text[at]) + text[at + 1:]
    chain = {'s3', 's4', 's5', 's7', 's9'}
    for sample, pos, ins in (
            ('s1', 1500, template), ('s2', 1500, template),
            ('s3', 1500, template), ('s4', 1500, template),
            ('s5', 1500, mutate(mutate(template, 50), 300)),
            ('s6', 3000, short), ('s7', 3000, short),
            ('s8', 1800, small), ('s9', 1800, small[:200] + 'GA' + small[200:])):
        q0 = len(HEAD)
        rows = [f'c\t{pos}\tINS_c_{pos}_{sample}\t{ref[pos - 1]}\t<INS>\t.\tPASS\t'
                f'SVTYPE=INS;END={pos};SVLEN={len(ins)};MAXSIZE={len(ins)};SEQ={ins};'
                + ('PACLASS=consecutivedup;' if sample in chain else '')
                + f'EXTENDGRAPHCIGAR=>{len(ins)}I\t{SV}\t'
                f'1:INS:{len(ins)}:>{len(ins)}I:q{sample}:{q0 + pos}-{q0 + pos + len(ins)}+:0:.:.:.\n']
        write_sample(inputs, sample, ref, ref[:pos] + ins + ref[pos:], rows)
    fasta(inputs / 'c.fa', 'c', ref)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    samples = sorted(inputs.glob('s*.vcf'))
    merged = merge(inputs, tmp_path / 'merged', exact=True)
    header = next(line for line in merged[0].read_text().splitlines() if line.startswith('#CHROM'))
    names = header.split('\t')[9:]
    found = []
    for vcf in merged[:2]:
        for line in vcf.read_text().splitlines():
            if not line or line.startswith('#'):
                continue
            row = line.split('\t')
            if row[0] != 'c' or row[4] != '<INS>':
                continue
            info = dict(item.partition('=')[::2] for item in row[7].split(';'))
            carriers = sorted(name for name, column in zip(names, row[9:])
                              if column.split(':')[0] not in ('0', '.'))
            found.append((row[1], info.get('PACLASS', 'primary'), carriers))
    assert sorted(found) == [
        ('1500', 'consecutivedup', ['s3', 's4', 's5']), ('1500', 'primary', ['s1', 's2']),
        ('1800', 'consecutivedup', ['s9']), ('1800', 'primary', ['s8']),
        ('3000', 'consecutivedup', ['s7']), ('3000', 'primary', ['s6'])]
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *merged, '-r', inputs / 'c.fa',
        '-o', tmp_path / 'split')
    assert all(lossless(vcf, inputs, tmp_path) for vcf in sorted((tmp_path / 'split').glob('s*.vcf')))
    run(TOOLS / 'check_merge_lossless.py', '-v', *merged, '-s', *samples, '-r', inputs / 'c.fa',
        '-q', inputs / 'queries.txt', '-o', tmp_path / 'check')
    summary = next((tmp_path / 'check').glob('*summary*')).read_text().splitlines()
    header = summary[0].split('\t')
    verdicts = [dict(zip(header, line.split('\t'))) for line in summary[1:]]
    assert [(v['lossless'], v['unified']) for v in verdicts] == [('yes', 'yes')] * len(samples)


@pytest.mark.parametrize('classes', ['same', 'different'])
def test_merge_recurrent_keeps_chain_placed_rows_apart(tmp_path, classes):
    """--merge-recurrent merges a row into a longer nearby one (here 600 bp,
    the start of a 1,000 bp insertion at the same point: below the size
    ratio, so they are separate rows before it). Two rows of one class
    merge; a chain-placed row and an ordinary one do not."""
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    rng = random.Random(9)
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))  # noqa: E731
    ref, long = seq(5000), seq(1000)
    chain = {'s2'} if classes == 'different' else set()
    for sample, pos, ins in (('s1', 2500, long), ('s2', 2500, long[:600])):
        q0 = len(HEAD)
        rows = [f'c\t{pos}\tINS_c_{pos}_{sample}\t{ref[pos - 1]}\t<INS>\t.\tPASS\t'
                f'SVTYPE=INS;END={pos};SVLEN={len(ins)};MAXSIZE={len(ins)};SEQ={ins};'
                + ('PACLASS=consecutivedup;' if sample in chain else '')
                + f'EXTENDGRAPHCIGAR=>{len(ins)}I\t{SV}\t'
                f'1:INS:{len(ins)}:>{len(ins)}I:q{sample}:{q0 + pos}-{q0 + pos + len(ins)}+:0:.:.:.\n']
        write_sample(inputs, sample, ref, ref[:pos] + ins + ref[pos:], rows)
    fasta(inputs / 'c.fa', 'c', ref)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    out = tmp_path / 'merged'
    run(TOOLS / 'merge_grvcfs.py', '-i', *sorted(inputs.glob('s*.vcf')), '-O', out,
        '--exact', inputs / 'queries.txt', '--reference-fasta', inputs / 'c.fa', '--merge-recurrent')
    top = [line.split('\t') for line in (out / 'cohort.sv.vcf').read_text().splitlines()
           if line.startswith('c\t')]
    found = sorted(('PACLASS=consecutivedup' in row[7], row[7].split(';')[2]) for row in top)
    if classes == 'same':
        assert found == [(False, 'NSUP=2')]
    else:
        assert found == [(False, 'NSUP=1'), (True, 'NSUP=1')]
    merged = [out / f'cohort.{kind}.vcf' for kind in ('sv', 'indel', 'snp')]
    run(TOOLS / 'convert_merged_grvcf.py', 'split', '-v', *merged, '-r', inputs / 'c.fa',
        '-o', tmp_path / 'split')
    assert all(lossless(vcf, inputs, tmp_path) for vcf in sorted((tmp_path / 'split').glob('s*.vcf')))


def test_rescued_insertions_are_their_own_set_and_need_a_second_rescued_carrier_when_large(tmp_path):
    """Insertions with PACLASS=anchorplaced (rescued: unmapped sequence placed
    at GenomeLift's point; they carry a PA name) are merged only with each
    other, never with other insertions. The same insertion carried by a
    rescued and an ordinary sample (3000) gives two rows; two rescued samples
    (4000) share one row. A large rescued insertion on a single haplotype
    (1500, and the rescued row at 3000) is published to
    cohort.unusesingleton.vcf like an insertion without a PA name; a small one
    (4500), the shared rescued one and the ordinary ones stay in cohort.sv.vcf."""
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    rng = random.Random(11)
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))  # noqa: E731
    ref = seq(6000)
    big, shared, both, little, plain = seq(400), seq(400), seq(400), seq(120), seq(400)
    rescued = {'s1', 's2', 's4', 's6', 's7'}
    for sample, pos, ins in (('s1', 1500, big), ('s2', 3000, shared), ('s3', 3000, shared),
                             ('s4', 4500, little), ('s5', 5200, plain),
                             ('s6', 4000, both), ('s7', 4000, both)):
        q0 = len(HEAD)
        rows = [f'c\t{pos}\tINS_c_{pos}_{sample}\t{ref[pos - 1]}\t<INS>\t.\tPASS\t'
                f'SVTYPE=INS;END={pos};SVLEN={len(ins)};MAXSIZE={len(ins)};SEQ={ins};'
                + ('PACLASS=anchorplaced;' if sample in rescued else '')
                + f'EXTENDGRAPHCIGAR=>{len(ins)}I\t{SV}\t'
                f'1:INS:{len(ins)}:>{len(ins)}I:q{sample}:{q0 + pos}-{q0 + pos + len(ins)}+:0:.:pa_{sample}:.\n']
        write_sample(inputs, sample, ref, ref[:pos] + ins + ref[pos:], rows)
    fasta(inputs / 'c.fa', 'c', ref)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    out = tmp_path / 'merged'
    run(TOOLS / 'merge_grvcfs.py', '-i', *sorted(inputs.glob('s*.vcf')), '-O', out,
        '--exact', inputs / 'queries.txt', '--reference-fasta', inputs / 'c.fa',
        '--large-singleton-size', '300')

    def insertions(path):
        header = next(line for line in path.read_text().splitlines() if line.startswith('#CHROM'))
        names = header.split('\t')[9:]
        found = []
        for line in path.read_text().splitlines():
            row = line.split('\t')
            if line.startswith('#') or row[0] != 'c' or row[4] != '<INS>':
                continue
            info = dict(item.partition('=')[::2] for item in row[7].split(';'))
            carriers = [name for name, column in zip(names, row[9:]) if column.split(':')[0] not in ('0', '.')]
            found.append((row[1], info.get('PACLASS', 'primary'), carriers))
        return sorted(found)
    assert insertions(out / 'cohort.sv.vcf') == [
        ('3000', 'primary', ['s3']), ('4000', 'anchorplaced', ['s6', 's7']),
        ('4500', 'anchorplaced', ['s4']), ('5200', 'primary', ['s5'])]
    assert insertions(out / 'cohort.unusesingleton.vcf') == [
        ('1500', 'anchorplaced', ['s1']), ('3000', 'anchorplaced', ['s2'])]
    samples = sorted(inputs.glob('s*.vcf'))
    run(TOOLS / 'check_merge_lossless.py', '-v', out / 'cohort.sv.vcf', out / 'cohort.indel.vcf',
        out / 'cohort.snp.vcf', out / 'cohort.unusesingleton.vcf', '-s', *samples, '-r', inputs / 'c.fa',
        '-q', inputs / 'queries.txt', '-o', tmp_path / 'check')
    summary = next((tmp_path / 'check').glob('*summary*')).read_text().splitlines()
    header = summary[0].split('\t')
    verdicts = [dict(zip(header, line.split('\t'))) for line in summary[1:]]
    assert [(v['lossless'], v['unified']) for v in verdicts] == [('yes', 'yes')] * len(samples)
