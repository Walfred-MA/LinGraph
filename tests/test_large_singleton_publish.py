"""A large singleton insertion leaves the graph's inputs with every row nested
in it, whichever merged file (sv, indel, snp) holds that row: all of them are
in cohort.unusesingleton.vcf (its SV rows, then the indel and SNP rows)."""
import gzip
from pathlib import Path
import sys

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'scripts'))
import cohort_vcf_merge  # noqa: E402

PARENT = 'I_chr1_100_60'          # one haplotype carries it twice (NSUP=1)
KEPT = 'I_chr1_300_70'            # two haplotypes: stays
HEADER = ('##fileformat=VCFv4.2\n##graphvcfmergeVersion=exact\n##contig=<ID=chr1,length=1000>\n'
          f'##contig=<ID={PARENT},length=60>\n##contig=<ID={KEPT},length=70>\n'
          f'##contig=<ID=I_{PARENT}_40_3,length=3>\n'
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1_h1\ts2_h1\n')


def row(chrom, pos, row_id, info, alt='<INS>', ref='N', carriers=('1', '0')):
    return '\t'.join([chrom, str(pos), row_id, ref, alt, '.', 'PASS', info, 'GT', *carriers]) + '\n'


SV = [
    row('chr1', 100, PARENT, 'SVTYPE=INS;END=100;NSUP=1;SVLEN=60;MAXSIZE=60'),
    row('chr1', 300, KEPT, 'SVTYPE=INS;END=300;NSUP=2;SVLEN=70;MAXSIZE=70', carriers=('1', '1')),
    row(PARENT, 11, f'D_{PARENT}_10_25', 'SVTYPE=DEL;END=36;NSUP=1;SVLEN=-25;MAXSIZE=25', alt='<DEL>'),
]
INDEL = [
    row('chr1', 500, 'D_chr1_500_2', 'SVTYPE=DEL;END=502;NSUP=1;SVLEN=-2;MAXSIZE=2', alt='<DEL>'),
    row(KEPT, 5, f'D_{KEPT}_4_2', 'SVTYPE=DEL;END=7;NSUP=1;SVLEN=-2;MAXSIZE=2', alt='<DEL>'),
    row(PARENT, 31, f'D_{PARENT}_30_1', 'SVTYPE=DEL;END=32;NSUP=1;SVLEN=-1;MAXSIZE=1', alt='<DEL>'),
    row(PARENT, 41, f'I_{PARENT}_40_3', 'SVTYPE=INS;END=41;NSUP=1;SVLEN=3;MAXSIZE=3'),
]
SNP = [
    row('chr1', 600, 'S_chr1_600', 'NSUP=1', alt='C', ref='A'),
    row(KEPT, 9, f'S_{KEPT}_9', 'NSUP=2', alt='G', ref='T', carriers=('1', '1')),
    row(f'I_{PARENT}_40_3', 2, f'S_I_{PARENT}_40_3_2', 'NSUP=1', alt='T', ref='C'),
]


def ids(path):
    return [line.split('\t')[2] for line in open(path) if line.strip() and not line.startswith('#')]


@pytest.mark.parametrize('layout', ['sorted', 'unsorted', 'gzip'])
def test_rows_nested_in_a_large_singleton_move_with_it(tmp_path, layout):
    inputs = {}
    for kind, rows in (('sv', SV), ('indel', INDEL), ('snp', SNP)):
        # unsorted: two sorted runs (k-way merge path, which restarts the router);
        # gzip: the full external sort.
        body = rows[::-1] if layout == 'unsorted' else rows
        path = tmp_path / f'in.{kind}.vcf'
        if layout == 'gzip':
            path = tmp_path / f'in.{kind}.vcf.gz'
            with gzip.open(path, 'wt') as handle:
                handle.write(HEADER + ''.join(body))
        else:
            path.write_text(HEADER + ''.join(body))
        inputs[kind] = path
    out = tmp_path / 'merged'
    out.mkdir()
    cohort_vcf_merge.publish(out, 'all', sv_input=inputs['sv'], indel_input=inputs['indel'],
                             snp_input=inputs['snp'], sample_vcfs=[], large_singleton_size=50)
    singletons = cohort_vcf_merge.large_singleton_path(out, 50)
    assert singletons.name == 'cohort.unusesingleton.vcf'
    # A folder merged under the previous name (cohort.10Ksingleton.vcf) is still found.
    previous = cohort_vcf_merge.previous_large_singleton_path(tmp_path, 10000)
    assert previous.name == 'cohort.10Ksingleton.vcf'
    assert cohort_vcf_merge.previous_large_singleton_path(tmp_path, 50).name == 'cohort.50bpsingleton.vcf'
    assert cohort_vcf_merge.old_large_singleton_path(tmp_path, 10000).name == 'cohort.sv.10Ksingleton.vcf'
    assert cohort_vcf_merge.published_large_singleton_path(out, 50) == singletons
    if not previous.exists():
        assert cohort_vcf_merge.published_large_singleton_path(tmp_path, 10000).name == 'cohort.unusesingleton.vcf'
        previous.write_text('')
        assert cohort_vcf_merge.published_large_singleton_path(tmp_path, 10000) == previous
        previous.unlink()
    moved = ids(singletons)
    assert sorted(moved[:2]) == sorted([PARENT, f'D_{PARENT}_10_25'])     # SV rows first
    assert sorted(moved[2:4]) == sorted([f'D_{PARENT}_30_1', f'I_{PARENT}_40_3'])   # then indel
    assert moved[4:] == [f'S_I_{PARENT}_40_3_2']                               # then SNP
    assert open(singletons).read().count('#CHROM') == 1
    assert not list(out.glob('*.part'))
    assert ids(out / 'cohort.sv.vcf') == [KEPT]
    assert sorted(ids(out / 'cohort.indel.vcf')) == sorted(['D_chr1_500_2', f'D_{KEPT}_4_2'])
    assert sorted(ids(out / 'cohort.snp.vcf')) == sorted(['S_chr1_600', f'S_{KEPT}_9'])
    # No published row is left on a sequence that only the singleton file has.
    published = {row_id for kind in ('sv', 'indel', 'snp') for row_id in ids(out / f'cohort.{kind}.vcf')}
    for kind in ('sv', 'indel', 'snp'):
        for line in open(out / f'cohort.{kind}.vcf'):
            if not line.startswith('#'):
                chrom = line.split('\t', 1)[0]
                assert chrom == 'chr1' or chrom in published


def test_without_singleton_split_nothing_is_left_out(tmp_path):
    inputs = {}
    for kind, rows in (('sv', SV), ('indel', INDEL), ('snp', SNP)):
        inputs[kind] = tmp_path / f'in.{kind}.vcf'
        inputs[kind].write_text(HEADER + ''.join(rows))
    out = tmp_path / 'merged'
    out.mkdir()
    cohort_vcf_merge.publish(out, 'all', sv_input=inputs['sv'], indel_input=inputs['indel'],
                             snp_input=inputs['snp'], sample_vcfs=[], large_singleton_size=0)
    assert len(ids(out / 'cohort.sv.vcf')) == 3
    assert len(ids(out / 'cohort.indel.vcf')) == 4
    assert len(ids(out / 'cohort.snp.vcf')) == 3


def test_singleton_summary_counts_the_appended_rows_by_kind(tmp_path):
    inputs = {}
    for kind, rows in (('sv', SV), ('indel', INDEL), ('snp', SNP)):
        inputs[kind] = tmp_path / f'in.{kind}.vcf'
        inputs[kind].write_text(HEADER + ''.join(rows))
    out = tmp_path / 'merged'
    out.mkdir()
    cohort_vcf_merge.publish(out, 'all', sv_input=inputs['sv'], indel_input=inputs['indel'],
                             snp_input=inputs['snp'], sample_vcfs=[], large_singleton_size=50)
    rows = [line.split('\t') for line in open(out / 'cohort.summary.tsv').read().splitlines()[1:]]
    single = {(kind, level): int(count) for name, kind, level, count, *_ in rows
              if name == 'cohort.unusesingleton.vcf'}
    assert single == {('INS', 'top'): 1, ('DEL', 'nested'): 1, ('INDEL_DEL', 'nested'): 1,
                      ('INDEL_INS', 'nested'): 1, ('SNP', 'nested'): 1}


def test_append_adds_missing_definitions_and_checks_samples(tmp_path):
    target, part = tmp_path / 'target.vcf', tmp_path / 'part.vcf'
    target.write_text(HEADER + SV[0])
    extra = '##INFO=<ID=NEW,Number=1,Type=Integer,Description="x">\n'
    part.write_text(HEADER.replace('#CHROM', extra + '#CHROM') + SNP[0])
    assert cohort_vcf_merge.append_vcf_rows(target, [part]) == 1
    text = open(target).read()
    assert text.index(extra) < text.index('#CHROM') and ids(target) == [PARENT, 'S_chr1_600']
    part.write_text(HEADER.replace('s2_h1', 's3_h1') + SNP[0])
    with pytest.raises(ValueError, match='sample columns differ'):
        cohort_vcf_merge.append_vcf_rows(target, [part])


@pytest.fixture(scope='module')
def singleton_filter(tmp_path_factory):
    import subprocess
    source = REPO / 'scripts' / 'src' / 'largeSingletonFilter' / 'largeSingletonFilter.cpp'
    binary = tmp_path_factory.mktemp('build') / 'largeSingletonFilter'
    subprocess.run(['c++', '-O2', '-std=c++17', '-o', str(binary), str(source)], check=True)
    return binary


def data(path):
    return [line for line in open(path) if line.strip() and not line.startswith('#')]


def test_filter_on_an_old_layout_gives_the_publish_layout(tmp_path, singleton_filter):
    """A merge published before 2026-11-08 (SV rows only in cohort.sv.10Ksingleton.vcf,
    nested indel/SNP rows still in the cohort files): largeSingletonFilter -x
    collects them all, the same rows the fixed publish writes."""
    import subprocess
    inputs = {}
    for kind, rows in (('sv', SV), ('indel', INDEL), ('snp', SNP)):
        inputs[kind] = tmp_path / f'in.{kind}.vcf'
        inputs[kind].write_text(HEADER + ''.join(rows))
    new = tmp_path / 'new'
    new.mkdir()
    cohort_vcf_merge.publish(new, 'all', sv_input=inputs['sv'], indel_input=inputs['indel'],
                             snp_input=inputs['snp'], sample_vcfs=[], large_singleton_size=50)
    old = tmp_path / 'old'
    old.mkdir()
    sv_rows = data(new / 'cohort.sv.vcf')
    singleton_sv = [line for line in data(new / 'cohort.unusesingleton.vcf') if line in SV]
    (old / 'cohort.sv.50bpsingleton.vcf').write_text(HEADER + ''.join(singleton_sv))
    for kind, rows in (('indel', INDEL), ('snp', SNP)):
        (old / f'cohort.{kind}.vcf').write_text(HEADER + ''.join(sorted(rows)))
    out = tmp_path / 'filtered'
    out.mkdir()
    subprocess.run([str(singleton_filter), '-i', str(old / 'cohort.sv.50bpsingleton.vcf'), '-s', '50',
                    '-o', str(out / 'leftover.vcf'), '-x', str(out / 'cohort.unusesingleton.vcf'),
                    '-c', str(old / 'cohort.indel.vcf'), str(out / 'cohort.indel.vcf'),
                    '-l', str(old / 'cohort.snp.vcf'), str(out / 'cohort.snp.vcf')],
                   check=True, capture_output=True)
    assert data(out / 'leftover.vcf') == []
    assert data(out / 'cohort.unusesingleton.vcf') == data(new / 'cohort.unusesingleton.vcf')
    assert open(out / 'cohort.unusesingleton.vcf').read().count('#CHROM') == 1
    for kind in ('indel', 'snp'):
        assert sorted(data(out / f'cohort.{kind}.vcf')) == sorted(data(new / f'cohort.{kind}.vcf'))
    assert sv_rows == [SV[1]]
