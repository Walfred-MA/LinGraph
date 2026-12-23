"""Published merged VCFs write an empty sample column (every field after GT
'.') as its GT alone, on every combine() path; other columns stay as they are."""
import gzip
from pathlib import Path
import sys

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'scripts'))
import cohort_vcf_merge  # noqa: E402

shorten = cohort_vcf_merge.shorten_sample_columns
HEADER = ('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta_h1\tb_h1\tc_h1\td_h1\n')
FIXED = 'chr1\t{pos}\tD_chr1_{pos}_5\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;NSUP=1\tGT:ALLELENAME:LABEL_H\t'
ROWS = [(100, '1:PA1:3H4H\t0:.:.\t.:.:.\t0:.:.'),
        (200, '0:.:.\t0:PA2:.\t.:.\t1:.:.'),
        (300, '.:.:.\t.:.:.\t1:PA3:2H2H\t0:.:.:.')]
SHORT = ['1:PA1:3H4H\t0\t.\t0',
         '0\t0:PA2:.\t.:.\t1:.:.',          # fewer fields than FORMAT, carriers: kept
         '.\t.\t1:PA3:2H2H\t0:.:.:.']        # more fields than FORMAT: kept


@pytest.mark.parametrize('kind', [str, bytes])
def test_only_full_width_empty_columns_are_cut(kind):
    for (pos, columns), short in zip(ROWS, SHORT):
        for end in ('', '\n'):
            line, want = FIXED.format(pos=pos) + columns + end, FIXED.format(pos=pos) + short + end
            if kind is bytes:
                line, want = line.encode(), want.encode()
            assert shorten(line) == want
    # No sample columns, a GT-only FORMAT, or '0:.' in a fixed column: unchanged.
    for line in ('chr1\t5\t0:.\tA\tT\t.\t.\t.\tGT:X', 'chr1\t5\tx\tA\tT\t.\t.\t.\tGT\t0\t.',
                 'chr1\t5\t0:.\tA\tT\t.\t.\t.\tGT:X\t1:a'):
        assert shorten(line) == line


@pytest.mark.parametrize('layout', ['sorted', 'unsorted', 'gzip'])
def test_combine_publishes_short_columns(tmp_path, layout):
    body = [FIXED.format(pos=pos) + columns + '\n' for pos, columns in ROWS]
    if layout == 'unsorted':            # two sorted runs: the k-way merge
        body = body[1:] + body[:1]
    path = tmp_path / ('in.vcf.gz' if layout == 'gzip' else 'in.vcf')   # gzip: the external sort
    with (gzip.open(path, 'wt') if layout == 'gzip' else open(path, 'w')) as handle:
        handle.write(HEADER + ''.join(body))
    output = tmp_path / 'cohort.sv.vcf'
    cohort_vcf_merge.combine([path], output)
    rows = [line for line in open(output) if not line.startswith('#')]
    assert rows == [FIXED.format(pos=pos) + short + '\n' for (pos, _), short in zip(ROWS, SHORT)]
