"""Staged merge guards: a scan is refused once its inputs change, concat
publishes only parts their merge.done marker still vouches for, a marker
from other merge code is stale, and --exact needs the SNP shards."""
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import graphvcfmerge as vcf  # noqa: E402
import graphvcfmerge_checkpoints as checkpoints  # noqa: E402
import test_merge_tools as merge_tools  # noqa: E402


SETTINGS = dict(minsvsize=50, merge_distance=500, size_similarity=.7, sequence_similarity=.7,
                var_in_insert=100, emit_small=True)


def staged(tmp_path):
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    merge_tools.deletion_cohort(inputs)
    samples = [str(path) for path in sorted(inputs.glob('s*.vcf'))]
    root = tmp_path / 'shards'
    vcf._fast_stage_scan(samples, str(root), 1, str(tmp_path / 'snp_shards'))
    return inputs, root


def chrom(root):
    vcf._fast_stage_chrom(str(root), ['c'], processes=1, svcutoff=None, winnowmap=None,
                          meryl='meryl', **SETTINGS)


def concat(root, output):
    vcf._fast_stage_concat(str(root), str(output), output_small=True)


def test_scan_is_refused_after_an_input_changes(tmp_path):
    inputs, root = staged(tmp_path)
    chrom(root)
    concat(root, tmp_path / 'merged.vcf')
    # s1's 60 bp deletion becomes 80 bp in place, after the scan.
    path = inputs / 's1.vcf'
    path.write_text(path.read_text().replace('END=1060;SVLEN=-60', 'END=1080;SVLEN=-80'))
    with pytest.raises(RuntimeError, match='changed since the scan'):
        chrom(root)
    with pytest.raises(RuntimeError, match='changed since the scan'):
        concat(root, tmp_path / 'again.vcf')


def test_concat_refuses_parts_merge_done_does_not_vouch_for(tmp_path):
    _inputs, root = staged(tmp_path)
    chrom(root)
    concat(root, tmp_path / 'merged.vcf')
    part = root / 'parts' / (checkpoints.locus_key('c') + '.part')
    first = part.read_text().splitlines()[0]
    part.write_text('\t'.join(first.split('\t')[:3]) + '\n')     # a truncated row
    with pytest.raises(RuntimeError, match='changed after merge.done'):
        concat(root, tmp_path / 'broken.vcf')
    checkpoints.marker_path(root, 'c').unlink()
    with pytest.raises(RuntimeError, match='no merge.done'):
        concat(root, tmp_path / 'broken.vcf')


def test_marker_from_other_merge_code_is_stale(tmp_path):
    _inputs, root = staged(tmp_path)
    chrom(root)
    marker = checkpoints.marker_path(root, 'c')
    value = json.loads(marker.read_text())
    value['code'] = 'other'
    marker.write_text(json.dumps(value))
    with pytest.raises(ValueError, match='merge code changed'):
        chrom(root)
    with pytest.raises(RuntimeError, match='merged by other merge code'):
        concat(root, tmp_path / 'merged.vcf')


def test_exact_scan_requires_snp_shards(tmp_path):
    inputs = tmp_path / 'inputs'
    inputs.mkdir()
    merge_tools.deletion_cohort(inputs)
    (inputs / 'queries.txt').write_text(''.join(
        f'{path.stem}\t{path}\n' for path in sorted(inputs.glob('s*.fa'))))
    with pytest.raises(ValueError, match='requires --snp-shards-dir'):
        vcf._fast_stage_scan([str(path) for path in sorted(inputs.glob('s*.vcf'))],
                             str(tmp_path / 'shards'), 1, None,
                             exact_query_paths=str(inputs / 'queries.txt'),
                             reference_paths=[str(inputs / 'c.fa')])
