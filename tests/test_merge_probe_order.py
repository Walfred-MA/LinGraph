"""Top-level and recursive grouping use largest-first, ordered probes."""
from pathlib import Path
from contextlib import contextmanager
import random
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import graphvcfmerge as merge
import graphvcfmerge_kmer as kmer
import graphvcfmerge_nested as nested
from graphvcfmerge_scheduler import AlignmentScheduler


def run_groups(mode, members, sequences, context):
    if mode == 'top':
        refined = kmer.refine_loaded(members, sequences, {}, context)
    elif mode == 'recursive':
        refined = nested._aligned_groups((members, sequences, {}, context, 1))
    else:
        @contextmanager
        def group(*_args):
            yield SimpleNamespace(check=lambda: None, map=kmer._serial_map)
        scheduler = SimpleNamespace(workers=2, root=Path('/tmp'), group=group)
        refined = nested._refine_shared(members, sequences, {}, context, scheduler)
    return [(rep[4], {member[4] for member in group}) for rep, group in refined]


@pytest.mark.parametrize('mode', ['top', 'recursive', 'recursive_batched'])
@pytest.mark.parametrize('size_passes', [False, True])
def test_largest_first_and_ordered_fallback(monkeypatch, mode, size_passes):
    # Deliberately put the smallest, leftmost query first in input order.
    sizes = [600, 700, 1000, 800]
    positions = [0, 1000, 500, 20]
    sequences = ['A' * size for size in sizes]
    members = [(pos, pos, size, (i, 0, 'INS'), i)
               for i, (pos, size) in enumerate(zip(positions, sizes))]
    queries = []

    def align(query, template, *_args, **_kwargs):
        q, t = len(query), len(template)
        if q == 600:
            queries.append(t)
        passes = (q, t) in {(800, 1000), (700, 1000), (600, 800)}
        passes |= size_passes and (q, t) == (600, 700)
        return float(passes), merge._pure_insertion_alignment_body(query, template)

    def unexpected_kmer(_args):
        raise AssertionError('Initial probes must not use KmerMatch ranking')

    monkeypatch.setattr(merge, '_fast_pair_alignment', align)
    monkeypatch.setattr(kmer, '_paired_score_task', unexpected_kmer)
    groups = run_groups(mode, members, sequences, {
        'input_paths': [f'{i}.vcf' for i in range(10)],
        'size_similarity': .5, 'sequence_similarity': .5, 'legacy_fast': True,
    })
    assert groups == [(2, {0, 1, 2, 3})]
    assert queries == ([1000, 700] if size_passes else [1000, 700, 800])


@pytest.mark.parametrize('mode', ['top', 'recursive', 'recursive_batched'])
def test_largest_uses_extracted_length_and_retains_template(monkeypatch, mode):
    # Stored SV sizes need not equal extracted sequence lengths. Both layers
    # must process the actual longest first and retain it as representative.
    members = [(0, 0, 900, (0, 0, 'INS'), 0), (100, 100, 800, (1, 0, 'INS'), 1)]
    sequences = ['A' * 700, 'C' * 1000]
    pairs = []

    def align(query, template, *_args, **_kwargs):
        pairs.append((len(query), len(template)))
        return 1.0, merge._pure_insertion_alignment_body(query, template)

    monkeypatch.setattr(merge, '_fast_pair_alignment', align)
    groups = run_groups(mode, members, sequences, {
        'input_paths': ['a.vcf', 'b.vcf'],
        'size_similarity': .5, 'sequence_similarity': .5, 'legacy_fast': True,
    })
    assert groups == [(1, {0, 1})]
    assert pairs == [(700, 1000)]


@pytest.mark.parametrize('mode', ['top', 'recursive', 'recursive_batched'])
@pytest.mark.parametrize('vcf_count', [2, 3, 5])
def test_cohort_cap_and_bridge_after_all_initial_groups(monkeypatch, mode, vcf_count):
    sequences = ['A' * (1000 - i) for i in range(5)]
    members = [(0, 0, len(s), None, i) for i, s in enumerate(sequences)]
    attempts = []
    stages = []

    def align(query, template, *_args, **_kwargs):
        stages.append('initial')
        if len(query) == 996:
            attempts.append(len(template))
        return 0.0, merge._pure_insertion_alignment_body(query, template)

    def bridge(partitions, *_args):
        # Every sequence must have its initial group before bridging begins.
        stages.append('bridge')
        assert {i for _rep, indexes, _bodies in partitions for i in indexes} == set(range(5))
        assert len(partitions) == 5
        return partitions

    monkeypatch.setattr(merge, '_fast_pair_alignment', align)
    monkeypatch.setattr(kmer, '_bridge_later_groups', bridge)
    groups = run_groups(mode, members, sequences, {
        'input_paths': [f'{i}.vcf' for i in range(vcf_count)],
        'sample_names': [f's{i}' for i in range(20)],
        'size_similarity': .5, 'sequence_similarity': .5,
    })
    assert len(attempts) == min(vcf_count, 4)
    assert stages[-1] == 'bridge'
    assert stages.count('bridge') == 1
    assert len(groups) == 5


@pytest.mark.parametrize('vcf_count', [1, 8])
def test_real_nested_workers_match_top_layer(tmp_path, vcf_count):
    rng = random.Random(76)
    base = ''.join(rng.choice('ACGT') for _ in range(600))
    related = []
    for i in range(6):
        position = 20 + i * 70
        alternative = next(b for b in 'ACGT' if b != base[position])
        related.append(base[:position] + alternative + base[position + 1:])
    sequences = ['A' * 620, 'C' * 610] + related
    members = [(1000, 1000, len(s), None, i) for i, s in enumerate(sequences)]
    context = {
        'input_paths': [f'{i}.vcf' for i in range(vcf_count)],
        'size_similarity': .5, 'sequence_similarity': .5,
        'minsvsize': 20, 'nested_cluster_timeout': 30,
    }
    expected = kmer.refine_loaded(members, sequences, {}, context)
    assert len(expected) == (8 if vcf_count == 1 else 3)
    try:
        actual = nested.refine_nested(members, sequences, {}, context, workers=2)
        assert actual == expected
    finally:
        nested.close_session()
    with AlignmentScheduler(2, directory=str(tmp_path)) as scheduler:
        actual = nested.refine_nested(members, sequences, {}, context,
                                      alignment_scheduler=scheduler)
        assert actual == expected
