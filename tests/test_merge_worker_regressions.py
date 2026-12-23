"""Real bridge/remapping, exhausted budgets, and nested timeout recovery."""
from contextlib import contextmanager
from pathlib import Path
import random
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import graphvcfmerge as merge
import graphvcfmerge_kmer as kmer
import graphvcfmerge_nested as nested
from graphvcfmerge_scheduler import AlignmentScheduler


def check_members_and_bodies(groups, sequences):
    seen = []
    for representative, members in groups:
        target = sequences[representative[4]]
        for member in members:
            index, body = member[4:6]
            seen.append(index)
            if index == representative[4]:
                assert body is None
            else:
                assert body
                merge._fast_validate_alignment_body(
                    body, len(sequences[index]), len(target), context='worker regression')
    assert sorted(seen) == list(range(len(sequences)))


@pytest.mark.parametrize('case', ['bridge_with_duplicate', 'weak_bridge_rejected', 'size_gate_at_budget'])
def test_real_bridge_and_fallback_bodies_match_across_workers(tmp_path, case, capsys):
    rng = random.Random(509)
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    if case in {'bridge_with_duplicate', 'weak_bridge_rejected'}:
        # The weaker connector passed the old 0.5 k-mer cutoff, but must
        # stay separate at 0.7. A longer shared block still exercises bridging.
        shared = 600 if case == 'bridge_with_duplicate' else 200
        x, u, y, z, w = seq(400), seq(shared), seq(400), seq(500), seq(350)
        # The connector matches both representatives, which don't match each
        # other. With a one-attempt cap they stay separate until bridging.
        sequences = [x + u + z, x + u + y, w + u + y, w + u + y]
    else:
        x = seq(600)
        # Short query fails the size gate against the template, joins through
        # its accepted member, and has no budget left for template remapping.
        sequences = [x + seq(400), x, x[:350]]
    members = [(1000, 1000, len(s), None, i) for i, s in enumerate(sequences)]
    context = dict(input_paths=['one.vcf'], size_similarity=.5,
                   sequence_similarity=.5, minsvsize=20, nested_cluster_timeout=30)
    expected = kmer.refine_loaded(members, sequences, {}, context)
    assert len(expected) == (2 if case == 'weak_bridge_rejected' else 1)
    check_members_and_bodies(expected, sequences)
    if case == 'bridge_with_duplicate':
        assert 'groups=2->1' in capsys.readouterr().err
        bodies = {m[4]: m[5] for m in expected[0][1]}
        assert bodies[2] == bodies[3]
    elif case == 'weak_bridge_rejected':
        assert 'groups=2->2' in capsys.readouterr().err
        assert {frozenset(m[4] for m in group) for _, group in expected} == {
            frozenset({0, 1}), frozenset({2, 3}),
        }
    else:
        assert next(m[5] for m in expected[0][1] if m[4] == 2) == '350I1000D'
    try:
        actual = nested.refine_nested(members, sequences, {}, context, workers=2)
        assert actual == expected
        check_members_and_bodies(actual, sequences)
    finally:
        nested.close_session()
    with AlignmentScheduler(2, directory=str(tmp_path)) as scheduler:
        actual = nested.refine_nested(members, sequences, {}, context,
                                      alignment_scheduler=scheduler)
        assert actual == expected
        check_members_and_bodies(actual, sequences)


@pytest.mark.parametrize('shared', [False, True])
def test_timeout_fallback_then_reuse_workers(tmp_path, shared, capsys):
    sequences = ['ACGT' * 150, 'ACGT' * 150]
    members = [(0, 0, 600, None, i) for i in range(2)]
    context = dict(input_paths=['a.vcf', 'b.vcf'], minsvsize=20,
                   size_similarity=.5, sequence_similarity=.5,
                   nested_cluster_timeout=1e-9)
    expected = kmer.refine_loaded(members, sequences, {}, context)

    def run(scheduler=None):
        timed_out = nested.refine_nested(members, sequences, {}, context,
                                        alignment_scheduler=scheduler)
        assert timed_out == expected
        assert '[merge:nested-fallback]' in capsys.readouterr().err
        normal = nested.refine_nested(members, sequences, {},
                                     dict(context, nested_cluster_timeout=30),
                                     alignment_scheduler=scheduler)
        assert normal == expected
        if scheduler is not None:
            assert scheduler.stats()['active'] == 0

    if shared:
        with AlignmentScheduler(2, directory=str(tmp_path)) as scheduler:
            run(scheduler)
    else:
        try:
            run()
        finally:
            nested.close_session()


def test_non_timeout_error_is_not_silently_restarted(monkeypatch, tmp_path):
    @contextmanager
    def group(*_args):
        yield SimpleNamespace(check=lambda: None, map=kmer._serial_map)

    def broken(*_args, **_kwargs):
        raise ValueError('malformed alignment')

    def unexpected_fallback(*_args, **_kwargs):
        pytest.fail('Only a cluster deadline should trigger Kmer-first fallback')

    monkeypatch.setattr(kmer, 'refine_loaded', broken)
    monkeypatch.setattr(kmer, 'refine_kmer_first', unexpected_fallback)
    scheduler = SimpleNamespace(workers=2, root=tmp_path, group=group)
    members = [(0, 0, 600, None, i) for i in range(2)]
    context = dict(input_paths=['a.vcf'], size_similarity=.5, sequence_similarity=.5)
    with pytest.raises(ValueError, match='malformed alignment'):
        nested._refine_shared(members, ['A' * 600] * 2, {}, context, scheduler)
