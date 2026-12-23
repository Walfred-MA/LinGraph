"""Recurrent merging consumes rows template-first, with whole-row move guards."""
from collections import defaultdict
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import graphvcfmerge as merge  # noqa: E402


def run_merge(monkeypatch, sizes, scores=None, blocked=(), positions=None,
              classes=None, samples=None):
    positions = positions or [1000] * len(sizes)
    samples = samples or list(range(len(sizes)))
    refs = [(i, 100, "INS") for i in range(len(sizes))]
    reps = [(pos, pos, size, ref, i)
            for i, (pos, size, ref) in enumerate(zip(positions, sizes, refs))]
    observations = {
        ref: SimpleNamespace(id=i, sequence=str(i), pos=positions[i], end=positions[i],
                             sample_index=samples[i], qry_contig=f"q{i}",
                             pa_class=(classes or {}).get(i, "primary"))
        for i, ref in enumerate(refs)
    }

    class Groups:
        def __iter__(self):
            # Deliberately give the merger a different order from size order.
            return iter((i, "INS", reps[i], None) for i in reversed(range(len(sizes))))

        def members(self, slot):
            return [reps[slot]]

    monkeypatch.setattr(merge, "_FAST_CONTEXT", {
        "partial_merge_min_size": 300, "sequence_similarity": .5,
        "file_sample_indexes": {i: [sample] for i, sample in enumerate(samples)},
    })
    monkeypatch.setattr(merge, "_fast_fetch_observations",
                        lambda requested: {ref: observations[ref] for ref in requested})
    aligned, moved = [], []

    def align(query, target, cache, core, partial=None):
        assert partial is True
        pair = (int(query), int(target))
        aligned.append(pair)
        return (1.0 if scores is None else scores.get(pair, 0.0)), "300="

    def realign(observation, target, *args, **kwargs):
        pair = (observation.id, target.id)
        if pair in blocked:
            return None, "uncovered"
        moved.append(pair)
        return observation, ("300=", [], (0, sizes[observation.id]))

    monkeypatch.setattr(merge, "_fast_pair_alignment", align)
    monkeypatch.setattr(merge, "_exact_realign_member", realign)
    monkeypatch.setattr(merge, "_exact_realign_all",
                        lambda members, target, fn: [fn(member, {}) for member in members])
    monkeypatch.setattr(merge, "_exact_dup_copy_spans_cached", lambda *args: {})
    plan = defaultdict(dict)
    merge._exact_merge_recurrent("c", Groups(), plan, [], {"drops": [], "adds": []},
                                 {"records_dir": "unused"})
    destinations = {i: plan[i][ref][1] for i, ref in enumerate(refs)
                    if ref in plan[i] and plan[i][ref][0] == merge._RECURRENT_MERGED}
    return aligned, moved, destinations


def run_nested_merge(monkeypatch, sizes, scores=None, blocked=(), positions=None,
                     samples=None):
    positions = positions or [1000] * len(sizes)
    samples = samples or list(range(len(sizes)))
    candidates = [
        ("INS", pos, pos, size, str(i), (sample, f"q{i}", 0, 0, 0, size, "+", "."))
        for i, (pos, size, sample) in enumerate(zip(positions, sizes, samples))
    ]
    groups = [("INS", i, [(i, None)]) for i in range(len(sizes))]
    monkeypatch.setattr(merge, "_FAST_CONTEXT", {
        "partial_merge_min_size": 300, "sequence_similarity": .5,
        "sample_names": [f"s{i}" for i in range(max(samples) + 1)],
    })
    aligned, moved = [], []

    def align(query, target, cache, core, partial=None):
        assert partial is True
        pair = (int(query), int(target))
        aligned.append(pair)
        return (1.0 if scores is None else scores.get(pair, 0.0)), "300="

    def realign(observation, target, *args, **kwargs):
        pair = (int(observation.sequence), int(target.sequence))
        if pair in blocked:
            return None, "uncovered"
        moved.append(pair)
        return observation, ("300=", [], (0, observation.size))

    monkeypatch.setattr(merge, "_fast_pair_alignment", align)
    monkeypatch.setattr(merge, "_exact_realign_member", realign)
    decisions = defaultdict(dict)
    state = {
        "owner_of": lambda source: source[0], "flank_owned": [],
        "snp_records": {"adds": []}, "move_products": {}, "cache": {},
        "record_snps": lambda *args: None, "superseded": set(),
    }
    merge._exact_round_merge_recurrent(
        groups, decisions, candidates, "A" * 5000, {}, state, defaultdict(int))
    destinations = {i: decisions[i][i][1] for i in range(len(sizes))
                    if i in decisions[i] and decisions[i][i][0] == merge._RECURRENT_MERGED}
    assert state["superseded"] == set(destinations)
    return aligned, moved, destinations


@pytest.fixture(params=[run_merge, run_nested_merge], ids=["top", "nested"])
def merge_runner(request):
    return request.param


def test_largest_passing_template_wins_without_searching_for_a_better_one(monkeypatch, merge_runner):
    aligned, _moved, destinations = merge_runner(
        monkeypatch, [3000, 2000, 1000],
        scores={(1, 0): .1, (2, 0): .6, (2, 1): .95})
    assert aligned == [(1, 0), (2, 0)]
    assert destinations == {2: 0}


def test_finish_largest_template_before_choosing_next_unmerged_group(monkeypatch, merge_runner):
    aligned, _moved, destinations = merge_runner(
        monkeypatch, [4000, 3000, 2000, 1000],
        scores={(2, 1): .8, (3, 0): .8})
    assert aligned == [(1, 0), (2, 0), (3, 0), (2, 1)]
    assert destinations == {2: 1, 3: 0}


def test_failed_whole_row_move_can_try_the_next_template(monkeypatch, merge_runner):
    aligned, moved, destinations = merge_runner(
        monkeypatch, [3000, 2000, 1000],
        scores={(2, 0): .9, (2, 1): .7}, blocked={(2, 0)})
    assert aligned == [(1, 0), (2, 0), (2, 1)]
    assert moved == [(2, 1)]
    assert destinations == {2: 1}


def test_absorbed_samples_still_prevent_duplicate_sample_on_target(monkeypatch, merge_runner):
    _aligned, moved, destinations = merge_runner(
        monkeypatch, [3000, 2000, 1000], samples=[0, 1, 1])
    assert moved == [(1, 0)]
    assert destinations == {1: 0}


@pytest.mark.parametrize("options", [
    {"sizes": [1000, 1000]},
    {"sizes": [1000, 299]},
    {"sizes": [1000, 500], "positions": [1000, 1050]},
    {"sizes": [1000, 300], "positions": [1000, 1031]},
    {"sizes": [1000, 500], "classes": {1: "consecutivedup"}},
])
def test_ineligible_pairs_are_never_aligned(monkeypatch, options):
    aligned, moved, destinations = run_merge(monkeypatch, **options)
    assert (aligned, moved, destinations) == ([], [], {})


def test_1500_compatible_groups_need_only_1499_representative_alignments(monkeypatch, merge_runner):
    aligned, moved, destinations = merge_runner(monkeypatch, list(range(1799, 299, -1)))
    assert aligned == [(i, 0) for i in range(1, 1500)]
    assert len(moved) == 1499
    assert set(destinations.values()) == {0}


@pytest.mark.parametrize("options", [
    {"sizes": [1000, 1000]},
    {"sizes": [1000, 299]},
    {"sizes": [1000, 500], "positions": [1000, 1050]},
    {"sizes": [1000, 300], "positions": [1000, 1031]},
])
def test_nested_ineligible_pairs_are_never_aligned(monkeypatch, options):
    assert run_nested_merge(monkeypatch, **options) == ([], [], {})


def test_template_choice_does_not_depend_on_input_order(monkeypatch, merge_runner):
    aligned, _moved, destinations = merge_runner(monkeypatch, [1000, 3000, 2000])
    assert aligned == [(2, 1), (0, 1)]
    assert destinations == {0: 1, 2: 1}
