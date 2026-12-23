"""Trimming updates effective intervals and exposes gaps to the next stage."""
from types import SimpleNamespace
from dataclasses import replace
import random

import pytest

import graphcigartoref as core
import graphcigartoref_persample as per
import fill_graphcigartoref_gaps as gaps


class Reader:
    def __init__(self, name, sequence):
        self.sequence = sequence
        self.index = {name: (len(sequence), 0, 1, 1)}

    def fetch(self, name, start, end, strand='+'):
        text = self.sequence[start:end]
        return core.revcomp(text) if strand == '-' else text


def write_row(name, query, reference, cigar, sequence=None, writer='direct'):
    qcoord, rcoord = core.parse_coord(query), core.parse_coord(reference)
    pair = core.PairRow(1, '', name, 'ref', query, reference, '.',
                        query_name=name, ref_name='ref', query_coord=qcoord,
                        ref_coord=rcoord)
    raw = '\t'.join((name, query, 'ref', reference, name, '.', cigar))
    if writer == 'part':
        pair.output_query_name = name
        pair.output_slice = (0, qcoord.end-qcoord.start)
        pair.output_query_coord = qcoord
    if writer == 'merged':
        return per.format_merged_comparison_row(raw, pair, [pair], sequence, reference_flank_rescue=0)
    return per.format_provisional_row(raw, pair, sequence, reference_flank_rescue=0)


@pytest.mark.parametrize('direction', ['>', '<'])
@pytest.mark.parametrize('side', ['leading', 'trailing'])
@pytest.mark.parametrize('writer', ['direct', 'part', 'merged'])
def test_deletion_only_edge_trim_refreshes_reference_interval(direction, side, writer):
    body = '5D200=' if side == 'leading' else '200=5D'
    reference = 'chr:100-305+' if direction == '>' else 'chr:695-900-'
    output = write_row('q', 'ctg:0-200+', reference, f'{direction}chr:100H{body}695H', 'A'*200, writer)
    fields = output.split('\t')
    assert fields[2] == 'ctg:0-200+'
    assert fields[3] == reference  # The source locus remains provenance.
    expected = {('>', 'leading'): 'chr:105-305+', ('>', 'trailing'): 'chr:100-300+',
                ('<', 'leading'): 'chr:695-895-', ('<', 'trailing'): 'chr:700-900-'}
    assert fields[5] == expected[(direction, side)]
    assert not any(op.op=='D' for s in core.parse_reference_cigar_segments(fields[6], 'test') for op in s.ops)


def lift_map(annotations):
    return {a.query_name: SimpleNamespace(locus=a.query_coord, left_extension='0', right_extension='0')
            for a in annotations}


@pytest.mark.parametrize('strand', ['+', '-'])
def test_removed_query_i_creates_gap_that_is_discovered_and_aligned(strand):
    if strand == '+':
        left = '>chr:100H200=5Iaaaaa700H'
        right = '>chr:305H200=495H'
        left_seq = 'A'*205
    else:
        left = '<chr:700H5Ittttt200=100H'
        right = '<chr:495H200=305H'
        left_seq = 'T'*205
    a = gaps.annotation_from_tsv(write_row('q1', f'ctg:0-205{strand}', f'chr:100-300{strand}', left, left_seq), 1)
    b = gaps.annotation_from_tsv(write_row('q2', f'ctg:205-405{strand}', f'chr:305-505{strand}', right), 2)
    assert (a.query_coord.start, a.query_coord.end) == (0, 200)
    query, reference = Reader('ctg', 'A'*405), Reader('chr', 'A'*1000)
    tasks, stats = gaps.discover_gap_tasks([a,b], lift_map([a,b]), query, reference.index, 'sample')
    task, = tasks
    assert (task.start, task.end, task.mode) == (200,205,'bounded')
    assert (task.left_boundary.position, task.right_boundary.position) == (300,305)
    gap_row = gaps.annotation_from_tsv(gaps.build_gap_row(task, query, reference), 3)
    assert gap_row.query_coord == core.Coord('ctg',200,205,'+')
    assert gap_row.graph_cigar == '>chr:300H5=695H'
    remaining, _ = gaps.discover_gap_tasks([a,gap_row,b], lift_map([a,gap_row,b]), query, reference.index, 'sample')
    assert remaining == []


def test_final_ownership_boundary_exposes_tandem_duplication():
    # The independently projected rows overlap on the query. Final ownership
    # makes them adjacent, while their reference slices still overlap by 50
    # bases. That overlap is a tandem copy contributed by the right row.
    left = gaps.annotation_from_tsv('\t'.join((
        'q1', 'ref', 'ctg:0-120+', 'chr:100-220+',
        'ctg:0-120+', 'chr:100-220+', '>chr:100H120=780H',
    )), 1)
    right = gaps.annotation_from_tsv('\t'.join((
        'q2', 'ref', 'ctg:80-250+', 'chr:130-300+',
        'ctg:80-250+', 'chr:130-300+', '>chr:130H170=700H',
    )), 2)
    lifts = {
        'q1': SimpleNamespace(
            locus=core.Coord('ctg', 0, 100, '+'),
            left_extension='0', right_extension='q2:+0',
        ),
        'q2': SimpleNamespace(
            locus=core.Coord('ctg', 100, 250, '+'),
            left_extension='q1:-0', right_extension='0',
        ),
    }

    owned, ownership_stats = gaps.select_annotations_for_final_ownership(
        [left, right], lifts,
    )
    assert [row.query_name for row in owned] == ['q1', 'q2']
    assert [row.query_coord for row in owned] == [
        core.Coord('ctg', 0, 100, '+'),
        core.Coord('ctg', 100, 250, '+'),
    ]
    assert [row.reference_coord for row in owned] == [
        core.Coord('chr', 100, 200, '+'),
        core.Coord('chr', 150, 300, '+'),
    ]
    assert ownership_stats['retained_bases'] == 250

    query = Reader('ctg', 'A' * 250)
    reference = Reader('chr', 'A' * 1000)
    tasks, stats = gaps.discover_gap_tasks(
        owned, lifts, query, reference.index, 'sample',
    )
    task, = tasks
    assert task.mode == 'tandem-duplication'
    assert (task.start, task.end) == (100, 100)
    assert task.reference_gap_size == -50
    assert (task.insertion_start, task.insertion_end) == (100, 150)
    assert task.selected_side == 'left'
    assert stats['tandem_duplication'] == 1

    added = gaps.annotation_from_tsv(
        gaps.build_gap_row(task, query, reference), 3,
    )
    assert added.query_coord == core.Coord('ctg', 100, 150, '+')
    assert added.reference_coord == core.Coord('chr', 200, 200, '+')
    assert added.graph_cigar == '>chr:200H50IAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA800H'


@pytest.mark.parametrize('strand', ['+', '-'])
def test_trimmed_d_exposes_reference_gap_at_exact_query_breakpoint(strand):
    left = '>chr:100H200=5D695H' if strand == '+' else '<chr:695H5D200=100H'
    right = '>chr:305H200=495H' if strand == '+' else '<chr:495H200=305H'
    a = gaps.annotation_from_tsv(write_row('q1', f'ctg:0-200{strand}', f'chr:100-305{strand}', left), 1)
    b = gaps.annotation_from_tsv(write_row('q2', f'ctg:200-400{strand}', f'chr:305-505{strand}', right), 2)
    deletions, _ = gaps.discover_reference_gap_deletions([a,b], lift_map([a,b]), {'chr':(1000,0,1,1)}, 'sample')
    deletion, = deletions
    assert deletion.ref_coord == core.Coord('chr',300,305,'+')
    assert deletion.query_coord.start == deletion.query_coord.end == 200


def test_unresolved_query_gap_is_not_mistaken_for_a_deletion():
    a = gaps.annotation_from_tsv(write_row('q1','ctg:0-205+','chr:100-300+','>chr:100H200=5Iaaaaa700H'),1)
    b = gaps.annotation_from_tsv(write_row('q2','ctg:205-405+','chr:305-505+','>chr:305H200=495H'),2)
    deletions, stats = gaps.discover_reference_gap_deletions([a,b],lift_map([a,b]),{'chr':(1000,0,1,1)},'sample')
    assert deletions == []
    assert stats['positive_query_gaps_skipped'] == 1


def test_contig_end_exposed_by_trimming_is_not_an_internal_gap():
    a = gaps.annotation_from_tsv(write_row('q1','ctg:0-205+','chr:100-300+','>chr:100H200=5Iaaaaa700H'),1)
    tasks, stats = gaps.discover_gap_tasks([a],lift_map([a]),Reader('ctg','A'*205),{'chr':(1000,0,1,1)},'sample')
    assert tasks == []
    assert stats['internal_gaps'] == 0


def gap_flanks(query_gap, reference_gap, strand='+'):
    flank = 200
    reference_size = 2 * flank + reference_gap
    rows = []
    for index, (qstart, rstart) in enumerate((
        (0, 0), (flank + query_gap, flank + reference_gap),
    ), 1):
        r0, r1 = rstart, rstart + flank
        if strand == '-':
            r0, r1 = reference_size - r1, reference_size - r0
        cigar = core._format_interval_gcigar(
            '>' if strand == '+' else '<', 'chr', reference_size,
            r0, r1, (core.CigarOp(flank, '=', ''),),
        )
        rows.append(gaps.annotation_from_tsv('\t'.join((
            f'q{index}', 'ref', f'ctg:{qstart}-{qstart + flank}+',
            f'chr:{r0}-{r1}{strand}',
            f'ctg:{qstart}-{qstart + flank}+', f'chr:{r0}-{r1}{strand}',
            cigar,
        )), index))
    return rows, {'chr': (reference_size, 0, 1, 1)}


@pytest.mark.parametrize('strand', ['+', '-'])
def test_zero_query_gap_emits_deletion_without_overlapping_windows(strand):
    rows, reference_index = gap_flanks(0, 500, strand)
    deletions, stats = gaps.discover_reference_gap_deletions(
        rows, lift_map(rows), reference_index, 'sample',
    )
    deletion, = deletions
    assert deletion.query_coord == core.Coord('ctg', 200, 200, '+')
    assert deletion.ref_coord == core.Coord('chr', 200, 700, '+')
    assert stats['reference_deletion_bases'] == 500
    rendered = gaps.render_synthetic_deletion_or_warn(deletion, 900, 'test')
    assert rendered is not None
    operations = [op for segment in core.parse_reference_cigar_segments(
        rendered.split('\t')[6], deletion.query_name,
    ) for op in segment.ops if op.op != 'H']
    assert [(op.n, op.op) for op in operations] == [(500, 'D')]


@pytest.mark.parametrize('strand', ['+', '-'])
def test_zero_reference_gap_emits_only_insertion_without_alignment(strand, monkeypatch):
    sequence = 'ACgt' * 30
    rows, reference_index = gap_flanks(len(sequence), 0, strand)
    query = Reader('ctg', 'A' * 200 + sequence + 'A' * 200)
    reference = Reader('chr', 'A' * 400)
    tasks, stats = gaps.discover_gap_tasks(
        rows, lift_map(rows), query, reference_index, 'sample',
    )
    task, = tasks
    assert task.mode == 'pure-insertion'
    assert stats['query_insertion'] == 1
    def unexpected_alignment(*args, **kwargs):
        raise AssertionError('pure insertion must not invoke an aligner')
    monkeypatch.setattr(gaps, '_align_reference_flank_ops', unexpected_alignment)
    added = gaps.annotation_from_tsv(gaps.build_gap_row(task, query, reference), 3)
    assert added.query_coord == core.Coord('ctg', 200, 320, '+')
    assert added.reference_coord == core.Coord('chr', 200, 200, strand)
    operations = [op for segment in core.parse_reference_cigar_segments(
        added.graph_cigar, added.query_name,
    ) for op in segment.ops if op.op != 'H']
    assert [(op.n, op.op) for op in operations] == [(120, 'I')]


def test_zero_query_deletion_does_not_duplicate_already_represented_span():
    rows, reference_index = gap_flanks(0, 500)
    deletions, _ = gaps.discover_reference_gap_deletions(
        rows, lift_map(rows), reference_index, 'sample', [('chr', 250, 400)],
    )
    assert [(d.ref_coord.start, d.ref_coord.end) for d in deletions] == [(200, 250), (400, 700)]


@pytest.mark.parametrize('mismatch', ['query_contig', 'reference_chrom', 'strand'])
def test_zero_query_gap_requires_compatible_flanks(mismatch):
    rows, reference_index = gap_flanks(0, 500)
    if mismatch == 'query_contig':
        rows[1] = replace(rows[1], query_coord=core.Coord('ctg2', 200, 400, '+'))
    elif mismatch == 'reference_chrom':
        rows[1] = replace(rows[1], graph_cigar=rows[1].graph_cigar.replace('chr:', 'chr2:'))
        reference_index['chr2'] = reference_index['chr']
    else:
        rows[1] = replace(rows[1], graph_cigar=rows[1].graph_cigar.replace('>', '<'))
    deletions, _ = gaps.discover_reference_gap_deletions(rows, lift_map(rows), reference_index, 'sample')
    assert not deletions


def test_both_zero_gaps_emit_no_variant():
    rows, reference_index = gap_flanks(0, 0)
    tasks, _ = gaps.discover_gap_tasks(rows, lift_map(rows), Reader('ctg', 'A' * 400), reference_index, 'sample')
    deletions, _ = gaps.discover_reference_gap_deletions(rows, lift_map(rows), reference_index, 'sample')
    assert not tasks
    assert not deletions


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('selected_side', ['left', 'right'])
@pytest.mark.parametrize('query_gap', [0, 5])
def test_tandem_overlap_retains_duplicate_plus_query_gap(strand, selected_side, query_gap):
    rows, reference_index = gap_flanks(query_gap, -50, strand)
    lifts = lift_map(rows)
    lifts['q1'].right_extension = 'q2:+0' if selected_side == 'left' else 'q2:-0'
    lifts['q2'].left_extension = 'q1:-0' if selected_side == 'left' else 'q1:+0'
    query = Reader('ctg', 'ACgt' * 102)
    tasks, stats = gaps.discover_gap_tasks(rows, lifts, query, reference_index, 'sample')
    task, = tasks
    assert task.mode == 'tandem-duplication'
    assert task.selected_side == selected_side
    assert task.reference_gap_size == -50
    expected = (200, 250 + query_gap) if selected_side == 'left' else (150, 200 + query_gap)
    assert (task.insertion_start, task.insertion_end) == expected
    added = gaps.annotation_from_tsv(gaps.build_gap_row(task, query, Reader('chr', 'A' * 350)), 3)
    assert (added.query_coord.start, added.query_coord.end) == expected
    operations = [op for segment in core.parse_reference_cigar_segments(added.graph_cigar, added.query_name)
                  for op in segment.ops if op.op != 'H']
    assert [(op.n, op.op) for op in operations] == [(50 + query_gap, 'I')]
    assert stats['tandem_duplication'] == 1


@pytest.mark.parametrize('query_gap', [0, 5])
@pytest.mark.parametrize('payload_kind,limit,eligible', [
    ('uppercase', 56, True),
    ('uppercase', 50, False),
    ('lowercase', 551, True),
    ('lowercase', 500, False),
    ('ambiguous', 1_000_000, False),
])
def test_tandem_cutoff_checks_projected_copy_not_only_query_gap(query_gap, payload_kind, limit, eligible):
    rows, reference_index = gap_flanks(query_gap, -50)
    # The gap itself is all uppercase. Put the cost/ambiguity in the copy
    # projected from the right neighbor, beyond the uncovered query gap.
    copy = 'A' * 50 if payload_kind == 'uppercase' else 'a' * 50
    if payload_kind == 'ambiguous':
        copy = 'N' + 'A' * 49
    query = Reader('ctg', 'A' * (200 + query_gap) + copy + 'A' * 150)
    tasks, stats = gaps.discover_gap_tasks(
        rows, lift_map(rows), query, reference_index, 'sample', maximum_gap=limit,
    )
    assert bool(tasks) == eligible
    assert stats['tandem_duplication'] == int(eligible)
    assert stats['masked_or_large'] == int(not eligible)


def test_merged_row_ownership_slices_retain_correct_owner_names():
    row = gaps.annotation_from_tsv('\t'.join((
        'q1;q2', 'ref', 'ctg:0-400+', 'chr:100-500+',
        'ctg:0-400+', 'chr:100-500+', '>chr:100H400=500H',
    )), 1)
    lifts = {
        'q1': SimpleNamespace(locus=core.Coord('ctg', 0, 150, '+'), left_extension='0', right_extension='0'),
        'q2': SimpleNamespace(locus=core.Coord('ctg', 200, 400, '+'), left_extension='0', right_extension='0'),
    }
    owned, stats = gaps.select_annotations_for_final_ownership([row], lifts)
    assert [(r.query_name, r.query_coord.start, r.query_coord.end,
             r.reference_coord.start, r.reference_coord.end) for r in owned] == [
        ('q1', 0, 150, 100, 250), ('q2', 200, 400, 300, 500),
    ]
    assert stats['retained_bases'] == 350


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('query_gap,reference_gap,mode', [
    (5, 1005, 'bounded'),
    (5, 99_999, 'bounded'),
    (99_999, 5, 'bounded'),
    (99_999, 99_999, 'bounded'),
    (5, 100_000, 'bounded'),
    (100_000, 5, 'bounded'),
    (5, 999_999, 'bounded'),
    (999_999, 5, 'bounded'),
    (999_999, 999_999, 'bounded'),
    (5, 1_000_000, 'bounded'),
    (1_000_000, 5, 'bounded'),
    (999_999, 1_000_000, 'bounded'),
    (1_000_000, 1_000_000, 'bounded'),
])
def test_two_sided_gaps_use_the_maximum_gap_limit_on_smaller_gap(
    strand, query_gap, reference_gap, mode,
):
    rows, reference_index = gap_flanks(query_gap, reference_gap, strand)
    query = Reader('ctg', 'A' * (400 + query_gap))
    # One limit (--maximum-gap, here 2 Mb; default 500 kb) bounds eligibility and the
    # two-sided alignment: every eligible same-reference gap is two-sided.
    tasks, stats = gaps.discover_gap_tasks(
        rows, lift_map(rows), query, reference_index, 'sample',
        maximum_gap=2_000_000,
    )
    task, = tasks
    assert task.mode == mode
    assert task.reference_gap_size == reference_gap
    assert stats['bounded_reference'] == int(mode == 'bounded')
    if mode == 'bounded':
        reference = Reader('chr', 'A' * (400 + reference_gap))
        assert gaps._reference_window(task, reference, 100, 10_000) == (
            'chr', 100, 300 + reference_gap, strand,
        )
        assert gaps._query_window(task, query, 100) == (
            100, 300 + query_gap, 100, 100,
        )


@pytest.mark.parametrize('sequence,eligible', [
    ('a' * 10 + 'N' * 190, False),
    ('a' * 11 + 'N' * 189, False),
    ('a' * 20 + 'N' * 980, False),
    ('a' * 21 + 'N' * 979, False),
    ('A' * 100 + 'N' * 100, False),
    ('A' * 101 + 'N' * 99, False),
    ('NnRrYy' * 100, False),
    ('N' * 99, False),  # No short-gap exception for ambiguity.
    ('A' * 100, True),  # No minimum count threshold.
    ('a' * 99_999, True),
    ('a' * 100_000, False),
    ('a' * 999_999, False),
    ('A' * 999_999, True),
    ('A' * 9 + 'a' * 99_999, True),
    ('A' * 10 + 'a' * 99_999, False),
    ('A' * 1_000_000, False),
    ('a' * 1_000_000, False),
])
def test_gap_discovery_uses_weighted_lowercase_eligibility(sequence, eligible):
    rows, reference_index = gap_flanks(len(sequence), 500)
    query = Reader('ctg', 'A' * 200 + sequence + 'A' * 200)
    # The rule is shown at a 1 Mb limit (--maximum-gap 1000000; the default
    # is 500 kb since 2026-11-17).
    assert gaps.DEFAULT_MAXIMUM_GAP == 500_000
    tasks, stats = gaps.discover_gap_tasks(
        rows, lift_map(rows), query, reference_index, 'sample',
        maximum_gap=1_000_000,
    )
    assert len(tasks) == int(eligible)
    assert stats['masked_or_large'] == int(not eligible)
    if eligible:
        assert tasks[0].mode == 'bounded'
        assert tasks[0].end - tasks[0].start == len(sequence)


def test_gap_cost_counts_each_lowercase_canonical_base_ten_times():
    assert gaps.gap_sequence_cost('ACGTacgt') == 44


@pytest.mark.parametrize('ambiguous', list('NnRrYySsWwKkMmBbDdHhVv-'))
def test_single_ambiguous_base_rejects_even_short_gap(ambiguous):
    cost = gaps.gap_sequence_cost('ACGTacgt' + ambiguous)
    assert cost == float('inf')
    assert not gaps.gap_is_eligible(9, cost)


@pytest.mark.parametrize('mismatch', ['query_contig', 'reference_chrom', 'strand'])
def test_two_sided_gap_requires_compatible_flanks(mismatch):
    rows, reference_index = gap_flanks(5, 1005)
    query = Reader('ctg', 'A' * 405)
    if mismatch == 'query_contig':
        rows[1] = replace(rows[1], query_coord=core.Coord('ctg2', 205, 405, '+'))
        query.index['ctg2'] = query.index['ctg']
    elif mismatch == 'reference_chrom':
        rows[1] = replace(rows[1], graph_cigar=rows[1].graph_cigar.replace('chr:', 'chr2:'))
        reference_index['chr2'] = reference_index['chr']
    else:
        rows[1] = replace(rows[1], graph_cigar=rows[1].graph_cigar.replace('>', '<'))
    tasks, stats = gaps.discover_gap_tasks(
        rows, lift_map(rows), query, reference_index, 'sample',
    )
    assert stats['bounded_reference'] == 0
    assert all(task.mode != 'bounded' for task in tasks)


@pytest.mark.parametrize('deletion_side', ['left', 'right'])
@pytest.mark.parametrize('strand', ['+', '-'])
def test_two_sided_alignment_recovers_large_deletion_next_to_small_query_gap(
    deletion_side, strand,
):
    rng = random.Random(42)
    sequence = lambda size: ''.join(rng.choices('ACGT', k=size))
    left, deleted, surviving, right = (sequence(size) for size in (200, 1000, 5, 200))
    reference_gap = deleted + surviving if deletion_side == 'left' else surviving + deleted
    reference_sequence = left + reference_gap + right
    if strand == '-':
        reference_sequence = core.revcomp(reference_sequence)
    reference = Reader('chr', reference_sequence)
    query = Reader('ctg', left + surviving + right)
    rows, reference_index = gap_flanks(5, 1005, strand)
    tasks, _ = gaps.discover_gap_tasks(
        rows, lift_map(rows), query, reference_index, 'sample',
    )
    task, = tasks
    assert task.mode == 'bounded'
    added = gaps.annotation_from_tsv(gaps.build_gap_row(task, query, reference), 3)
    operations = [op for segment in core.parse_reference_cigar_segments(
        added.graph_cigar, added.query_name,
    ) for op in segment.ops]
    assert sum(op.n for op in operations if op.op == 'D') == 1000
    assert not any(op.op in {'I', 'X'} for op in operations)
    assert sum(op.n for op in operations if op.op == '=') == 5
    assert added.query_coord == core.Coord('ctg', 200, 205, '+')
    assert added.reference_coord == core.Coord('chr', 200, 1205, strand)
    duplicates, _ = gaps.discover_reference_gap_deletions(
        [*rows, added], lift_map(rows), reference_index, 'sample',
    )
    assert duplicates == []


@pytest.mark.parametrize('strand', ['+', '-'])
def test_two_sided_matching_gap_does_not_create_a_deletion(strand):
    rows, reference_index = gap_flanks(1005, 1005, strand)
    rng = random.Random(43)
    sequence = ''.join(rng.choices('ACGT', k=1405))
    query = Reader('ctg', sequence)
    reference = Reader('chr', sequence if strand == '+' else core.revcomp(sequence))
    tasks, _ = gaps.discover_gap_tasks(
        rows, lift_map(rows), query, reference_index, 'sample',
    )
    task, = tasks
    added = gaps.annotation_from_tsv(gaps.build_gap_row(task, query, reference), 3)
    operations = [op for segment in core.parse_reference_cigar_segments(
        added.graph_cigar, added.query_name,
    ) for op in segment.ops if op.op != 'H']
    assert operations == [core.CigarOp(1005, '=', '')]
    deletions, _ = gaps.discover_reference_gap_deletions(
        [*rows, added], lift_map(rows), reference_index, 'sample',
    )
    assert deletions == []
