"""Consecutive source-locus insertion pieces without a position are joined into
one insertion between their PRIMARY flanks (dup_group C<n>, PACLASS consecutivedup).
This query walk is switched off by default (pseudolinear_assignments.PLACE_BY_QUERY_WALK)."""
import sys
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pytest  # noqa: E402

import graphreftovcf  # noqa: E402
import pseudolinear_assignments as pl  # noqa: E402


@pytest.fixture(autouse=True)
def query_walk_on(monkeypatch):
    """The walk is off by default (pieces take GenomeLift's placement); these
    tests cover it."""
    monkeypatch.setattr(pl, "PLACE_BY_QUERY_WALK", True)


def owner(query_strand="+", reference_strand=">", line=1):
    return SimpleNamespace(
        query_strand=query_strand, reference_strand=reference_strand,
        source_query_name="q", query_name="q", reference_name="ref",
        op="ALIGNMENT", source_line=f"line:{line}", region_tier="owned",
        trimmed=False, encoded=False, lift_stage=1, secondary_lift=False,
        lift_kind="location", lift_role="main", resurrected_lift=False,
        score=0.0, priority=(line,),
    )


def row(kind, start, end, reference=None, source=None, pa_name="", secondary=False, line=1, contig="q"):
    path, reference_start, reference_end = reference or (".", ".", ".")
    source_path, source_start, source_end = source or (".", ".", ".")
    return {
        "kind": kind, "query_contig": contig, "query_start": start, "query_end": end,
        "query_strand": "+", "reference_path": path, "reference_start": reference_start,
        "reference_end": reference_end, "reference_strand": ">" if reference else ".",
        "alternative_path": source_path, "alternative_start": source_start,
        "alternative_end": source_end, "alternative_strand": "+" if source else ".",
        "anchor": ".", "dependency": ".", "operation": "ALIGNMENT", "encoded": False,
        "interval": owner(line=line), "alignment_cigar": ".", "pa_name": pa_name,
        "region_tier": "owned", "lift_stage": 1, "secondary_lift": secondary,
        "resurrected_lift": False, "pa_path": "alt" if source else "pri",
    }


def primary(start, end, reference_start, line):
    return row("PRIMARY", start, end, ("chrT", reference_start, reference_start + end - start), line=line)


def piece(start, end, source_start, name, line):
    return row("INSERTION", start, end, source=("chrT", source_start, source_start + end - start),
               pa_name=name, line=line)


def groups(rows):
    return [(r["query_start"], r["query_end"], r.get("dup_group"), r["reference_path"],
             r["reference_start"], r["reference_end"]) for r in rows if r["kind"] == "INSERTION"]


def test_consecutive_pieces_between_primary_flanks_are_one_group():
    rows = [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2), piece(150, 230, 7000, "paB", 3),
            primary(230, 330, 1100, 4)]
    pl.resolve_insertion_anchors(rows)
    assert groups(rows) == [
        (100, 150, "C1:q:100-230", "chrT", 1100, 1100),
        (150, 230, "C1:q:100-230", "chrT", 1100, 1100),
    ]
    # the two pieces are one bracketed insertion at the flanks' shared edge
    assert {r.get("insertion_group") for r in rows if r["kind"] == "INSERTION"} == {"C1:q:100-230"}
    assert all(r["insertion_anchor_start"] == r["insertion_anchor_end"] == 1100
               for r in rows if r["kind"] == "INSERTION")
    assert all(graphreftovcf._is_consecutive_dup_group(r["dup_group"]) for r in rows if r["kind"] == "INSERTION")


def test_a_reference_gap_between_the_flanks_is_not_replaced():
    # The group is a pure insertion at the left flank's edge; the reference
    # between the flanks is left to the elected-map deletions.
    rows = [primary(0, 100, 1000, 1), piece(100, 160, 5000, "paA", 2), primary(160, 260, 1400, 3)]
    pl.resolve_insertion_anchors(rows)
    assert groups(rows) == [(100, 160, "C1:q:100-160", "chrT", 1100, 1100)]
    member = rows[1]
    assert (member["insertion_anchor_start"], member["insertion_anchor_end"]) == (1100, 1100)


def test_nothing_is_placed_without_a_frontier_or_onto_another_template():
    cases = [
        # unmapped query before the pieces: no frontier
        [primary(0, 80, 1000, 1), row("UNMAPPED", 80, 100, line=2), piece(100, 150, 5000, "paA", 3),
         primary(150, 250, 1100, 4)],
        # contig end
        [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2)],
        # the walk continues on another template
        [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2),
         row("PRIMARY", 150, 250, ("chrU", 1100, 1200), line=3)],
        # a break in the query intervals (query sequence no row describes)
        [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2), primary(170, 270, 1100, 3)],
    ]
    for rows in cases:
        pl.resolve_insertion_anchors(rows)
        assert groups(rows) == [(100, 150, None, ".", ".", ".")], rows


def test_pieces_followed_by_unmapped_sequence_are_placed_at_the_frontier():
    """Only the mapped block before them says where they are: it is trusted
    alone. The pieces after the unmapped sequence have no frontier."""
    rows = [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2), piece(150, 180, 7000, "paB", 3),
            row("UNMAPPED", 180, 200, line=4), piece(200, 260, 8000, "paC", 5), primary(260, 360, 1100, 6)]
    pl.resolve_insertion_anchors(rows)
    assert groups(rows) == [
        (100, 150, "C1:q:100-180", "chrT", 1100, 1100),
        (150, 180, "C1:q:100-180", "chrT", 1100, 1100),
        (200, 260, None, ".", ".", "."),
    ]
    # no mapped block after the group: it is located by its own point
    assert all(r.get("insertion_group") in (None, "", ".") for r in rows[1:3])
    # the unmapped row stays what it is
    assert rows[3]["kind"] == "UNMAPPED" and rows[3]["reference_path"] == "."


def test_a_source_piece_over_unmapped_sequence_of_the_location_layer_is_not_placed():
    """The sequence-source layer describes query sequence the location layer
    calls unmapped: two rows on one interval. The pieces before it are
    followed by unmapped sequence; the piece on it stays unplaced."""
    for unmapped_first in (False, True):
        over = piece(150, 200, 9000, "paZ", 3)
        under = row("UNMAPPED", 150, 200, line=4)
        middle = [under, over] if unmapped_first else [over, under]
        rows = [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2)] + middle + [primary(200, 300, 1100, 5)]
        pl.resolve_insertion_anchors(rows)
        found = {(g[0], g[1]): g[2:] for g in groups(rows)}
        assert found[100, 150] == ("C1:q:100-150", "chrT", 1100, 1100), rows
        assert found[150, 200] == (None, ".", ".", "."), rows


def test_the_frontier_is_used_however_far_the_walk_resumes_on_the_same_template():
    rows = [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2), primary(150, 250, 900000, 3)]
    pl.resolve_insertion_anchors(rows)
    assert groups(rows) == [(100, 150, "C1:q:100-150", "chrT", 1100, 1100)]


def placed_insertion(start, end, point, line, source=None, path="chrT"):
    made = row("INSERTION", start, end, (path, point, point), source=source, line=line)
    made["anchor"] = point
    return made


def test_insertions_without_a_source_at_the_frontier_point_join_the_pieces_they_touch():
    """insertion | piece | piece | insertion, all between two mapped blocks:
    one insertion, not three lines at one point."""
    rows = [primary(0, 100, 1000, 1), placed_insertion(100, 120, 1100, 2), piece(120, 160, 5000, "paA", 3),
            piece(160, 200, 7000, "paB", 4), placed_insertion(200, 210, 1100, 5), primary(210, 310, 1100, 6)]
    pl.resolve_insertion_anchors(rows)
    assert groups(rows) == [(start, end, "C1:q:100-210", "chrT", 1100, 1100)
                            for start, end in ((100, 120), (120, 160), (160, 200), (200, 210))]


def test_the_frontier_can_be_a_placed_source_insertion_and_the_end_any_such_row():
    before = placed_insertion(100, 120, 1100, 2, source=("chrT", 3000, 3020))
    after = placed_insertion(200, 210, 1100, 5, source=("chrT", 3500, 3510))
    rows = [primary(0, 100, 1000, 1), before, piece(120, 160, 5000, "paA", 3), piece(160, 200, 7000, "paB", 4),
            after, primary(210, 310, 1100, 6)]
    pl.resolve_insertion_anchors(rows)
    assert [g for g in groups(rows) if g[2]] == [
        (120, 160, "C1:q:120-200", "chrT", 1100, 1100),
        (160, 200, "C1:q:120-200", "chrT", 1100, 1100),
    ]


def test_an_unplaced_insertion_without_a_source_between_the_pieces_joins_their_insertion():
    """piece | unplaced sequence without a source locus | piece is one run of
    unplaced sequence: one insertion at the frontier, not two lines there."""
    plain = row("INSERTION", 150, 170, line=3)
    rows = [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2), plain, piece(170, 230, 7000, "paB", 4),
            primary(230, 330, 1100, 5)]
    pl.resolve_insertion_anchors(rows)
    assert groups(rows) == [
        (100, 150, "C1:q:100-230", "chrT", 1100, 1100),
        (150, 170, "C1:q:100-230", "chrT", 1100, 1100),
        (170, 230, "C1:q:100-230", "chrT", 1100, 1100),
    ]
    members = [r for r in rows if r["kind"] == "INSERTION"]
    assert {r["insertion_group"] for r in members} == {"C1:q:100-230"}
    assert all(r["insertion_anchor_start"] == r["insertion_anchor_end"] == 1100 for r in members)


def test_an_unplaced_insertion_without_a_source_next_to_the_pieces_joins_them_on_either_side():
    for rows in (
        [primary(0, 100, 1000, 1), row("INSERTION", 100, 120, line=2), piece(120, 180, 5000, "paA", 3),
         primary(180, 280, 1100, 4)],
        [primary(0, 100, 1000, 1), piece(100, 160, 5000, "paA", 2), row("INSERTION", 160, 180, line=3),
         primary(180, 280, 1100, 4)],
    ):
        pl.resolve_insertion_anchors(rows)
        assert [g[2:] for g in groups(rows)] == [("C1:q:100-180", "chrT", 1100, 1100)] * 2, rows


def test_unplaced_insertions_without_a_source_and_no_piece_beside_them_are_not_grouped():
    # No source-locus piece in the run: the usual neighbour rule, as before.
    rows = [primary(0, 100, 1000, 1), row("INSERTION", 100, 120, line=2), row("INSERTION", 120, 150, line=3),
            primary(150, 250, 1100, 4)]
    pl.resolve_insertion_anchors(rows)
    assert all(r.get("dup_group") in (None, "", ".") for r in rows)
    assert [(g[3], g[4], g[5]) for g in groups(rows)] == [("chrT", 1100, 1100)] * 2


def test_an_insertion_inside_a_copy_carries_the_source_coordinate_and_does_not_cut_or_move_the_run():
    """HG00097_h1, NC_060925.1:16459020: a copy aligned to its source locus
    (source 5000-5050, then 5050-5110) with inserted bases in the middle. The
    inserted bases' own point (5050) is a coordinate of the source locus. It
    cut the run in two and put the second piece at 5050; all three are one
    insertion at the frontier."""
    inside = placed_insertion(150, 170, 5050, 3)
    rows = [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2), inside, piece(170, 230, 5050, "paA", 4),
            primary(230, 330, 1100, 5)]
    pl.resolve_insertion_anchors(rows)
    assert groups(rows) == [(start, end, "C1:q:100-230", "chrT", 1100, 1100)
                            for start, end in ((100, 150), (150, 170), (170, 230))]
    assert inside["anchor"] == 1100
    # also when that point is on another reference path
    other = placed_insertion(150, 170, 77, 3, path="chrU")
    rows = [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2), other, piece(170, 230, 5050, "paA", 4),
            primary(230, 330, 1100, 5)]
    pl.resolve_insertion_anchors(rows)
    assert {g[2:] for g in groups(rows)} == {("C1:q:100-230", "chrT", 1100, 1100)}


def test_a_placed_source_insertion_between_the_pieces_keeps_them_separate():
    # The sequence in between has a source locus and a position of its own.
    placed = placed_insertion(150, 170, 1100, 3, source=("chrT", 3000, 3020))
    rows = [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2), placed, piece(170, 230, 7000, "paB", 4),
            primary(230, 330, 1100, 5)]
    pl.resolve_insertion_anchors(rows)
    found = {(g[0], g[1]): g[2:] for g in groups(rows)}
    assert found[100, 150] == ("C1:q:100-150", "chrT", 1100, 1100)
    assert found[170, 230] == ("C2:q:170-230", "chrT", 1100, 1100)
    assert placed.get("dup_group") in (None, "", ".")


def test_a_placed_insertion_without_a_source_and_no_piece_beside_it_keeps_its_point():
    alone = placed_insertion(100, 120, 5050, 2)
    rows = [primary(0, 100, 1000, 1), alone, primary(120, 220, 1100, 3)]
    pl.resolve_insertion_anchors(rows)
    assert groups(rows)[0][:6] == (100, 120, None, "chrT", 5050, 5050)


def test_a_placed_insertion_without_a_source_is_not_a_frontier_and_not_the_end_of_a_run():
    # Its point never stands in for a mapped block: with no mapped block
    # before the run nothing is placed and the insertion keeps its own point.
    inside = placed_insertion(150, 170, 5050, 3)
    rows = [row("UNMAPPED", 120, 150, line=1), inside, piece(170, 230, 5050, "paA", 4), primary(230, 330, 1100, 5)]
    pl.resolve_insertion_anchors(rows)
    assert all(r.get("dup_group") in (None, "", ".") for r in rows), rows
    assert (inside["reference_start"], inside["reference_end"]) == (5050, 5050)
    assert rows[2]["reference_path"] == "."


def test_a_run_with_inserted_bases_inside_followed_by_unmapped_sequence_is_one_insertion():
    # HG00097_h1 NC_060925.1:16459020 (57.8 kb + 2.5 kb + 1.4 kb, then 587 bp unmapped)
    inside = placed_insertion(150, 170, 5050, 3)
    rows = [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2), inside, piece(170, 230, 5050, "paA", 4),
            row("UNMAPPED", 230, 260, line=5), primary(260, 360, 1100, 6)]
    pl.resolve_insertion_anchors(rows)
    assert groups(rows) == [(start, end, "C1:q:100-230", "chrT", 1100, 1100)
                            for start, end in ((100, 150), (150, 170), (170, 230))]


def test_validated_duplicated_pas_keep_their_duplication_group():
    rows = [primary(0, 100, 1000, 1),
            row("INSERTION", 100, 150, source=("chrT", 5000, 5050), pa_name="paA", secondary=True, line=2),
            primary(150, 250, 1100, 3)]
    pl.resolve_insertion_anchors(rows)
    (_start, _end, group, path, start, end), = groups(rows)
    assert group.startswith("D1:") and (path, start, end) == ("chrT", 1100, 1100)
    assert not graphreftovcf._is_consecutive_dup_group(group)


def test_a_duplication_group_is_a_pure_insertion_and_does_not_replace_the_gap():
    """The reference between a duplication group's flanks (1100-5000 here) is
    left to the elected-map deletions: claiming it removed reference mapped
    elsewhere and hid the deletion lines the header still listed."""
    def dup(start, end, source_start, name, line):
        return row("INSERTION", start, end, source=("chrT", source_start, source_start + end - start),
                   pa_name=name, secondary=True, line=line)
    rows = [primary(0, 100, 1000, 1), dup(100, 150, 5000, "paA", 2), dup(150, 230, 7000, "paB", 3),
            primary(230, 330, 5000, 4)]
    pl.resolve_insertion_anchors(rows)
    assert groups(rows) == [
        (100, 150, "D1:q:100-230", "chrT", 1100, 1100),
        (150, 230, "D1:q:100-230", "chrT", 1100, 1100),
    ]
    for member in rows[1:3]:
        assert (member["insertion_group"], member["insertion_anchor_path"],
                member["insertion_anchor_start"], member["insertion_anchor_end"]) == (
                    "D1:q:100-230", "chrT", 1100, 1100)


def test_pieces_with_a_position_of_their_own_are_left_alone():
    placed = row("INSERTION", 100, 150, ("chrT", 1100, 1100), source=("chrT", 5000, 5050), pa_name="paA", line=2)
    placed["anchor"] = 1100
    rows = [primary(0, 100, 1000, 1), placed, primary(150, 250, 1100, 3)]
    pl.resolve_insertion_anchors(rows)
    assert rows[1].get("dup_group") in (None, "", ".")
