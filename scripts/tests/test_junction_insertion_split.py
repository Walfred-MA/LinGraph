"""A PRIMARY row's edge insertion goes to the elected INSERTION row beside it."""
import sys
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import fill_graphcigartoref_gaps as gaps  # noqa: E402
import graphcigartoref as core  # noqa: E402
import graphreftovcf  # noqa: E402
import pseudolinear_assignments as pl  # noqa: E402


def owner(query_strand="+", reference_strand=">", line=1):
    return SimpleNamespace(
        query_strand=query_strand, reference_strand=reference_strand,
        source_query_name="q", query_name="q", reference_name="ref",
        op="ALIGNMENT", source_line=f"line:{line}", region_tier="owned",
        trimmed=False, encoded=False, lift_stage=1, secondary_lift=False,
        lift_kind="location", lift_role="main", resurrected_lift=False,
        score=0.0, priority=(line,),
    )


def row(kind, start, end, cigar, reference, strand="+", direction=">", line=1):
    path, reference_start, reference_end = reference
    return {
        "kind": kind, "query_contig": "q", "query_start": start,
        "query_end": end, "query_strand": strand,
        "reference_path": path, "reference_start": reference_start,
        "reference_end": reference_end, "reference_strand": direction,
        "alternative_path": ".", "alternative_start": ".",
        "alternative_end": ".", "alternative_strand": ".",
        "anchor": reference_start if kind == "INSERTION" else ".",
        "dependency": ".", "operation": "ALIGNMENT", "encoded": False,
        "interval": owner(strand, direction, line), "alignment_cigar": cigar,
        "pa_name": "", "region_tier": "owned", "lift_stage": 1,
        "secondary_lift": False, "resurrected_lift": False, "pa_path": "pri",
    }


def joined(first, second):
    """Concatenate two CIGAR slices in CIGAR order (one main segment)."""
    left = core.parse_reference_cigar_segments(first, "q")
    right = core.parse_reference_cigar_segments(second, "q")
    a, b = left[-1], right[0]
    body = [op for op in a.ops if op.op != "H"] + [op for op in b.ops if op.op != "H"]
    merged = core._format_interval_gcigar(
        a.direction, a.path, a.path_len, min(a.start, b.start),
        max(a.end, b.end), body,
    )
    return core.format_reference_cigar_segments(
        left[:-1] + core.parse_reference_cigar_segments(merged, "q") + right[1:],
    )


def spans(rows):
    return [(r["kind"], r["query_start"], r["query_end"],
             r["reference_start"], r["reference_end"]) for r in rows]


def walked(rows, source):
    """The CIGAR graphreftovcf calls for one source's pieces: sorted and
    checked for continuity as in parse_pseudolinear_row_events."""
    pieces = sorted((
        dict(q0=r["query_start"], q1=r["query_end"], r0=r["reference_start"],
             r1=r["reference_end"], strand=r["query_strand"],
             direction=r["reference_strand"], cigar=r["alignment_cigar"])
        for r in rows if r["interval"] is source
    ), key=lambda p: (p["q0"] if p["strand"] == "+" else -p["q1"],
                      p["q1"] if p["strand"] == "+" else -p["q0"],
                      p["r0"] if p["direction"] == ">" else -p["r1"]))
    for previous, piece in zip(pieces, pieces[1:]):
        forward = previous["strand"] == "+"
        assert (previous["q1"] if forward else previous["q0"]) == (
            piece["q0"] if forward else piece["q1"])
        assert (previous["r1"] if previous["direction"] == ">" else previous["r0"]) == (
            piece["r0"] if piece["direction"] == ">" else piece["r1"])
    return graphreftovcf._merge_report_cigars_for_elected_run(
        pieces, "chrT", pieces[0]["direction"], SimpleNamespace(start=0, end=1000),
    )


def test_vcf_step_walks_the_split_pieces_as_the_original_row():
    # PRIMARY at query 10-62; INSERTION rows at 0-10 and/or 62-70.
    cases = [
        ("+", ">", ">chrT:100H50=2Igg850H", (100, 150), [(62, 70, 150)]),
        ("+", ">", ">chrT:100H3Iacg49=851H", (100, 149), [(0, 10, 100)]),
        ("-", ">", ">chrT:100H50=2Igg850H", (100, 150), [(0, 10, 150)]),
        ("+", "<", "<chrT:100H50=2Igg850H", (850, 900), [(62, 70, 850)]),
        ("+", ">", ">chrT:100H3Iacg47=2Igg853H", (100, 147),
         [(0, 10, 100), (62, 70, 147)]),
    ]
    for strand, direction, original, (start, end), neighbors in cases:
        primary = row("PRIMARY", 10, 62, original, ("chrT", start, end),
                      strand=strand, direction=direction)
        rows = [primary] + [
            row("INSERTION", q0, q1, core._format_interval_gcigar(
                direction, "chrT", 1000, point, point,
                [core.CigarOp(q1 - q0, "I", "a" * (q1 - q0))],
            ), ("chrT", point, point), strand=strand, direction=direction, line=2)
            for q0, q1, point in neighbors
        ]
        source = primary["interval"]
        before = walked(rows, source)
        pl._split_junction_insertions(rows)
        assert len(rows) == 1 + 2 * len(neighbors)
        assert walked(rows, source) == before


def test_trailing_insertion_moves_to_the_next_insertion_row():
    original = ">chrT:100H50=2Igg850H"
    rows = [
        row("PRIMARY", 0, 52, original, ("chrT", 100, 150)),
        row("INSERTION", 52, 80, ">chrT:150H28Iaaaaaaaaaaaaaaaaaaaaaaaaaaaa850H",
            ("chrT", 150, 150), line=2),
    ]
    pl._split_junction_insertions(rows)
    assert spans(rows) == [
        ("PRIMARY", 0, 50, 100, 150),
        ("INSERTION", 52, 80, 150, 150),
        ("INSERTION", 50, 52, 150, 150),
    ]
    primary, _insertion, moved = rows
    assert primary["alignment_cigar"] == ">chrT:100H50=850H"
    assert moved["alignment_cigar"] == ">chrT:150H2Igg850H"
    assert moved["anchor"] == 150 and moved["interval"] is primary["interval"]
    assert joined(primary["alignment_cigar"], moved["alignment_cigar"]) == original


def test_leading_insertion_moves_to_the_previous_insertion_row():
    original = ">chrT:100H3Iacg50=850H"
    rows = [
        row("INSERTION", 0, 10, ">chrT:100H10Iaaaaaaaaaa900H",
            ("chrT", 100, 100), line=2),
        row("PRIMARY", 10, 63, original, ("chrT", 100, 150)),
    ]
    pl._split_junction_insertions(rows)
    assert spans(rows) == [
        ("INSERTION", 0, 10, 100, 100),
        ("PRIMARY", 13, 63, 100, 150),
        ("INSERTION", 10, 13, 100, 100),
    ]
    assert rows[1]["alignment_cigar"] == ">chrT:100H50=850H"
    assert joined(rows[2]["alignment_cigar"], rows[1]["alignment_cigar"]) == original


def test_reverse_query_strand_trailing_insertion_is_the_physical_left_edge():
    # On '-' the CIGAR walks the query from its end: its last bases are the
    # physical left edge, next to an INSERTION that ends there.
    rows = [
        row("INSERTION", 0, 10, ">chrT:150H10Iaaaaaaaaaa850H",
            ("chrT", 150, 150), strand="-", line=2),
        row("PRIMARY", 10, 62, ">chrT:100H50=2Igg850H", ("chrT", 100, 150),
            strand="-"),
    ]
    pl._split_junction_insertions(rows)
    assert spans(rows) == [
        ("INSERTION", 0, 10, 150, 150),
        ("PRIMARY", 12, 62, 100, 150),
        ("INSERTION", 10, 12, 150, 150),
    ]


def test_reverse_reference_trailing_insertion_sits_at_the_reference_start():
    original = "<chrT:100H50=2Igg850H"
    segment, = core.parse_reference_cigar_segments(original, "q")
    rows = [
        row("PRIMARY", 0, 52, original, ("chrT", segment.start, segment.end),
            direction="<"),
        row("INSERTION", 52, 60, f"<chrT:150H8Iaaaaaaaa{segment.start}H",
            ("chrT", segment.start, segment.start), direction="<", line=2),
    ]
    pl._split_junction_insertions(rows)
    assert spans(rows)[0] == ("PRIMARY", 0, 50, segment.start, segment.end)
    assert spans(rows)[2] == ("INSERTION", 50, 52, segment.start, segment.start)
    assert joined(rows[0]["alignment_cigar"], rows[2]["alignment_cigar"]) == original


def test_rows_stay_without_a_matching_insertion_neighbor():
    cases = [
        # no INSERTION row beside the edge
        [row("PRIMARY", 0, 52, ">chrT:100H50=2Igg850H", ("chrT", 100, 150)),
         row("PRIMARY", 52, 80, ">chrT:150H28=822H", ("chrT", 150, 178), line=2)],
        # INSERTION at another reference point
        [row("PRIMARY", 0, 52, ">chrT:100H50=2Igg850H", ("chrT", 100, 150)),
         row("INSERTION", 52, 60, ">chrT:400H8Iaaaaaaaa600H", ("chrT", 400, 400),
             line=2)],
        # INSERTION on the other query strand
        [row("PRIMARY", 0, 52, ">chrT:100H50=2Igg850H", ("chrT", 100, 150)),
         row("INSERTION", 52, 60, ">chrT:150H8Iaaaaaaaa850H", ("chrT", 150, 150),
             strand="-", line=2)],
        # edge insertion behind a deletion, not an aligned base
        [row("PRIMARY", 0, 52, ">chrT:100H50=3D2Igg847H", ("chrT", 100, 153)),
         row("INSERTION", 52, 60, ">chrT:153H8Iaaaaaaaa847H", ("chrT", 153, 153),
             line=2)],
        # sequence-source (alternative) INSERTION
        [row("PRIMARY", 0, 52, ">chrT:100H50=2Igg850H", ("chrT", 100, 150)),
         dict(row("INSERTION", 52, 60, ">chrT:150H8Iaaaaaaaa850H",
                  ("chrT", 150, 150), line=2), alternative_path="chrA")],
    ]
    for rows in cases:
        before = [dict(item) for item in rows]
        pl._split_junction_insertions(rows)
        assert rows == before


def test_finished_rows_number_the_new_row_last_and_gapfill_cuts_before_it(tmp_path):
    rows = [
        row("PRIMARY", 0, 52, ">chrT:100H50=2Igg850H", ("chrT", 100, 150)),
        row("INSERTION", 52, 80, ">chrT:150H28Iaaaaaaaaaaaaaaaaaaaaaaaaaaaa850H",
            ("chrT", 150, 150), line=2),
        row("PRIMARY", 80, 120, ">chrT:600H40=360H", ("chrT", 600, 640), line=3),
    ]
    rows = pl._finish_assignment_rows(rows, [], [])
    assert [(r["assignment_id"], r["kind"], r["query_start"]) for r in rows] == [
        ("A1", "PRIMARY", 0), ("A2", "INSERTION", 52), ("A3", "PRIMARY", 80),
        ("A4", "INSERTION", 50),
    ]
    # Both insertion rows form one bracketed group between the flanks.
    assert rows[1]["insertion_group"] == rows[3]["insertion_group"] != "."
    table = tmp_path / "pl.tsv"
    pl.write_rows(str(table), rows)
    found, stats = gaps.elected_map_deletions(
        str(table), {"chrT": (1000, 0, 0, 0)}, "S_h1",
    )
    assert [(d.query_coord.start, d.ref_coord.start, d.ref_coord.end)
            for d, _left in found] == [(50, 150, 600)]
    assert stats["insertion_joined_gaps"] == 1
