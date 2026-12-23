"""Query sequence no alignment row describes takes the reference point
GenomeLift gave its PA by anchors (INSERTION rows, dup_group L<n>, PACLASS
anchorplaced). Nothing is placed where GenomeLift gave no point."""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import graphreftovcf  # noqa: E402
import pseudolinear_assignments as pl  # noqa: E402
from test_consecutive_source_groups import piece, primary, row  # noqa: E402


def lift_row(name, assembly, location, sequence=".", kind="Novel", stage="2"):
    fields = [name, ".", assembly, ".", ".", "0.1", kind, ".", "", "", ".", ".", "0", "0",
              stage, "primary", location, sequence]
    return "\t".join(fields) + "\n"


def place(name, start, end, point, path="chrT", strand="+", contig="q", query_strand="+"):
    return pl.LiftPlace(name, pl.core.parse_coord(f"{contig}:{start}-{end}{query_strand}"),
                        path, point, point, strand, 2)


def finished(rows):
    pl.resolve_insertion_anchors(rows)
    for index, item in enumerate(rows, 1):
        item["assignment_id"] = f"A{index}"
        item["alignment_cigar"] = "x"
    return rows


def spans(rows, kind):
    return sorted((r["query_start"], r["query_end"]) for r in rows if r["kind"] == kind)


def test_only_anchor_placements_without_a_reference_piece_or_a_sequence_mapping_are_read(tmp_path):
    first = tmp_path / "lift.tsv"
    first.write_text(
        "allelename\tbest\tasm\n"
        + lift_row("g1_S_h1_01", "q:100-200+", "primary|.|chrT:5000-5000+|anchor,source=col10,cov=0.000")
        + lift_row("g2_S_h1_01", "q:300-400-", "primary|.|chrT:7000-9000-|anchor,source=col10,cov=0.000")
        + lift_row("g3_S_h1_01", "q:500-600+", "primary|refA|chrT:500-600|high_confidence,cov=0.99")
        + lift_row("g4_S_h1_01", "q:700-800+", "primary|.|chrT:9500-9500+|anchor", "secondary|refB|chrT:1-101|coverage")
        + lift_row("g5_S_h1_01", "q:900-950+", "primary|.|chrT:9900-9900+|anchor,source=col10,cov=0.000")
    )
    found = {item.allele: item for item in pl.read_lift_places([str(first)])}
    assert set(found) == {"g1_S_h1_01", "g2_S_h1_01", "g5_S_h1_01"}
    assert (found["g1_S_h1_01"].path, found["g1_S_h1_01"].start, found["g1_S_h1_01"].end) == ("chrT", 5000, 5000)
    assert (found["g2_S_h1_01"].start, found["g2_S_h1_01"].end, found["g2_S_h1_01"].strand) == (7000, 9000, "-")
    # a later file replaces a PA's row; a row without the mapping columns changes nothing
    second = tmp_path / "liftfix.tsv"
    second.write_text(
        lift_row("g1_S_h1_01", "q:100-200+", "primary|refC|chrT:5000-5100|high_confidence")
        + "\t".join(["g5_S_h1_01", ".", "q:900-950+"] + ["."] * 12) + "\n"
    )
    assert {item.allele for item in pl.read_lift_places([str(first), str(second)])} == {"g2_S_h1_01", "g5_S_h1_01"}


def test_unmapped_sequence_of_a_placed_pa_becomes_an_insertion_at_the_lift_point():
    rows = finished([primary(0, 100, 1000, 1), row("UNMAPPED", 100, 300, line=2), primary(300, 400, 1100, 3)])
    stats = pl._place_lifted_pieces(rows, [place("g1_S_h1_01", 120, 250, 5000)])
    assert spans(rows, "UNMAPPED") == [(100, 120), (250, 300)]
    new, = [r for r in rows if r["kind"] == "INSERTION"]
    assert (new["query_start"], new["query_end"], new["reference_path"], new["reference_start"],
            new["reference_end"]) == (120, 250, "chrT", 5000, 5000)
    assert new["operation"] == pl.LIFT_PLACED_OPERATION and new["pa_name"] == "g1_S_h1_01"
    assert new["dup_group"] == "L1:q:120-250" and graphreftovcf._is_lift_placed_group(new["dup_group"])
    assert not graphreftovcf._is_consecutive_dup_group(new["dup_group"])
    # oriented as the mapped block on that reference path, and owned by a row with a source line
    assert (new["query_strand"], new["reference_strand"]) == ("+", ">")
    assert new["source_line"].startswith("line:")
    assert len({r["assignment_id"] for r in rows}) == len(rows)
    assert (stats["placed_bases"], stats["unmapped_bases_placed"], stats["insertions"]) == (130, 130, 1)


def test_the_sequence_follows_the_orientation_of_the_mapped_block_on_that_path():
    reverse = primary(0, 100, 1000, 1)
    reverse["query_strand"] = "-"
    rows = finished([reverse, row("UNMAPPED", 100, 300, line=2), primary(300, 400, 1100, 3)])
    pl._place_lifted_pieces(rows, [place("g1_S_h1_01", 100, 200, 5000)])
    new, = [r for r in rows if r["kind"] == "INSERTION"]
    assert (new["query_strand"], new["reference_strand"]) == ("-", ">")
    # no mapped block on GenomeLift's reference path: the PA's own strands
    rows = finished([primary(0, 100, 1000, 1), row("UNMAPPED", 100, 300, line=2), primary(300, 400, 1100, 3)])
    stats = pl._place_lifted_pieces(rows, [place("g1_S_h1_01", 100, 200, 5000, path="chrU", strand="-",
                                                 query_strand="-")])
    new, = [r for r in rows if r["kind"] == "INSERTION"]
    assert (new["reference_path"], new["query_strand"], new["reference_strand"]) == ("chrU", "-", "<")
    assert stats["oriented_by_own_strands"] == 1


def test_sequence_another_row_describes_is_not_touched():
    # a source piece of another PA lies over part of the unmapped sequence
    other = piece(150, 220, 7000, "paB", 3)
    rows = finished([primary(0, 100, 1000, 1), row("UNMAPPED", 100, 300, line=2), other, primary(300, 400, 1100, 4)])
    stats = pl._place_lifted_pieces(rows, [place("g1_S_h1_01", 100, 300, 5000),
                                           place("g2_S_h1_01", 0, 90, 6000)])
    new = sorted((r["query_start"], r["query_end"], r["dup_group"]) for r in rows
                 if r.get("operation") == pl.LIFT_PLACED_OPERATION)
    assert new == [(100, 150, "L1:q:100-150"), (220, 300, "L2:q:220-300")]
    assert spans(rows, "UNMAPPED") == [(150, 220)]
    assert other["reference_path"] == "."               # the source piece stays without a position
    assert stats["already_described"] == 1              # the PA inside the mapped block


def test_touching_pieces_at_one_point_are_one_insertion_and_other_points_stay_apart():
    rows = finished([primary(0, 100, 1000, 1), row("UNMAPPED", 100, 400, line=2), primary(400, 500, 1100, 3)])
    pl._place_lifted_pieces(rows, [place("g1_S_h1_01", 100, 200, 5000), place("g2_S_h1_01", 180, 300, 5000),
                                   place("g3_S_h1_01", 300, 400, 6000)])
    new = sorted((r["query_start"], r["query_end"], r["dup_group"], r["pa_name"]) for r in rows
                 if r.get("operation") == pl.LIFT_PLACED_OPERATION)
    assert new == [(100, 200, "L1:q:100-300", "g1_S_h1_01"), (200, 300, "L1:q:100-300", "g2_S_h1_01"),
                   (300, 400, "L2:q:300-400", "g3_S_h1_01")]
    assert spans(rows, "UNMAPPED") == []


def test_a_pa_placed_on_a_reference_interval_or_not_placed_is_left_alone():
    rows = finished([primary(0, 100, 1000, 1), row("UNMAPPED", 100, 300, line=2), primary(300, 400, 1100, 3)])
    on_interval = pl.LiftPlace("g1_S_h1_01", pl.core.parse_coord("q:100-300+"), "chrT", 7000, 9000, "+", 2)
    stats = pl._place_lifted_pieces(rows, [on_interval])
    assert spans(rows, "UNMAPPED") == [(100, 300)] and not spans(rows, "INSERTION")
    assert (stats["on_an_interval"], stats["on_an_interval_bases"]) == (1, 200)
    assert pl._place_lifted_pieces(rows, []) == {}


def test_the_query_walk_is_off_and_source_pieces_stay_unplaced():
    assert pl.PLACE_BY_QUERY_WALK is False
    rows = [primary(0, 100, 1000, 1), piece(100, 150, 5000, "paA", 2), primary(150, 250, 1100, 3)]
    pl.resolve_insertion_anchors(rows)
    assert rows[1]["reference_path"] == "." and rows[1].get("dup_group") in (None, "", ".")


def test_the_table_is_written_with_the_new_rows(tmp_path):
    rows = finished([primary(0, 100, 1000, 1), row("UNMAPPED", 100, 300, line=2), primary(300, 400, 1100, 3)])
    pl._place_lifted_pieces(rows, [place("g1_S_h1_01", 120, 250, 5000)])
    out = tmp_path / "s.pseudolinear.tsv"
    pl.write_rows(str(out), rows)
    with open(out, newline="") as handle:
        written = list(csv.DictReader(handle, delimiter="\t"))
    new, = [r for r in written if r["operation"] == pl.LIFT_PLACED_OPERATION]
    assert (new["type"], new["query_interval"], new["reference_interval"], new["dup_group"]) == (
        "INSERTION", "q:120-250+", "chrT:5000-5000+", "L1:q:120-250")
    assert new["reference_alignment_cigar"] == "." and new["pa_name"] == "g1_S_h1_01" and new["pa_path"] == "pri"
    assert sorted(r["query_interval"] for r in written if r["type"] == "UNMAPPED") == ["q:100-120+", "q:250-300+"]


def test_sequence_at_a_contig_end_is_left_alone():
    """A piece that is the first or the last described stretch of its contig
    (NA19240#1#haplotype1-0000033:0-24456) has one neighbour only."""
    rows = finished([row("UNMAPPED", 0, 100, line=1), primary(100, 200, 1000, 2), row("UNMAPPED", 200, 300, line=3),
                     primary(300, 400, 1100, 4), row("UNMAPPED", 400, 500, line=5)])
    stats = pl._place_lifted_pieces(rows, [place("g1_S_h1_01", 0, 100, 5000), place("g2_S_h1_01", 200, 300, 6000),
                                           place("g3_S_h1_01", 400, 500, 7000)])
    new = [(r["query_start"], r["query_end"], r["pa_name"]) for r in rows
           if r.get("operation") == pl.LIFT_PLACED_OPERATION]
    assert new == [(200, 300, "g2_S_h1_01")]
    assert spans(rows, "UNMAPPED") == [(0, 100), (400, 500)]
    assert (stats["at_a_contig_end"], stats["at_a_contig_end_bases"], stats["placed_pieces"],
            stats["insertions"]) == (2, 200, 1, 1)


def test_a_piece_inside_unmapped_sequence_near_a_contig_end_is_still_placed():
    # other sequence of the contig lies before and after it: not the contig end
    rows = finished([row("UNMAPPED", 0, 300, line=1), primary(300, 400, 1000, 2), row("UNMAPPED", 400, 700, line=3)])
    pl._place_lifted_pieces(rows, [place("g1_S_h1_01", 100, 200, 5000), place("g2_S_h1_01", 500, 600, 6000)])
    new = sorted((r["query_start"], r["query_end"]) for r in rows if r.get("operation") == pl.LIFT_PLACED_OPERATION)
    assert new == [(100, 200), (500, 600)]
    assert spans(rows, "UNMAPPED") == [(0, 100), (200, 300), (400, 500), (600, 700)]

