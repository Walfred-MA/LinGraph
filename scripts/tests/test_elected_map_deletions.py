"""Gap-fill deletions are derived from the elected pseudo-linear map."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import fill_graphcigartoref_gaps as gaps  # noqa: E402
import graphreftovcf  # noqa: E402
from pseudolinear_assignments import FIELDS  # noqa: E402

REFERENCE_INDEX = {"chr1": (5000, 0, 0, 0), "chr2": (5000, 0, 0, 0)}


def write_table(path, rows):
    lines = ["\t".join(FIELDS)]
    for number, (kind, query, reference, pa_path) in enumerate(rows, 1):
        values = dict.fromkeys(FIELDS, ".")
        values.update(
            assignment_id=f"A{number}", pa_name=f"p{number}", type=kind,
            query_interval=query, reference_interval=reference,
            reference_pa=f"ref{number}", source_line=f"line:{number}",
            region_tier="owned", lift_stage="1", pa_path=pa_path,
        )
        lines.append("\t".join(values[name] for name in FIELDS))
    path.write_text("\n".join(lines) + "\n")


def deletions(tmp_path, rows):
    table = tmp_path / "pl.tsv"
    write_table(table, rows)
    found, stats = gaps.elected_map_deletions(str(table), REFERENCE_INDEX, "S_h1")
    return [
        (row.query_coord.chrom, row.query_coord.start,
         row.ref_coord.chrom, row.ref_coord.start, row.ref_coord.end)
        for row, _left in found
    ], stats


def test_touching_primary_rows_with_reference_gap(tmp_path):
    found, stats = deletions(tmp_path, [
        ("PRIMARY", "q1:0-100+", "chr1:0-100+", "pri"),
        ("PRIMARY", "q1:100-200+", "chr1:300-400+", "pri"),
    ])
    assert found == [("q1", 100, "chr1", 100, 300)]
    assert stats["insertion_joined_gaps"] == 0


def test_elected_insertion_between_flanks_is_insertion_plus_deletion(tmp_path):
    found, stats = deletions(tmp_path, [
        ("PRIMARY", "q1:0-100+", "chr1:1000-1100+", "pri"),
        ("INSERTION", "q1:100-125+", ".", "pri"),
        ("PRIMARY", "q1:125-200+", "chr1:1500-1575+", "pri"),
    ])
    assert found == [("q1", 100, "chr1", 1100, 1500)]
    assert stats["insertion_joined_gaps"] == 1


def test_reference_mapped_elsewhere_is_subtracted(tmp_path):
    found, _stats = deletions(tmp_path, [
        ("PRIMARY", "q1:0-100+", "chr1:1000-1100+", "pri"),
        ("PRIMARY", "q1:100-200+", "chr1:1500-1600+", "pri"),
        ("PRIMARY", "q2:0-100+", "chr1:1200-1300+", "pri"),
    ])
    assert found == [
        ("q1", 100, "chr1", 1100, 1200), ("q1", 100, "chr1", 1300, 1500),
    ]


def test_reverse_traversal(tmp_path):
    found, _stats = deletions(tmp_path, [
        ("PRIMARY", "q1:0-100+", "chr2:900-1000-", "pri"),
        ("PRIMARY", "q1:100-200+", "chr2:500-600-", "pri"),
    ])
    assert found == [("q1", 100, "chr2", 600, 900)]


def test_no_deletion_without_a_supported_breakpoint(tmp_path):
    found, stats = deletions(tmp_path, [
        # query gap
        ("PRIMARY", "q1:0-100+", "chr1:0-100+", "pri"),
        ("PRIMARY", "q1:150-200+", "chr1:300-350+", "pri"),
        # unmapped query between the flanks
        ("PRIMARY", "q2:0-100+", "chr1:2000-2100+", "pri"),
        ("UNMAPPED", "q2:100-120+", ".", "pri"),
        ("PRIMARY", "q2:120-200+", "chr1:2500-2580+", "pri"),
        # touching on the reference too
        ("PRIMARY", "q3:0-100+", "chr1:3000-3100+", "pri"),
        ("PRIMARY", "q3:100-200+", "chr1:3100-3200+", "pri"),
        # other reference contig
        ("PRIMARY", "q4:0-100+", "chr1:4000-4100+", "pri"),
        ("PRIMARY", "q4:100-200+", "chr2:4200-4300+", "pri"),
        # alternative-source rows are not the location layer
        ("PRIMARY", "q5:0-100+", "chr2:0-100+", "pri"),
        ("PRIMARY", "q5:100-200+", "chr2:1000-1100+", "alt"),
    ])
    assert found == []
    assert stats["positive_query_gaps_skipped"] == 1


def test_appended_rows_are_read_as_elected_deletions(tmp_path):
    table = tmp_path / "pl.tsv"
    write_table(table, [
        ("PRIMARY", "q1:0-100+", "chr1:0-100+", "pri"),
        ("PRIMARY", "q1:100-200+", "chr1:300-400+", "pri"),
    ])
    graph = tmp_path / "fix.tsv"
    graph.write_text("row1\nrow2\n")
    found, _stats = gaps.elected_map_deletions(str(table), REFERENCE_INDEX, "S_h1")
    count, bases = gaps.append_elected_deletions(
        str(graph), str(table), found, {"chr1": 5000, "chr2": 5000},
    )
    assert (count, bases) == (1, 200)
    graph_line = graph.read_text().splitlines()[2].split("\t")
    assert graph_line[0] == "DELchr1p100p300_S_h1_1"
    assert graph_line[2:4] == ["q1:100-100+", "chr1:100-300+"]
    assert graph_line[6] == ">chr1:100H200D4700H"
    indexed = graphreftovcf.read_pseudolinear_assignments(str(table))
    deletion, = indexed[3]
    assert deletion["kind"] == "DELETION"
    assert (deletion["query_start"], deletion["query_end"]) == (100, 100)
    assert (deletion["reference_start"], deletion["reference_end"]) == (100, 300)
    assert deletion["reference_alignment_cigar"] == ">chr1:100H200D4700H"


def test_a_reference_stretch_is_deleted_once_by_the_pair_with_the_smallest_gap(tmp_path):
    """Two contigs bridge the same unassembled reference: q1 jumps over
    chr1:100-1000, q2 holds two pieces inside it and jumps over 300-600. That
    stretch was reported at both junctions (two identical deletion lines)."""
    found, stats = deletions(tmp_path, [
        ("PRIMARY", "q1:0-100+", "chr1:0-100+", "pri"),
        ("PRIMARY", "q1:100-200+", "chr1:1000-1100+", "pri"),
        ("PRIMARY", "q2:0-100+", "chr1:200-300+", "pri"),
        ("PRIMARY", "q2:100-200+", "chr1:600-700+", "pri"),
    ])
    assert sorted(found) == [
        ("q1", 100, "chr1", 100, 200),
        ("q1", 100, "chr1", 700, 1000),
        ("q2", 100, "chr1", 300, 600),
    ]
    assert stats["reference_bases_deleted_by_another_pair"] == 300
    assert stats["reference_deletion_bases"] == 100 + 300 + 300


def test_equal_gaps_on_two_contigs_give_one_deletion(tmp_path):
    # both contigs jump over exactly chr1:100-400: one deletion line, not two
    found, stats = deletions(tmp_path, [
        ("PRIMARY", "q1:0-100+", "chr1:0-100+", "pri"),
        ("PRIMARY", "q1:100-200+", "chr1:400-500+", "pri"),
        ("PRIMARY", "q3:0-40+", "chr1:60-100+", "pri"),
        ("PRIMARY", "q3:40-80+", "chr1:400-440+", "pri"),
    ])
    assert found == [("q1", 100, "chr1", 100, 400)]
    assert stats["reference_bases_deleted_by_another_pair"] == 300


def test_blocks_further_apart_than_the_maximum_gap_are_not_deletion_flanks(tmp_path):
    """NA19240_h2 chr9: neighbouring blocks placed at 41 Mb and 79 Mb (a
    look-alike locus across the centromere) made 17 "deletions", one of 28 Mb."""
    limit = gaps.ELECTED_DELETION_MAX_REFERENCE_GAP
    assert limit == 500_000
    reference = {"chr1": (9_000_000, 0, 0, 0)}
    table = tmp_path / "pl.tsv"
    write_table(table, [
        ("PRIMARY", "q1:0-100+", "chr1:0-100+", "pri"),
        ("PRIMARY", "q1:100-200+", f"chr1:{100 + limit + 1}-{200 + limit + 1}+", "pri"),   # over the limit
        ("PRIMARY", "q2:0-100+", "chr1:5000000-5000100+", "pri"),
        ("PRIMARY", "q2:100-200+", f"chr1:{5000100 + limit}-{5000200 + limit}+", "pri"),   # exactly the limit
    ])
    found, stats = gaps.elected_map_deletions(str(table), reference, "S_h1")
    assert [(row.query_coord.chrom, row.ref_coord.start, row.ref_coord.end) for row, _left in found] == [
        ("q2", 5000100, 5000100 + limit)]
    assert (stats["reference_gaps_over_limit"], stats["reference_gap_bases_over_limit"]) == (1, limit + 1)


def test_blocks_traversed_in_opposite_directions_are_flanks_too(tmp_path):
    """An inversion breakpoint: the query leaves a forward block and enters a
    reverse one (or the other way round). The reference between the two
    blocks is deleted, whichever of them comes first on the reference."""
    found, stats = deletions(tmp_path, [
        # forward block, then a reverse block further right
        ("PRIMARY", "q1:0-100+", "chr1:1000-1100+", "pri"),
        ("PRIMARY", "q1:100-200+", "chr1:1400-1500-", "pri"),
        # reverse block, then a forward block further left
        ("PRIMARY", "q2:0-100+", "chr2:3000-3100-", "pri"),
        ("PRIMARY", "q2:100-200+", "chr2:2500-2600+", "pri"),
        # joined through an elected insertion
        ("PRIMARY", "q3:0-100+", "chr1:3000-3100+", "pri"),
        ("INSERTION", "q3:100-130+", ".", "pri"),
        ("PRIMARY", "q3:130-200+", "chr1:3300-3370-", "pri"),
    ])
    assert sorted(found) == [
        ("q1", 100, "chr1", 1100, 1400), ("q2", 100, "chr2", 2600, 3000),
        ("q3", 100, "chr1", 3100, 3300),
    ]
    assert stats["opposite_direction_gaps"] == 3
    assert stats["insertion_joined_gaps"] == 1


def test_opposite_directions_need_a_reference_gap_like_any_pair(tmp_path):
    found, stats = deletions(tmp_path, [
        # overlapping on the reference (an inverted repeat): nothing between
        ("PRIMARY", "q1:0-100+", "chr1:1000-1100+", "pri"),
        ("PRIMARY", "q1:100-200+", "chr1:1050-1150-", "pri"),
        # touching
        ("PRIMARY", "q2:0-100+", "chr1:2000-2100+", "pri"),
        ("PRIMARY", "q2:100-200+", "chr1:2100-2200-", "pri"),
        # unmapped query between them
        ("PRIMARY", "q3:0-100+", "chr1:3000-3100+", "pri"),
        ("UNMAPPED", "q3:100-120+", ".", "pri"),
        ("PRIMARY", "q3:120-200+", "chr1:3500-3580-", "pri"),
        # reference between them mapped by another contig
        ("PRIMARY", "q4:0-100+", "chr2:1000-1100+", "pri"),
        ("PRIMARY", "q4:100-200+", "chr2:1300-1400-", "pri"),
        ("PRIMARY", "q5:0-200+", "chr2:1100-1300+", "pri"),
        # another reference contig
        ("PRIMARY", "q6:0-100+", "chr1:4000-4100+", "pri"),
        ("PRIMARY", "q6:100-200+", "chr2:4300-4400-", "pri"),
    ])
    assert found == []


def test_a_step_backwards_in_one_direction_is_still_no_deletion(tmp_path):
    """Same direction, second block before the first on the reference (a
    duplication or a rearrangement): unchanged, no deletion."""
    found, _stats = deletions(tmp_path, [
        ("PRIMARY", "q1:0-100+", "chr1:1000-1100+", "pri"),
        ("PRIMARY", "q1:100-200+", "chr1:400-500+", "pri"),
        ("PRIMARY", "q2:0-100+", "chr2:400-500-", "pri"),
        ("PRIMARY", "q2:100-200+", "chr2:1000-1100-", "pri"),
    ])
    assert found == []
