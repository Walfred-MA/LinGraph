"""A grouped insertion's substitution counts its replaced span as reference,
as the restated gap-fill deletion does (graphreftovcf and graphvcfmerge)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import graphreftovcf as vcf  # noqa: E402
import graphvcfmerge as merge  # noqa: E402


def insertion(q0, q1, seq, group="I1:q:100-150"):
    return vcf.SVUnit(
        id=0, query="S_h1", sample="S_h1", allelename="", ref_contig="chr",
        ref_start=300, ref_end=300, qry_contig="q", qry_start=q0, qry_end=q1,
        qry_strand="+", label="", ins_size=q1 - q0, del_size=0,
        cigar=f">{q1 - q0}I{seq}", raw_ins_seq=seq, pseudolinear_strand=">",
        pseudolinear_group=group, pseudolinear_group_ref_start=100,
        pseudolinear_group_ref_end=500,
    )


def test_substitution_span_is_reference_coverage():
    members = [insertion(100, 120, "A" * 20), insertion(120, 150, "C" * 30)]
    plain = insertion(700, 710, "G" * 10, group="")
    svs = vcf.merge_pseudolinear_insertions(members + [plain])
    substitution, = [sv for sv in svs if sv.pseudolinear_group]
    assert (substitution.ref_start, substitution.ref_end) == (100, 500)
    assert substitution.ins_size == 50 and substitution.del_size == 400
    assert vcf.grouped_replacement_coverage(svs) == [("S_h1", "chr", 100, 500)]


def line(category, qs, qe, qstrand, rs, re_, rstrand):
    return (category, "q", qs, qe, qstrand, "chr", rs, re_, rstrand)


FLANKS = [line("PRIMARY", 0, 100, "+", 0, 100, "+"),
          line("PRIMARY", 150, 250, "+", 500, 600, "+")]
DELETION = line("DELETION", 100, 100, "+", 100, 500, "+")
GROUP = line("INSERTION", 100, 150, "+", 100, 500, "+")


def test_same_strand_chains_are_unchanged_and_need_no_deletion_line():
    before = merge._exact_placement_chains(FLANKS + [DELETION])
    assert merge._exact_placement_chains(FLANKS + [DELETION, GROUP]) == before
    assert merge._exact_placement_chains(FLANKS + [GROUP]) == before
    assert before["q"][0] == [0, 100, "chr", 0, 500, True]


def test_strand_switch_substitution_chains_with_its_flank():
    # Flanks on '-' query and '-' reference; gap fill wrote its deletion '+'
    # on the reference, the group's pieces are on the '+' query strand.
    flanks = [line("PRIMARY", 0, 100, "-", 0, 100, "-"),
              line("PRIMARY", 150, 250, "-", 500, 600, "-")]
    deletion = line("DELETION", 100, 100, "-", 100, 500, "+")
    group = line("INSERTION", 100, 150, "-", 100, 500, "-")
    old = merge._exact_placement_chains(flanks + [deletion])
    assert old["q"][0] == [0, 100, "chr", 0, 100, True]
    # While the deletion line exists it is used as before.
    assert merge._exact_placement_chains(flanks + [deletion, group]) == old
    # Without it, the substitution's span chains with its flank.
    alone = merge._exact_placement_chains(flanks + [group])
    assert alone["q"][0] == [0, 100, "chr", 0, 500, True]


def test_point_insertions_and_copies_keep_their_old_handling():
    point = line("INSERTION", 100, 150, "+", 100, 100, "+")
    lines = FLANKS + [point]
    assert merge._exact_placement_chains(lines)["q"][0] == [0, 150, "chr", 0, 100, True]
