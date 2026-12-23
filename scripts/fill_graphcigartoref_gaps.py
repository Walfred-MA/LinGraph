#!/usr/bin/env python3
"""Fill internal query-annotation gaps in per-sample graph-CIGAR output.

The input is the seven-column table emitted by
``graphcigartoref_persample.py``.  Before gap discovery, this stage applies a
dedicated linear edge-trim score to every existing comparison.  Weak terminal
query/reference sequence is removed from the working row and becomes visible
to the neighboring gap analysis.  Unchanged rows remain byte-identical;
trimmed rows replace their input row in the output, and rows with no confident
core are omitted.  The original alignment columns remain provenance.

Gap analysis first slices rows to their finalized query ownership, then
projects those slices onto the reference. Touching query intervals remain
separate so a zero-query-gap tandem boundary can be inspected. Finite GenomeLift regions always mask
overlapping ``-inf`` rows; the remaining ``-inf`` rows are assigned by the
same complete-alignment score and >=1000 threshold used by graphreftovcf.py.
Query gaps are selected when their weighted cost is strictly below
``--maximum-gap`` (default 500,000; the same value bounds the two-sided
alignment below and the deletions derived from the elected map): uppercase A/C/G/T costs one per base,
lowercase a/c/g/t costs ten, and any ambiguous base makes the cost infinite.
There is no minimum base count, fraction filter, or short-gap exception.
For tandem copies, the same weighted cutoff applies to the complete inserted
query sequence, including the projected duplicate and any intervening gap.

The neighboring GenomeLift rows select the higher-priority side from columns
13/14.  When the two graph-CIGAR edges describe a positive gap on the same
reference contig in the same direction, and the smaller of the query and
reference gaps is strictly smaller than ``--maximum-gap``, the complete gaps are aligned with 100-bp
anchors on both sides.  No reference/query gap-size ratio is required.  Otherwise
the reference is extended away from the higher-priority block using the same
size rule as the raw-reference flank rescue in
``graphcigartoref_persample.py``.  Anchor sequence participates in the
alignment but is removed from the emitted query interval and graph CIGAR.
Touching same-reference breakpoints with a positive query gap are emitted as
a pure insertion without running the aligner.
Overlapping same-reference breakpoints are emitted as a pure insertion: the
insertion contains the query gap plus the lower-priority query sequence that
projects across the reference overlap, which represents a tandem duplication.

After query-gap alignment, positive same-reference gaps at exact query
breakpoints are treated as pure deletions. The neighboring alignment windows
do not need to overlap. Those gaps are subtracted
from the union of all reference intervals represented by the query, and any
uncovered piece is emitted as a pure deletion.  Pairs lacking either anchor,
separated by unresolved query sequence, or overlapping on the query cannot
establish a deletion and are skipped.  By default the output contains
the exact original input followed by new query-gap and deletion rows.
``--gaps-only`` writes only the additions.

The final step re-elects assembly PA ownership from the score-clipped graph
alignments. Mapped valid PAs rank first; qualifying former ``-inf`` PAs rank by
alignment score and are called resurrected PAs; clipped, insertion-only, and
wholly unmapped PA sequence ranks last. Alignments whose coordinate target is
an alternative/novel template receive half the corresponding ownership score,
and those PAs never receive ownership extensions. Gaps touching such a target
are not filled and do not generate deletion rows. Only one connected core is
retained per PA, then GenomeLift-style neighboring gap ownership is recomputed.
The sparse changed rows are written to ``--genomelift-fix-output`` for use
after the original GenomeLift file in a comma-ordered VCF ``--coord-map``.
Score-qualified resurrected PAs are also marked there. A contained
resurrected PA is excluded from gap-fill ownership but remains available to
the post-gapfill pseudo-linear election. Resurrection is its lowest region
tier, after owned, imputed, and extended sequence; the PA's GenomeLift class
remains a separate, earlier priority category. After
the corrected graph-CIGAR and sparse GenomeLift override are complete, this
same process writes the exclusive pseudo-linear assignment table; it is not a
separate workflow stage.
"""

from __future__ import annotations

import argparse
import bisect
import dataclasses
import functools
import heapq
import math
import multiprocessing as mp
import os
import re
import sys
import tempfile
import time
import traceback
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import graphcigartoref as core
import pseudolinear_assignments as pseudolinear
from graph_cigar_payloads import query_only_graph_cigar
from GenomeLift import (
    compute_priority_display_offsets_for_regions,
    parse_allele_name,
)
from graphcigartoref_persample import (
    SyntheticDeletionRow,
    _align_reference_flank_ops,
    _next_result,
    _trim_reference_operation_edges,
    read_genomelift,
    render_synthetic_deletion_or_warn,
    slice_query_coord,
)
from graphreftovcf import (
    MIN_INFINITE_FALLBACK_ALIGNMENT_SCORE,
    VALID_OWNERSHIP_PRIORITY_SCORE,
    apply_interval_extensions_to_coord,
    infinite_fallback_alignment_score,
    resolve_infinite_fallback_candidates,
)
from minsetref_segments import count_unmasked


def default_pseudolinear_path(output_path: str) -> str:
    suffix = ".graphcigartoreffix.tsv"
    if output_path.endswith(suffix):
        return output_path[:-len(suffix)] + ".pseudolinear.tsv"
    return output_path + ".pseudolinear.tsv"


DEFAULT_ANCHOR = 100
# --maximum-gap: the largest insertion or deletion this stage makes (500 kb
# since 2026-11-17; 1 Mb until 2026-11-16, then 2 Mb for one day). One value bounds the query gaps that are filled,
# the two-sided alignment of a gap, and the deletions derived between two
# mapped blocks.
DEFAULT_MAXIMUM_GAP = 500_000
DEFAULT_REFERENCE_EXTENSION = 10_000
DEFAULT_MAX_IMPUTE = 10_000
OWNERSHIP_TIER_UNMAPPED = 0
OWNERSHIP_TIER_RESURRECTED = 1
OWNERSHIP_TIER_VALID_MAPPED = 2


@dataclasses.dataclass(frozen=True)
class AnnotationRow:
    line_number: int
    query_name: str
    reference_name: str
    query_coord: core.Coord
    query_alignment: str
    reference_alignment: str
    graph_cigar: str
    reference_coord: Optional[core.Coord] = None
    alternative_intervals: Optional[dict] = None
    fields: Tuple[str, ...] = ()


@dataclasses.dataclass(frozen=True)
class PriorityBlock:
    annotation: AnnotationRow
    allele: str
    locus: core.Coord
    facing_token: str


@dataclasses.dataclass(frozen=True)
class ReferenceBoundary:
    path: str
    position: int
    # Reference direction as physical query coordinates increase.
    strand: str


@dataclasses.dataclass(frozen=True)
class GapTask:
    index: int
    name: str
    contig: str
    start: int
    end: int
    left: AnnotationRow
    right: AnnotationRow
    selected: AnnotationRow
    selected_side: str
    left_boundary: ReferenceBoundary
    right_boundary: ReferenceBoundary
    mode: str
    reference_gap_size: Optional[int]
    # Tandem duplications include query sequence from the lower-priority block
    # in addition to the literal annotation gap.
    insertion_start: Optional[int] = None
    insertion_end: Optional[int] = None


@dataclasses.dataclass(frozen=True)
class GapResult:
    index: int
    row: Optional[str]
    error: str = ""


@dataclasses.dataclass(frozen=True)
class OwnershipLiftRow:
    line_number: int
    fields: Tuple[str, ...]
    allele: str
    locus: core.Coord
    part_index: int
    left_extension: str
    right_extension: str


@dataclasses.dataclass(frozen=True)
class OwnershipCandidate:
    start: int
    end: int
    allele: str
    # 2: mapped valid PA; 1: mapped resurrected PA; 0: unmapped sequence.
    tier: int
    score: float
    line_number: int
    non_primary: bool = False


_WORKER_QUERY_READER: Optional[core.FastaRegionReader] = None
_WORKER_REFERENCE_READER: Optional[core.FastaRegionReader] = None
_WORKER_ANCHOR = DEFAULT_ANCHOR
_WORKER_REFERENCE_EXTENSION = DEFAULT_REFERENCE_EXTENSION


def coord_text(coord: core.Coord) -> str:
    return f"{coord.chrom}:{coord.start}-{coord.end}{coord.strand}"


def _strip_outer_strand(name: str) -> str:
    return name.split("|outer_strand=", 1)[0]


def query_name_parts(name: str) -> Tuple[str, ...]:
    return tuple(
        part.strip()
        for part in _strip_outer_strand(name).split(";")
        if part.strip()
    )


def read_annotations(path: str) -> List[AnnotationRow]:
    rows: List[AnnotationRow] = []
    with open(path, "rt") as handle:
        for line_number, raw in enumerate(handle, 1):
            if not raw.strip() or raw.startswith("#"):
                continue
            fields = raw.rstrip("\r\n").split("\t")
            row = annotation_from_fields(fields, line_number, path)
            if row is None:
                # Explicit DEL rows have a zero-width query breakpoint and do
                # not annotate query sequence.
                continue
            rows.append(row)
    if not rows:
        raise ValueError(f"no positive-width query annotations found: {path}")
    return rows


def annotation_from_fields(
    fields: Sequence[str], line_number: int, source: str,
) -> Optional[AnnotationRow]:
    if len(fields) < 7:
        raise ValueError(
            f"{source}:{line_number}: expected the seven-column "
            f"graphcigartoref_persample layout, found {len(fields)} columns"
        )
    query_coord = core.parse_coord(fields[2])
    if query_coord is None:
        raise ValueError(
            f"{source}:{line_number}: malformed query coordinate {fields[2]!r}"
        )
    if query_coord.end <= query_coord.start:
        return None
    if core.graph_cigar_query_span(fields[6], fields[0]) != (
        query_coord.end - query_coord.start
    ):
        raise ValueError(
            f"{source}:{line_number}: graph CIGAR query span disagrees with "
            f"{fields[2]!r}"
        )
    from alternative_intervals import read_tag
    return AnnotationRow(
        line_number=line_number,
        query_name=fields[0],
        reference_name=fields[1],
        query_coord=query_coord,
        query_alignment=fields[4],
        reference_alignment=fields[5],
        graph_cigar=fields[6],
        reference_coord=core.parse_coord(fields[3]),
        alternative_intervals=read_tag(fields),
        fields=tuple(fields),
    )


def annotation_from_tsv(text: str, line_number: int) -> AnnotationRow:
    row = annotation_from_fields(
        text.rstrip("\r\n").split("\t"), line_number, "generated gap row",
    )
    if row is None:
        raise ValueError("generated gap row has a zero-width query interval")
    return row


def annotation_lift_role(row: AnnotationRow) -> str:
    """Return the mapping-layer role carried by a graph-CIGAR row."""
    prefix = "LIFT_ROLE:Z:"
    for field in row.fields[7:]:
        if field.startswith(prefix):
            return field[len(prefix):].strip().lower()
    return ""


def _gapfill_edge_operation_bounds(
    operations: Sequence[core.CigarOp],
    minimum_score: int = 100,
    gap_penalty: int = 4,
) -> Optional[Tuple[int, int]]:
    """Return the confident core under the gapfill edge-trim policy.

    This is intentionally independent of the concave scores used to compare
    complete realignments. Matches add one point per base; every mismatch or
    indel operation costs its length plus a four-point opening penalty. The
    first/last exact-match operation bounds the eligible core.
    """
    minimum_score = int(minimum_score)
    gap_penalty = int(gap_penalty)
    if minimum_score < 0 or gap_penalty < 0:
        raise ValueError("gapfill edge-trim scores must be nonnegative")
    matches = [
        index for index, operation in enumerate(operations)
        if operation.op in {"=", "M"} and operation.n > 0
    ]
    if not matches:
        return None
    first_match, last_match = matches[0], matches[-1]

    def contribution(operation: core.CigarOp) -> int:
        if operation.op in {"=", "M"}:
            return operation.n
        if operation.op in {"X", "I", "D"}:
            return -(operation.n + gap_penalty)
        return 0

    left = first_match
    score = 0
    for index in range(first_match, last_match + 1):
        score += contribution(operations[index])
        if score < 0:
            left = index + 1
            score = 0
        elif score > minimum_score:
            break

    right = last_match + 1
    score = 0
    for index in range(last_match, first_match - 1, -1):
        score += contribution(operations[index])
        if score < 0:
            right = index
            score = 0
        elif score > minimum_score:
            break
    return (left, right) if right > left else None


def trim_annotation_edges_for_gapfill(
    row: AnnotationRow,
) -> Optional[AnnotationRow]:
    """Trim weak row edges and refresh effective query/reference intervals."""
    total = core.graph_cigar_query_span(row.graph_cigar, row.query_name)
    operations = [
        operation
        for segment in core.parse_reference_cigar_segments(
            row.graph_cigar, row.query_name,
        )
        for operation in segment.ops
    ]
    non_h_count = sum(operation.op != "H" for operation in operations)
    if non_h_count <= 1:
        return row
    bounds = _gapfill_edge_operation_bounds(operations)
    if bounds is None:
        return None
    left, right = bounds
    query_start = sum(
        core.query_consume(operation.op, operation.n)
        for operation in operations[:left]
    )
    query_end = sum(
        core.query_consume(operation.op, operation.n)
        for operation in operations[:right]
    )
    trimmed_coord = slice_query_coord(
        row.query_coord, query_start, query_end, total,
    )
    if query_start == 0 and query_end == total:
        if all(
            operation.op == "H"
            for operation in operations[:left] + operations[right:]
        ):
            graph_cigar = row.graph_cigar
        else:
            graph_cigar = _trim_reference_operation_edges(
                row.graph_cigar, left, right,
            )
    else:
        graph_cigar = core.slice_reference_cigar_by_query(
            row.graph_cigar,
            query_start,
            query_end,
            row.query_name,
            include_left_boundary_deletions=False,
        )
    graph_cigar = query_only_graph_cigar(graph_cigar)
    return _refresh_annotation(row, graph_cigar, trimmed_coord)


def trim_annotations_for_gapfill(
    rows: Sequence[AnnotationRow],
) -> Tuple[List[AnnotationRow], Dict[str, int]]:
    output: List[AnnotationRow] = []
    stats = {"unchanged": 0, "trimmed": 0, "removed": 0}
    for row in rows:
        trimmed = trim_annotation_edges_for_gapfill(row)
        if trimmed is None:
            stats["removed"] += 1
            continue
        output.append(trimmed)
        if (
            trimmed.query_coord == row.query_coord
            and trimmed.graph_cigar == row.graph_cigar
        ):
            stats["unchanged"] += 1
        else:
            stats["trimmed"] += 1
    return output, stats


def annotation_to_tsv(row: AnnotationRow) -> str:
    reference_coord = row.reference_coord
    if reference_coord is None:
        reference_coord = _primary_reference_coord(
            row.graph_cigar, row.query_name,
        )
    return "\t".join((
        row.query_name,
        row.reference_name,
        coord_text(row.query_coord),
        coord_text(reference_coord),
        row.query_alignment,
        row.reference_alignment,
        row.graph_cigar,
    ))


def infer_query_genome(
    annotations: Sequence[AnnotationRow],
    lift_by_allele: Mapping[str, object],
) -> str:
    genomes = set()
    for annotation in annotations:
        for allele in query_name_parts(annotation.query_name):
            if allele not in lift_by_allele:
                continue
            try:
                genomes.add(parse_allele_name(allele)[4])
            except ValueError:
                continue
    if len(genomes) != 1:
        raise ValueError(
            "could not infer exactly one sample/haplotype from the input and "
            f"GenomeLift rows; found {sorted(genomes)!r}; provide --query-genome"
        )
    return next(iter(genomes))


def _clusters(
    annotations: Sequence[AnnotationRow],
) -> List[Tuple[int, int, Tuple[AnnotationRow, ...]]]:
    ordered = sorted(
        annotations,
        key=lambda row: (
            row.query_coord.start,
            row.query_coord.end,
            row.line_number,
        ),
    )
    output: List[Tuple[int, int, Tuple[AnnotationRow, ...]]] = []
    start = ordered[0].query_coord.start
    end = ordered[0].query_coord.end
    members = [ordered[0]]
    for row in ordered[1:]:
        # Touching owned intervals can project to overlapping reference
        # intervals. Keep that boundary visible for tandem discovery.
        if row.query_coord.start < end:
            end = max(end, row.query_coord.end)
            members.append(row)
            continue
        output.append((start, end, tuple(members)))
        start = row.query_coord.start
        end = row.query_coord.end
        members = [row]
    output.append((start, end, tuple(members)))
    return output


def _extension_parts(token: str) -> Tuple[str, str, str]:
    token = (token or "").strip()
    neighbor = ""
    value = token
    if ":" in token:
        neighbor, value = token.rsplit(":", 1)
        neighbor = neighbor.strip()
        value = value.strip()
    if value in {"-inf", "+inf", "inf"}:
        return neighbor, "inf", value
    sign = value[0] if value[:1] in {"+", "-"} else ""
    body = value[1:] if sign else value
    if value in {"", ".", "NA", "None", "none", "null"}:
        return neighbor, "", value
    if not body.isdigit():
        raise ValueError(f"malformed GenomeLift extension token {token!r}")
    return neighbor, sign, value


def _self_priority(token: str) -> int:
    _neighbor, sign, _value = _extension_parts(token)
    if sign == "+":
        return 2
    if sign == "-":
        return -1
    if sign == "inf":
        return -10
    # An unsigned gap says that the adjacent block has first priority.
    return 0


def _priority_blocks(
    annotations: Iterable[AnnotationRow],
    lift_by_allele: Mapping[str, object],
    *,
    facing_side: str,
    boundary_position: int,
) -> List[PriorityBlock]:
    output: List[PriorityBlock] = []
    for annotation in annotations:
        for allele in query_name_parts(annotation.query_name):
            lift = lift_by_allele.get(allele)
            if lift is None or lift.locus.chrom != annotation.query_coord.chrom:
                continue
            token = (
                lift.right_extension
                if facing_side == "right"
                else lift.left_extension
            )
            if _extension_parts(token)[1] == "inf":
                continue
            output.append(PriorityBlock(
                annotation=annotation,
                allele=allele,
                locus=lift.locus,
                facing_token=token,
            ))
    output.sort(key=lambda block: (
        abs(
            (block.locus.end if facing_side == "right" else block.locus.start)
            - boundary_position
        ),
        block.annotation.line_number,
        block.allele,
    ))
    return output


def choose_neighboring_blocks(
    left_annotations: Sequence[AnnotationRow],
    right_annotations: Sequence[AnnotationRow],
    lift_by_allele: Mapping[str, object],
    gap_start: int,
    gap_end: int,
) -> Tuple[PriorityBlock, PriorityBlock, str]:
    left_blocks = _priority_blocks(
        left_annotations,
        lift_by_allele,
        facing_side="right",
        boundary_position=gap_start,
    )
    right_blocks = _priority_blocks(
        right_annotations,
        lift_by_allele,
        facing_side="left",
        boundary_position=gap_end,
    )
    if not left_blocks or not right_blocks:
        raise ValueError("one or both query-gap boundaries lack a GenomeLift block")

    left_neighbors = {
        id(block): _extension_parts(block.facing_token)[0]
        for block in left_blocks
    }
    right_neighbors = {
        id(block): _extension_parts(block.facing_token)[0]
        for block in right_blocks
    }

    def left_key(block: PriorityBlock) -> Tuple[int, int, str]:
        return (
            abs(block.locus.end - gap_start),
            block.annotation.line_number,
            block.allele,
        )

    def right_key(block: PriorityBlock) -> Tuple[int, int, str]:
        return (
            abs(block.locus.start - gap_end),
            block.annotation.line_number,
            block.allele,
        )

    best_left_by_allele: Dict[str, PriorityBlock] = {}
    best_left_by_allele_neighbor: Dict[
        Tuple[str, str], PriorityBlock
    ] = {}
    for block in left_blocks:
        previous = best_left_by_allele.get(block.allele)
        if previous is None or left_key(block) < left_key(previous):
            best_left_by_allele[block.allele] = block
        key = (block.allele, left_neighbors[id(block)])
        previous = best_left_by_allele_neighbor.get(key)
        if previous is None or left_key(block) < left_key(previous):
            best_left_by_allele_neighbor[key] = block

    best_right_by_allele: Dict[str, PriorityBlock] = {}
    best_right_by_allele_neighbor: Dict[
        Tuple[str, str], PriorityBlock
    ] = {}
    for block in right_blocks:
        previous = best_right_by_allele.get(block.allele)
        if previous is None or right_key(block) < right_key(previous):
            best_right_by_allele[block.allele] = block
        key = (block.allele, right_neighbors[id(block)])
        previous = best_right_by_allele_neighbor.get(key)
        if previous is None or right_key(block) < right_key(previous):
            best_right_by_allele_neighbor[key] = block

    def pair_key(
        left: PriorityBlock, right: PriorityBlock,
    ) -> Tuple[int, int, int, int, str, str]:
        reciprocal = int(
            left_neighbors[id(left)] == right.allele
        ) + int(right_neighbors[id(right)] == left.allele)
        return (
            -reciprocal,
            abs(left.locus.end - gap_start)
            + abs(right.locus.start - gap_end),
            left.annotation.line_number,
            right.annotation.line_number,
            left.allele,
            right.allele,
        )

    # The old implementation materialized the complete left x right product.
    # Only linked pairs can have reciprocal score 1/2; the best unlinked pair
    # is the independently closest block on each side. Enumerating these
    # O(L+R) candidates preserves the exact old comparison key.
    candidate_pairs: List[Tuple[PriorityBlock, PriorityBlock]] = [(
        min(left_blocks, key=left_key),
        min(right_blocks, key=right_key),
    )]
    for left_block in left_blocks:
        wanted = left_neighbors[id(left_block)]
        if not wanted:
            continue
        right_block = best_right_by_allele.get(wanted)
        if right_block is not None:
            candidate_pairs.append((left_block, right_block))
        reciprocal_right = best_right_by_allele_neighbor.get((
            wanted, left_block.allele,
        ))
        if reciprocal_right is not None:
            candidate_pairs.append((left_block, reciprocal_right))
    for right_block in right_blocks:
        wanted = right_neighbors[id(right_block)]
        if not wanted:
            continue
        left_block = best_left_by_allele.get(wanted)
        if left_block is not None:
            candidate_pairs.append((left_block, right_block))
        reciprocal_left = best_left_by_allele_neighbor.get((
            wanted, right_block.allele,
        ))
        if reciprocal_left is not None:
            candidate_pairs.append((reciprocal_left, right_block))

    left, right = min(candidate_pairs, key=lambda pair: pair_key(*pair))
    left_priority = _self_priority(left.facing_token)
    right_priority = _self_priority(right.facing_token)
    selected_side = "right" if right_priority > left_priority else "left"
    return left, right, selected_side


def _pair_priority_side(
    left: AnnotationRow,
    right: AnnotationRow,
    lift_by_allele: Mapping[str, object],
) -> Optional[str]:
    """Return the higher-priority side for two physical query neighbors."""
    try:
        _left, _right, selected_side = choose_neighboring_blocks(
            (left,),
            (right,),
            lift_by_allele,
            left.query_coord.end,
            right.query_coord.start,
        )
    except (KeyError, ValueError):
        return None
    return selected_side


def reconcile_query_overlaps(
    annotations: Sequence[AnnotationRow],
    lift_by_allele: Mapping[str, object],
) -> Tuple[List[AnnotationRow], Dict[str, int]]:
    """Assign overlapping query bases to the higher-priority block.

    Rows are swept in physical query order.  When the current row wins, the
    lower-priority suffix already on the stack is trimmed and the comparison
    is repeated against the preceding row.  This keeps the work proportional
    to the number of actual overlaps rather than comparing every row pair.
    """
    by_contig: Dict[str, List[AnnotationRow]] = {}
    for row in annotations:
        by_contig.setdefault(row.query_coord.chrom, []).append(row)
    output: List[AnnotationRow] = []
    stats = {
        "query_overlaps": 0,
        "query_overlap_bases": 0,
        "query_overlap_rows_removed": 0,
        "query_overlap_missing_priority": 0,
    }
    for contig in sorted(by_contig):
        ordered = sorted(by_contig[contig], key=lambda row: (
            row.query_coord.start,
            row.query_coord.end,
            row.line_number,
        ))
        stack: List[AnnotationRow] = []
        for original in ordered:
            current: Optional[AnnotationRow] = original
            while current is not None and stack:
                left = stack[-1]
                overlap_start = max(
                    left.query_coord.start, current.query_coord.start,
                )
                overlap_end = min(
                    left.query_coord.end, current.query_coord.end,
                )
                if overlap_end <= overlap_start:
                    break
                selected_side = _pair_priority_side(
                    left, current, lift_by_allele,
                )
                if selected_side is None:
                    stats["query_overlap_missing_priority"] += 1
                    break
                stats["query_overlaps"] += 1
                stats["query_overlap_bases"] += overlap_end - overlap_start
                if selected_side == "left":
                    # The right/lower-priority block loses its physical prefix.
                    new_start = max(current.query_coord.start, overlap_end)
                    if new_start >= current.query_coord.end:
                        current = None
                        stats["query_overlap_rows_removed"] += 1
                    else:
                        current = slice_annotation_query_interval(
                            current, new_start, current.query_coord.end,
                        )
                    break

                # The current/right block wins. Remove the lower-priority
                # suffix from the previous row, then compare against an older
                # active row in case the overlap chain continues.
                new_end = min(left.query_coord.end, overlap_start)
                stack.pop()
                if new_end > left.query_coord.start:
                    stack.append(slice_annotation_query_interval(
                        left, left.query_coord.start, new_end,
                    ))
                else:
                    stats["query_overlap_rows_removed"] += 1
            if current is not None:
                stack.append(current)
        output.extend(stack)
    output.sort(key=lambda row: (
        row.query_coord.chrom,
        row.query_coord.start,
        row.query_coord.end,
        row.line_number,
    ))
    return output, stats


def _signed_reference_gap(
    left: AnnotationRow,
    right: AnnotationRow,
    reference_index: Mapping[str, Tuple[int, int, int, int]],
) -> Optional[Tuple[int, ReferenceBoundary, ReferenceBoundary]]:
    try:
        left_boundary = reference_boundary(left, "right")
        right_boundary = reference_boundary(right, "left")
    except ValueError:
        return None
    if (
        not _same_reference(left_boundary, right_boundary, reference_index)
        or left_boundary.strand != right_boundary.strand
    ):
        return None
    if left_boundary.strand == "+":
        gap = right_boundary.position - left_boundary.position
    else:
        gap = left_boundary.position - right_boundary.position
    return gap, left_boundary, right_boundary


def reconcile_reference_overlaps(
    annotations: Sequence[AnnotationRow],
    lift_by_allele: Mapping[str, object],
    query_reader: core.FastaRegionReader,
    reference_index: Mapping[str, Tuple[int, int, int, int]],
) -> Tuple[List[AnnotationRow], Dict[str, int]]:
    """Convert lower-priority same-reference overlap into query insertion."""
    by_contig: Dict[str, List[AnnotationRow]] = {}
    for row in annotations:
        by_contig.setdefault(row.query_coord.chrom, []).append(row)
    output: List[AnnotationRow] = []
    stats = {
        "reference_overlaps": 0,
        "reference_overlap_bases": 0,
        "reference_overlap_missing_priority": 0,
        "reference_overlap_unprojectable": 0,
    }
    for contig in sorted(by_contig):
        ordered = sorted(by_contig[contig], key=lambda row: (
            row.query_coord.start,
            row.query_coord.end,
            row.line_number,
        ))
        for index in range(len(ordered) - 1):
            left = ordered[index]
            right = ordered[index + 1]
            relation = _signed_reference_gap(
                left, right, reference_index,
            )
            if relation is None or relation[0] >= 0:
                continue
            selected_side = _pair_priority_side(
                left, right, lift_by_allele,
            )
            if selected_side is None:
                stats["reference_overlap_missing_priority"] += 1
                continue
            gap, left_boundary, right_boundary = relation
            try:
                if selected_side == "left":
                    right = convert_reference_overlap_to_query_insertion(
                        right,
                        left_boundary.path,
                        left_boundary.position,
                        "left",
                        query_reader,
                    )
                    ordered[index + 1] = right
                else:
                    left = convert_reference_overlap_to_query_insertion(
                        left,
                        right_boundary.path,
                        right_boundary.position,
                        "right",
                        query_reader,
                    )
                    ordered[index] = left
            except (KeyError, ValueError):
                stats["reference_overlap_unprojectable"] += 1
                continue
            stats["reference_overlaps"] += 1
            stats["reference_overlap_bases"] += -gap
        output.extend(ordered)
    output.sort(key=lambda row: (
        row.query_coord.chrom,
        row.query_coord.start,
        row.query_coord.end,
        row.line_number,
    ))
    return output, stats


def _segment_query_endpoints(
    graph_cigar: str, row_name: str,
) -> Tuple[Tuple[str, int, str], Tuple[str, int, str]]:
    first: Optional[Tuple[str, int, str]] = None
    last: Optional[Tuple[str, int, str]] = None
    for segment in core.parse_reference_cigar_segments(graph_cigar, row_name):
        rpos = segment.start if segment.direction == ">" else segment.end
        for operation in segment.ops:
            if operation.op == "H":
                continue
            reference_size = core.ref_consume_pair(operation.op, operation.n)
            query_size = core.query_consume(operation.op, operation.n)
            before = rpos
            after = (
                rpos - reference_size
                if segment.direction == "<"
                else rpos + reference_size
            )
            if query_size:
                if first is None:
                    first = (segment.path, before, segment.direction)
                last = (segment.path, after, segment.direction)
            rpos = after
    if first is None or last is None:
        raise ValueError(f"{row_name}: graph CIGAR has no query-consuming operation")
    return first, last


def reference_boundary(
    annotation: AnnotationRow, physical_side: str,
) -> ReferenceBoundary:
    query_start, query_end = _segment_query_endpoints(
        annotation.graph_cigar, annotation.query_name,
    )
    if annotation.query_coord.strand == "+":
        endpoint = query_start if physical_side == "left" else query_end
        physical_strand = "+" if endpoint[2] == ">" else "-"
    else:
        endpoint = query_end if physical_side == "left" else query_start
        physical_strand = "-" if endpoint[2] == ">" else "+"
    return ReferenceBoundary(endpoint[0], endpoint[1], physical_strand)


def project_reference_position_to_query(
    annotation: AnnotationRow,
    reference_path: str,
    reference_position: int,
    physical_side: str,
) -> int:
    """Project one reference breakpoint into a neighboring query block.

    ``physical_side`` selects the occurrence closest to that assembly edge.
    This matters for repeated/multi-segment graph CIGARs.  Insertions at the
    requested reference coordinate contribute both query-axis boundaries as
    candidates; the edge rule deterministically selects the appropriate one.
    """
    wanted_path = core.path_key(reference_path)
    query_position = 0
    candidates: List[int] = []
    for segment in core.parse_reference_cigar_segments(
        annotation.graph_cigar, annotation.query_name,
    ):
        rpos = segment.start if segment.direction == ">" else segment.end
        same_path = core.path_key(segment.path) == wanted_path
        for operation in segment.ops:
            if operation.op == "H":
                continue
            reference_size = core.ref_consume_pair(operation.op, operation.n)
            query_size = core.query_consume(operation.op, operation.n)
            before = rpos
            after = (
                rpos - reference_size
                if segment.direction == "<"
                else rpos + reference_size
            )
            if same_path:
                if reference_size and min(before, after) <= reference_position <= max(
                    before, after,
                ):
                    if query_size:
                        offset = (
                            reference_position - before
                            if segment.direction == ">"
                            else before - reference_position
                        )
                        candidates.append(query_position + offset)
                    else:
                        candidates.append(query_position)
                elif not reference_size and reference_position == before:
                    candidates.extend((
                        query_position,
                        query_position + query_size,
                    ))
            query_position += query_size
            rpos = after
    if not candidates:
        raise ValueError(
            f"{annotation.query_name}: reference breakpoint "
            f"{reference_path}:{reference_position} is not represented by the "
            "neighboring graph CIGAR"
        )

    query_span = annotation.query_coord.end - annotation.query_coord.start
    physical_candidates = []
    for offset in candidates:
        if offset < 0 or offset > query_span:
            continue
        if annotation.query_coord.strand == "+":
            physical = annotation.query_coord.start + offset
        else:
            physical = annotation.query_coord.end - offset
        if annotation.query_coord.start <= physical <= annotation.query_coord.end:
            physical_candidates.append(physical)
    if not physical_candidates:
        raise ValueError(
            f"{annotation.query_name}: projected reference breakpoint lies "
            "outside the query annotation"
        )
    edge = (
        annotation.query_coord.start
        if physical_side == "left"
        else annotation.query_coord.end
    )
    return min(physical_candidates, key=lambda value: (abs(value - edge), value))


def _resolve_reference_path(
    path: str, index: Mapping[str, Tuple[int, int, int, int]],
) -> Optional[str]:
    for candidate in (
        path,
        core.strip_match_name(path),
        core.path_key(path),
    ):
        if candidate in index:
            return candidate
    return None


def annotation_targets_non_primary(
    annotation: AnnotationRow,
    primary_reference_index: Optional[
        Mapping[str, Tuple[int, int, int, int]]
    ],
) -> bool:
    """Return whether an alignment is on an alternative/novel target.

    Column 4 is authoritative. A CIGAR-only legacy row falls back to its
    reference-consuming graph paths. A row spanning any primary path is not
    penalized merely because it also encodes a promoted nested insertion.
    """
    if primary_reference_index is None:
        return False
    if annotation.reference_coord is not None:
        return _resolve_reference_path(
            annotation.reference_coord.chrom, primary_reference_index,
        ) is None
    paths = [
        segment.path
        for segment in core.parse_reference_cigar_segments(
            annotation.graph_cigar, annotation.query_name,
        )
        if segment.end > segment.start
    ]
    return bool(paths) and all(
        _resolve_reference_path(path, primary_reference_index) is None
        for path in paths
    )


def ownership_priority_score(
    annotation: AnnotationRow,
    score: float,
    primary_reference_index: Optional[
        Mapping[str, Tuple[int, int, int, int]]
    ],
) -> float:
    """Apply the half-priority rule to alternative/novel alignments."""
    if annotation_targets_non_primary(
        annotation, primary_reference_index,
    ):
        return score / 2.0
    return score


def _same_reference(
    left: ReferenceBoundary,
    right: ReferenceBoundary,
    reference_index: Mapping[str, Tuple[int, int, int, int]],
) -> bool:
    left_path = _resolve_reference_path(left.path, reference_index)
    right_path = _resolve_reference_path(right.path, reference_index)
    return left_path is not None and left_path == right_path


def gap_sequence_cost(sequence: str) -> float:
    """Count ACGT x1, acgt x10; ambiguity makes a gap ineligible (infinity)."""
    uppercase = count_unmasked(sequence)
    lowercase = sum(sequence.count(base) for base in "acgt")
    if uppercase + lowercase != len(sequence):
        return math.inf
    return uppercase + 10 * lowercase


def gap_is_eligible(
    gap_size: int,
    weighted_cost: float,
    maximum_gap: int = DEFAULT_MAXIMUM_GAP,
) -> bool:
    """Select nonempty query gaps using only the strict weighted cutoff."""
    return gap_size > 0 and math.isfinite(weighted_cost) and weighted_cost < maximum_gap


def discover_gap_tasks(
    annotations: Sequence[AnnotationRow],
    lift_by_allele: Mapping[str, object],
    query_reader: core.FastaRegionReader,
    reference_index: Mapping[str, Tuple[int, int, int, int]],
    query_genome: str,
    maximum_gap: int = DEFAULT_MAXIMUM_GAP,
) -> Tuple[List[GapTask], Dict[str, int]]:
    by_contig: Dict[str, List[AnnotationRow]] = {}
    for row in annotations:
        by_contig.setdefault(row.query_coord.chrom, []).append(row)

    tasks: List[GapTask] = []
    stats = {
        "internal_gaps": 0,
        "eligible_gaps": 0,
        "masked_or_large": 0,
        "missing_priority": 0,
        "unresolvable_reference_boundary": 0,
        "non_primary_reference_boundary": 0,
        "zero_reference": 0,
        "query_insertion": 0,
        "unprojectable_tandem": 0,
        "tandem_duplication": 0,
        "bounded_reference": 0,
        "one_sided_reference": 0,
    }
    for contig in sorted(by_contig):
        if contig not in query_reader.index:
            raise KeyError(f"query contig {contig!r} is absent from the FASTA index")
        contig_clusters = _clusters(by_contig[contig])
        for left_cluster, right_cluster in zip(
            contig_clusters, contig_clusters[1:],
        ):
            _left_start, gap_start, left_members = left_cluster
            gap_end, _right_end, right_members = right_cluster
            if gap_end < gap_start:
                continue
            stats["internal_gaps"] += 1
            gap_size = gap_end - gap_start
            if gap_size:
                sequence = query_reader.fetch(contig, gap_start, gap_end, "+")
                weighted_cost = gap_sequence_cost(sequence)
                if not gap_is_eligible(gap_size, weighted_cost, maximum_gap):
                    stats["masked_or_large"] += 1
                    continue
            left_edge_rows = tuple(
                row for row in left_members
                if row.query_coord.end == gap_start
            )
            right_edge_rows = tuple(
                row for row in right_members
                if row.query_coord.start == gap_end
            )
            try:
                left_block, right_block, selected_side = choose_neighboring_blocks(
                    left_edge_rows,
                    right_edge_rows,
                    lift_by_allele,
                    gap_start,
                    gap_end,
                )
                left_boundary = reference_boundary(
                    left_block.annotation, "right",
                )
                right_boundary = reference_boundary(
                    right_block.annotation, "left",
                )
            except (KeyError, ValueError):
                stats["missing_priority"] += 1
                continue

            # Alternative and novel loci are immutable templates at this
            # stage. Do not fill or extend across a gap touching one, even if
            # the other (selected) side is primary-reference backed.
            if (
                left_block.annotation.alternative_intervals is not None
                or right_block.annotation.alternative_intervals is not None
                or _resolve_reference_path(
                    left_boundary.path, reference_index,
                ) is None
                or _resolve_reference_path(
                    right_boundary.path, reference_index,
                ) is None
            ):
                stats["non_primary_reference_boundary"] += 1
                continue

            # A neighboring row can carry a self-referential graph CIGAR (a
            # reference-free/novel block whose path is its own assembly
            # contig).  Such a boundary cannot anchor a reference window;
            # skip the gap instead of failing the task at alignment time.
            selected_boundary_path = (
                right_boundary.path
                if selected_side == "right"
                else left_boundary.path
            )
            if _resolve_reference_path(
                selected_boundary_path, reference_index,
            ) is None:
                stats["unresolvable_reference_boundary"] += 1
                continue

            selected = (
                right_block.annotation
                if selected_side == "right"
                else left_block.annotation
            )
            # Opposite reference strands (e.g. an inversion breakpoint) have
            # no signed reference gap; treat them as different references so
            # the gap is filled one-sided from the selected block.
            same_reference = (
                _same_reference(left_boundary, right_boundary, reference_index)
                and left_boundary.strand == right_boundary.strand
            )
            reference_gap_size: Optional[int] = None
            insertion_start: Optional[int] = None
            insertion_end: Optional[int] = None
            mode = ""
            if same_reference:
                selected_boundary = (
                    right_boundary if selected_side == "right" else left_boundary
                )
                reference_gap_size = (
                    right_boundary.position - left_boundary.position
                    if selected_boundary.strand == "+"
                    else left_boundary.position - right_boundary.position
                )
                if reference_gap_size == 0 and gap_size > 0:
                    # The query interval is absent from both neighboring rows
                    # but the two reference breakpoints touch. Preserve it as
                    # a pure insertion instead of silently dropping the gap.
                    insertion_start = gap_start
                    insertion_end = gap_end
                    mode = "pure-insertion"
                    stats["zero_reference"] += 1
                    stats["query_insertion"] += 1
                elif reference_gap_size < 0:
                    try:
                        if selected_side == "left":
                            insertion_start = gap_start
                            insertion_end = project_reference_position_to_query(
                                right_block.annotation,
                                left_boundary.path,
                                left_boundary.position,
                                "left",
                            )
                            if insertion_end <= gap_end:
                                raise ValueError(
                                    "right block does not contribute query "
                                    "sequence across the reference overlap"
                                )
                        else:
                            insertion_start = project_reference_position_to_query(
                                left_block.annotation,
                                right_boundary.path,
                                right_boundary.position,
                                "right",
                            )
                            insertion_end = gap_end
                            if insertion_start >= gap_start:
                                raise ValueError(
                                    "left block does not contribute query "
                                    "sequence across the reference overlap"
                                )
                    except ValueError:
                        stats["unprojectable_tandem"] += 1
                        continue
                    mode = "tandem-duplication"

            # Zero query length needs a task only for a reference overlap.
            # Positive reference gaps are emitted by deletion discovery;
            # touching on both axes needs no new row.
            if gap_size == 0 and mode != "tandem-duplication":
                continue

            if mode == "tandem-duplication":
                if insertion_start is None or insertion_end is None:
                    stats["unprojectable_tandem"] += 1
                    continue
                insertion_size = insertion_end - insertion_start
                if insertion_size <= 0:
                    stats["unprojectable_tandem"] += 1
                    continue
                insertion_sequence = query_reader.fetch(
                    contig, insertion_start, insertion_end, "+",
                )
                if not gap_is_eligible(
                    insertion_size, gap_sequence_cost(insertion_sequence), maximum_gap,
                ):
                    stats["masked_or_large"] += 1
                    continue
                stats["tandem_duplication"] += 1

            # Align the complete gap on both axes even when a large deletion
            # leaves only a few unaligned query bases. A reference/query size
            # ratio would route those cases to a short one-sided rescue window.
            # Query neighbors already share a contig; same_reference also
            # requires a shared reference chromosome and traversal direction.
            if mode in {"pure-insertion", "tandem-duplication"}:
                pass
            elif (
                same_reference
                and reference_gap_size is not None
                and 0 < reference_gap_size
                # The smaller of the two gaps sets the size cut.
                and min(gap_size, reference_gap_size) < maximum_gap
            ):
                mode = "bounded"
                stats["bounded_reference"] += 1
            else:
                mode = "one-sided"
                stats["one_sided_reference"] += 1

            index = len(tasks) + 1
            tasks.append(GapTask(
                index=index,
                name=f"gap_{query_genome}_{index}",
                contig=contig,
                start=gap_start,
                end=gap_end,
                left=left_block.annotation,
                right=right_block.annotation,
                selected=selected,
                selected_side=selected_side,
                left_boundary=left_boundary,
                right_boundary=right_boundary,
                mode=mode,
                reference_gap_size=reference_gap_size,
                insertion_start=insertion_start,
                insertion_end=insertion_end,
            ))
            stats["eligible_gaps"] += 1
    return tasks, stats


def _reference_window(
    task: GapTask,
    reference_reader: core.FastaRegionReader,
    anchor: int,
    maximum_reference_extension: int,
) -> Tuple[str, int, int, str]:
    if task.mode == "bounded":
        path = _resolve_reference_path(
            task.left_boundary.path, reference_reader.index,
        )
        if path is None:
            raise KeyError(
                f"reference path {task.left_boundary.path!r} is absent from the FAI"
            )
        # The signed-positive check performed during discovery guarantees that
        # traversal from the left query block reaches the right block in the
        # higher-priority block's reference direction.
        selected_boundary = (
            task.right_boundary
            if task.selected_side == "right"
            else task.left_boundary
        )
        strand = selected_boundary.strand
        if strand == "+":
            start = task.left_boundary.position - anchor
            end = task.right_boundary.position + anchor
        else:
            start = task.right_boundary.position - anchor
            end = task.left_boundary.position + anchor
    else:
        boundary = (
            task.left_boundary
            if task.selected_side == "left"
            else task.right_boundary
        )
        path = _resolve_reference_path(boundary.path, reference_reader.index)
        if path is None:
            raise KeyError(f"reference path {boundary.path!r} is absent from the FAI")
        strand = boundary.strand
        gap_size = task.end - task.start
        extension = (
            min(maximum_reference_extension, 3 * gap_size)
            if gap_size < 100
            else maximum_reference_extension
        )
        position = boundary.position
        if task.selected_side == "left":
            if strand == "+":
                start, end = position, position + extension
            else:
                start, end = position - extension, position
        else:
            if strand == "+":
                start, end = position - extension, position
            else:
                start, end = position, position + extension

    contig_size = reference_reader.index[path][0]
    start = max(0, min(start, contig_size))
    end = max(start, min(end, contig_size))
    # A one-sided window is empty when the selected boundary sits at a
    # reference contig end and the search extends past it.  There is no
    # reference to align, so the gap stays a pure insertion at that boundary.
    if end <= start and task.mode == "bounded":
        raise ValueError(f"{task.name}: empty reference alignment window")
    return path, start, end, strand


def _query_window(
    task: GapTask,
    query_reader: core.FastaRegionReader,
    anchor: int,
) -> Tuple[int, int, int, int]:
    contig_size = query_reader.index[task.contig][0]
    if task.mode == "bounded":
        start = max(0, task.start - anchor)
        end = min(contig_size, task.end + anchor)
    else:
        start = task.start
        end = task.end
    left_anchor = task.start - start
    right_anchor = end - task.end
    return start, end, left_anchor, right_anchor


def _reference_coord_from_cigar(graph_cigar: str, row_name: str) -> core.Coord:
    segments = core.parse_reference_cigar_segments(graph_cigar, row_name)
    if not segments:
        raise ValueError(f"{row_name}: empty gap graph CIGAR")
    paths = {segment.path for segment in segments}
    directions = {segment.direction for segment in segments}
    if len(paths) != 1 or len(directions) != 1:
        raise ValueError(f"{row_name}: gap graph CIGAR is not one reference interval")
    start = min(segment.start for segment in segments)
    end = max(segment.end for segment in segments)
    direction = next(iter(directions))
    return core.Coord(next(iter(paths)), start, end, "+" if direction == ">" else "-")


def _primary_reference_coord(graph_cigar: str, row_name: str) -> core.Coord:
    """Return the main (first named) reference interval in one graph CIGAR."""
    segments = core.parse_reference_cigar_segments(graph_cigar, row_name)
    if not segments:
        raise ValueError(f"{row_name}: empty graph CIGAR")
    main = [segment for segment in segments if segment.is_main]
    if not main:
        direction, path, _length, cursor = segments[0].main_anchor
        return core.Coord(path, cursor, cursor, "+" if direction == ">" else "-")
    segment = main[0]
    return core.Coord(
        segment.path,
        min(s.start for s in main),
        max(s.end for s in main),
        "+" if segment.direction == ">" else "-",
    )


def _reference_alignment_text(graph_cigar: str, row_name: str) -> str:
    """Summarize all reference intervals represented by a graph CIGAR."""
    grouped: Dict[Tuple[str, str], List[Tuple[int, int]]] = {}
    for segment in core.parse_reference_cigar_segments(graph_cigar, row_name):
        if segment.end <= segment.start:
            continue
        strand = "+" if segment.direction == ">" else "-"
        grouped.setdefault((segment.path, strand), []).append((
            min(segment.start, segment.end),
            max(segment.start, segment.end),
        ))
    output: List[str] = []
    for (path, strand), intervals in sorted(grouped.items()):
        intervals.sort()
        start, end = intervals[0]
        for next_start, next_end in intervals[1:]:
            if next_start <= end:
                end = max(end, next_end)
            else:
                output.append(f"{path}:{start}-{end}{strand}")
                start, end = next_start, next_end
        output.append(f"{path}:{start}-{end}{strand}")
    return ";".join(output) or "."


def _refresh_annotation(
    row: AnnotationRow,
    graph_cigar: str,
    query_coord: Optional[core.Coord] = None,
) -> AnnotationRow:
    query_coord = query_coord or row.query_coord
    observed = core.graph_cigar_query_span(graph_cigar, row.query_name)
    expected = query_coord.end - query_coord.start
    if observed != expected:
        raise ValueError(
            f"{row.query_name}: reconciled graph CIGAR spans {observed} query "
            f"bases, expected {expected} from {coord_text(query_coord)}"
        )
    return dataclasses.replace(
        row,
        query_coord=query_coord,
        graph_cigar=graph_cigar,
        reference_coord=_primary_reference_coord(
            graph_cigar, row.query_name,
        ),
        reference_alignment=_reference_alignment_text(
            graph_cigar, row.query_name,
        ),
    )


def _query_axis_slice(
    coord: core.Coord, physical_start: int, physical_end: int,
) -> Tuple[int, int]:
    physical_start = max(coord.start, min(physical_start, coord.end))
    physical_end = max(physical_start, min(physical_end, coord.end))
    if coord.strand == "+":
        return physical_start - coord.start, physical_end - coord.start
    return coord.end - physical_end, coord.end - physical_start


def slice_annotation_query_interval(
    row: AnnotationRow, physical_start: int, physical_end: int,
) -> AnnotationRow:
    """Trim one row on the physical assembly axis and reproject reference."""
    if physical_end <= physical_start:
        raise ValueError(f"{row.query_name}: query reconciliation removed the row")
    qstart, qend = _query_axis_slice(
        row.query_coord, physical_start, physical_end,
    )
    graph_cigar = core.slice_reference_cigar_by_query(
        row.graph_cigar,
        qstart,
        qend,
        row.query_name,
        include_left_boundary_deletions=False,
    )
    return _refresh_annotation(
        row,
        graph_cigar,
        core.Coord(
            row.query_coord.chrom,
            physical_start,
            physical_end,
            row.query_coord.strand,
        ),
    )


def slice_annotation_query_intervals(
    row: AnnotationRow,
    physical_intervals: Sequence[Tuple[int, int]],
) -> Dict[Tuple[int, int], AnnotationRow]:
    """Materialize many disjoint slices without K full CIGAR rescans.

    A balanced recursive partition makes each graph-CIGAR operation appear in
    at most O(log K) intermediate slices. The former per-label loop scanned
    the complete row K times, which became quadratic when both a merged row's
    PA count and its CIGAR operation count grew together.
    """
    intervals = sorted(set(
        (max(row.query_coord.start, int(start)),
         min(row.query_coord.end, int(end)))
        for start, end in physical_intervals
        if int(end) > int(start)
    ))
    if not intervals:
        return {}
    for index, (start, end) in enumerate(intervals):
        if end <= start:
            raise ValueError(f"{row.query_name}: empty ownership slice")
        if index and intervals[index - 1][1] > start:
            raise ValueError(
                f"{row.query_name}: finalized PA ownership slices overlap: "
                f"{intervals[index - 1]} and {(start, end)}"
            )

    output: Dict[Tuple[int, int], AnnotationRow] = {}

    def materialize(
        parent: AnnotationRow,
        wanted: Sequence[Tuple[int, int]],
    ) -> None:
        if len(wanted) == 1:
            interval = wanted[0]
            if interval == (
                parent.query_coord.start, parent.query_coord.end,
            ):
                output[interval] = parent
            else:
                output[interval] = slice_annotation_query_interval(
                    parent, interval[0], interval[1],
                )
            return
        middle = len(wanted) // 2
        left_wanted = wanted[:middle]
        right_wanted = wanted[middle:]
        for subset in (left_wanted, right_wanted):
            subset_start = subset[0][0]
            subset_end = subset[-1][1]
            if (
                subset_start == parent.query_coord.start
                and subset_end == parent.query_coord.end
            ):
                child = parent
            else:
                child = slice_annotation_query_interval(
                    parent, subset_start, subset_end,
                )
            materialize(child, subset)

    materialize(row, intervals)
    return output


def _insert_query_payload_at_edge(
    graph_cigar: str, payload: str, *, at_start: bool,
) -> str:
    if not payload:
        return graph_cigar
    insertion = f"{len(payload)}I{payload}"
    markers = list(re.finditer(r"([<>])([^:<>]+):", graph_cigar))
    if not markers:
        raise ValueError("cannot add an insertion to an empty graph CIGAR")
    if at_start:
        body_start = markers[0].end()
        leading_h = re.match(r"\d+H", graph_cigar[body_start:])
        position = body_start + (leading_h.end() if leading_h else 0)
    else:
        trailing_h = re.search(r"\d+H$", graph_cigar)
        position = trailing_h.start() if trailing_h else len(graph_cigar)
    return graph_cigar[:position] + insertion + graph_cigar[position:]


def convert_reference_overlap_to_query_insertion(
    row: AnnotationRow,
    reference_path: str,
    reference_position: int,
    physical_side: str,
    query_reader: core.FastaRegionReader,
) -> AnnotationRow:
    """Remove a lower-priority reference overlap but retain its query bases.

    The reference breakpoint is projected into the row, the non-owning query
    edge is removed from the aligned CIGAR, and those exact query bases are
    reinserted at the same query-side edge as a pure ``I`` operation.
    """
    split = project_reference_position_to_query(
        row, reference_path, reference_position, physical_side,
    )
    if physical_side == "left":
        insertion_start, insertion_end = row.query_coord.start, split
        kept_start, kept_end = split, row.query_coord.end
    else:
        insertion_start, insertion_end = split, row.query_coord.end
        kept_start, kept_end = row.query_coord.start, split
    if insertion_end <= insertion_start or kept_end <= kept_start:
        raise ValueError(
            f"{row.query_name}: reference-overlap projection produced an "
            "empty insertion or retained alignment"
        )

    qstart, qend = _query_axis_slice(row.query_coord, kept_start, kept_end)
    retained = core.slice_reference_cigar_by_query(
        row.graph_cigar,
        qstart,
        qend,
        row.query_name,
        include_left_boundary_deletions=False,
    )
    payload = query_reader.fetch(
        row.query_coord.chrom, insertion_start, insertion_end, "+",
    )
    # CIGAR query order follows query_coord.strand, not forward assembly order.
    if row.query_coord.strand == "-":
        payload = core.revcomp(payload)
    insertion_at_start = (
        physical_side == "left"
        if row.query_coord.strand == "+"
        else physical_side == "right"
    )
    reconciled = _insert_query_payload_at_edge(
        retained, payload, at_start=insertion_at_start,
    )
    return _refresh_annotation(row, reconciled)


def _merge_intervals(
    intervals: Iterable[Tuple[int, int]],
) -> List[Tuple[int, int]]:
    ordered = sorted((start, end) for start, end in intervals if end > start)
    if not ordered:
        return []
    output = [ordered[0]]
    for start, end in ordered[1:]:
        old_start, old_end = output[-1]
        if start <= old_end:
            output[-1] = (old_start, max(old_end, end))
        else:
            output.append((start, end))
    return output


def _lift_has_infinite_ownership(lift: object) -> bool:
    return any(
        _extension_parts(token)[1] == "inf"
        for token in (lift.left_extension, lift.right_extension)
    )


def select_effective_annotations_for_gap_analysis(
    annotations: Sequence[AnnotationRow],
    lift_by_allele: Mapping[str, object],
    query_genome: str,
    max_impute: int = DEFAULT_MAX_IMPUTE,
) -> Tuple[List[AnnotationRow], Dict[str, int]]:
    """Apply the VCF ownership rule before discovering additive rows.

    Existing input rows remain immutable in the output file.  This function
    builds only the analysis view used for query-gap alignment and synthetic
    deletion discovery.  Every finite GenomeLift interval is a sentinel-score
    mask, including finite blocks for which no graph-CIGAR row survived.  A
    pure ``-inf`` row contributes analysis sequence only where it wins the
    shared score sweep and its complete alignment score is at least 1000.

    Rows containing a finite ownership name remain available as ordinary
    alignment context.  Rows with no matching GenomeLift name are also kept
    for backward compatibility (for example, rows added by an older run).
    """
    valid_regions_by_sample_contig: Dict[
        Tuple[str, str], List[Tuple[int, int]]
    ] = {}
    for lift in lift_by_allele.values():
        if _lift_has_infinite_ownership(lift):
            continue
        start, end = apply_interval_extensions_to_coord(
            lift.locus.start,
            lift.locus.end,
            lift.locus.strand,
            lift.left_extension,
            lift.right_extension,
            max_impute,
        )
        if end > start:
            valid_regions_by_sample_contig.setdefault(
                (query_genome, lift.locus.chrom), []
            ).append((start, end))
    valid_regions_by_sample_contig = {
        key: _merge_intervals(intervals)
        for key, intervals in valid_regions_by_sample_contig.items()
    }

    retained: List[AnnotationRow] = []
    infinite_rows: Dict[str, AnnotationRow] = {}
    candidates_by_sample_contig: Dict[
        Tuple[str, str], List[Tuple[int, int, float, str, int]]
    ] = {}
    stats = {
        "finite_or_legacy_rows": 0,
        "infinite_rows": 0,
        "infinite_rows_below_score": 0,
        "infinite_rows_selected": 0,
        "infinite_rows_excluded": 0,
        "infinite_selected_bases": 0,
        "infinite_competing_bases": 0,
    }

    for row_index, annotation in enumerate(annotations):
        matching_lifts = [
            lift_by_allele[allele]
            for allele in query_name_parts(annotation.query_name)
            if (
                allele in lift_by_allele
                and lift_by_allele[allele].locus.chrom
                == annotation.query_coord.chrom
            )
        ]
        infinite_lifts = [
            lift for lift in matching_lifts
            if _lift_has_infinite_ownership(lift)
        ]
        if not matching_lifts or len(infinite_lifts) != len(matching_lifts):
            retained.append(annotation)
            stats["finite_or_legacy_rows"] += 1
            continue

        stats["infinite_rows"] += 1
        score = infinite_fallback_alignment_score(annotation.graph_cigar)
        if score < MIN_INFINITE_FALLBACK_ALIGNMENT_SCORE:
            stats["infinite_rows_below_score"] += 1
            stats["infinite_rows_excluded"] += 1
            continue

        row_key = f"{annotation.line_number}\x1f{row_index}"
        candidate_intervals = _merge_intervals(
            (
                max(annotation.query_coord.start, lift.locus.start),
                min(annotation.query_coord.end, lift.locus.end),
            )
            for lift in infinite_lifts
        )
        if not candidate_intervals:
            stats["infinite_rows_excluded"] += 1
            continue
        infinite_rows[row_key] = annotation
        bucket = candidates_by_sample_contig.setdefault(
            (query_genome, annotation.query_coord.chrom), []
        )
        for start, end in candidate_intervals:
            bucket.append((
                start,
                end,
                score,
                row_key,
                annotation.line_number,
            ))

    selected_by_row, selected_bases, competing_bases = (
        resolve_infinite_fallback_candidates(
            candidates_by_sample_contig,
            valid_regions_by_sample_contig,
        )
    )
    for row_key, annotation in infinite_rows.items():
        intervals = _merge_intervals(selected_by_row.get(row_key, ()))
        if not intervals:
            stats["infinite_rows_excluded"] += 1
            continue
        stats["infinite_rows_selected"] += 1
        for start, end in intervals:
            retained.append(slice_annotation_query_interval(
                annotation, start, end,
            ))

    retained.sort(key=lambda row: (
        row.query_coord.chrom,
        row.query_coord.start,
        row.query_coord.end,
        row.line_number,
    ))
    stats["infinite_selected_bases"] = selected_bases
    stats["infinite_competing_bases"] = competing_bases
    return retained, stats


def read_ownership_lift_rows(
    path: str, query_genome: str,
) -> List[OwnershipLiftRow]:
    """Read the exact GenomeLift rows that a sparse override may replace."""
    rows: List[OwnershipLiftRow] = []
    seen = set()
    with open(path, "rt") as handle:
        for line_number, raw in enumerate(handle, 1):
            if not raw.strip() or raw.startswith("#"):
                continue
            fields = raw.rstrip("\r\n").split("\t")
            if not fields or fields[0] == "allelename":
                continue
            if len(fields) < 14 or fields[0] in {"DEL", "NA"}:
                continue
            try:
                genome = parse_allele_name(fields[0])[4]
            except ValueError:
                continue
            if genome != query_genome:
                continue
            match = re.fullmatch(r"part_(\d+)", fields[6].strip())
            part_index = int(match.group(1)) if match else 0

            def part_value(value: str) -> str:
                values = value.split(";")
                if part_index:
                    if len(values) < part_index:
                        raise ValueError(
                            f"{path}:{line_number}: part_{part_index} lacks "
                            f"its semicolon-delimited value in {value!r}"
                        )
                    return values[part_index - 1].strip()
                return value.strip()

            locus = core.parse_coord(part_value(fields[2]))
            if locus is None:
                raise ValueError(
                    f"{path}:{line_number}: malformed assembly coordinate "
                    f"{fields[2]!r}"
                )
            allele = fields[0]
            if allele in seen:
                raise ValueError(
                    f"{path}:{line_number}: duplicate query PA {allele!r}"
                )
            seen.add(allele)
            rows.append(OwnershipLiftRow(
                line_number=line_number,
                fields=tuple(fields),
                allele=allele,
                locus=locus,
                part_index=part_index,
                left_extension=part_value(fields[12]),
                right_extension=part_value(fields[13]),
            ))
    if not rows:
        raise ValueError(
            f"no GenomeLift PA rows found for {query_genome!r}: {path}"
        )
    return rows


def annotation_mapped_query_intervals(
    annotation: AnnotationRow,
) -> List[Tuple[int, int]]:
    """Return assembly intervals paired to a graph base by =/M/X."""
    local_position = 0
    physical_intervals: List[Tuple[int, int]] = []
    for segment in core.parse_reference_cigar_segments(
        annotation.graph_cigar, annotation.query_name,
    ):
        for operation in segment.ops:
            query_size = core.query_consume(operation.op, operation.n)
            if operation.op in {"=", "M", "X"} and query_size:
                local_start = local_position
                local_end = local_position + query_size
                if annotation.query_coord.strand == "+":
                    start = annotation.query_coord.start + local_start
                    end = annotation.query_coord.start + local_end
                else:
                    start = annotation.query_coord.end - local_end
                    end = annotation.query_coord.end - local_start
                physical_intervals.append((start, end))
            local_position += query_size
    expected = annotation.query_coord.end - annotation.query_coord.start
    if local_position != expected:
        raise ValueError(
            f"{annotation.query_name}: graph CIGAR consumes {local_position} "
            f"query bases but {coord_text(annotation.query_coord)} spans "
            f"{expected}"
        )
    return _merge_intervals(physical_intervals)


def _intersect_interval_lists(
    left: Sequence[Tuple[int, int]],
    right: Sequence[Tuple[int, int]],
) -> List[Tuple[int, int]]:
    output: List[Tuple[int, int]] = []
    left_index = 0
    right_index = 0
    while left_index < len(left) and right_index < len(right):
        start = max(left[left_index][0], right[right_index][0])
        end = min(left[left_index][1], right[right_index][1])
        if end > start:
            output.append((start, end))
        if left[left_index][1] <= right[right_index][1]:
            left_index += 1
        else:
            right_index += 1
    return output


def _intersect_sorted_intervals_with_one(
    intervals: Sequence[Tuple[int, int]],
    start: int,
    end: int,
) -> List[Tuple[int, int]]:
    """Intersect merged/sorted intervals with one interval in O(log N + K)."""
    if end <= start or not intervals:
        return []
    interval_index = bisect.bisect_left(intervals, (start,))
    if interval_index and intervals[interval_index - 1][1] > start:
        interval_index -= 1
    output: List[Tuple[int, int]] = []
    while interval_index < len(intervals):
        interval_start, interval_end = intervals[interval_index]
        if interval_start >= end:
            break
        overlap_start = max(start, interval_start)
        overlap_end = min(end, interval_end)
        if overlap_end > overlap_start:
            output.append((overlap_start, overlap_end))
        interval_index += 1
    return output


def _uncovered_pieces(
    start: int, end: int, union: Sequence[Tuple[int, int]],
) -> List[Tuple[int, int]]:
    """Subtract merged/sorted coverage from one interval in O(log N + K)."""
    if end <= start:
        return []
    if not union:
        return [(start, end)]
    index = bisect.bisect_left(union, (start,))
    if index and union[index - 1][1] > start:
        index -= 1
    output: List[Tuple[int, int]] = []
    cursor = start
    while index < len(union) and cursor < end:
        covered_start, covered_end = union[index]
        if covered_start >= end:
            break
        if covered_start > cursor:
            output.append((cursor, min(end, covered_start)))
        cursor = max(cursor, covered_end)
        index += 1
    if cursor < end:
        output.append((cursor, end))
    return output


def _score_annotation_cigar(item: Tuple[int, str]) -> Tuple[int, float]:
    key, graph_cigar = item
    return key, infinite_fallback_alignment_score(graph_cigar)


def _score_annotations_parallel(
    rows: Sequence[AnnotationRow], processes: int,
) -> Dict[int, float]:
    """Score eligible resurrection rows, in parallel when worthwhile."""
    items = [(id(row), row.graph_cigar) for row in rows]
    worker_count = min(max(1, processes), len(items))
    if worker_count > 1 and len(items) >= 32:
        chunksize = max(1, len(items) // (worker_count * 4))
        with mp.get_context("fork").Pool(processes=worker_count) as pool:
            return dict(pool.imap_unordered(
                _score_annotation_cigar, items, chunksize,
            ))
    return dict(map(_score_annotation_cigar, items))


def _winning_ownership_segments(
    candidates: Sequence[OwnershipCandidate],
) -> List[Tuple[int, int, str, int, bool]]:
    """Sweep one contig while retaining only its single active PA owner."""
    if not candidates:
        return []
    events: List[Tuple[int, int, int]] = []
    for candidate_id, candidate in enumerate(candidates):
        if candidate.end <= candidate.start:
            continue
        events.append((candidate.start, 1, candidate_id))
        events.append((candidate.end, 0, candidate_id))
    events.sort(key=lambda value: (value[0], value[1], value[2]))

    active = set()
    priority_heap: List[Tuple[int, int, int, str, int, int]] = []
    output: List[Tuple[int, int, str, int, bool]] = []
    previous: Optional[int] = None
    event_index = 0
    while event_index < len(events):
        coordinate = events[event_index][0]
        if previous is not None and coordinate > previous:
            while priority_heap and priority_heap[0][-1] not in active:
                heapq.heappop(priority_heap)
            if priority_heap:
                winner = candidates[priority_heap[0][-1]]
                if (
                    output
                    and output[-1][1] == previous
                    and output[-1][2] == winner.allele
                    and output[-1][3] == winner.tier
                    and output[-1][4] == winner.non_primary
                ):
                    output[-1] = (
                        output[-1][0], coordinate, winner.allele, winner.tier,
                        winner.non_primary,
                    )
                else:
                    output.append((
                        previous, coordinate, winner.allele, winner.tier,
                        winner.non_primary,
                    ))

        while event_index < len(events) and events[event_index][0] == coordinate:
            _coordinate, event_type, candidate_id = events[event_index]
            candidate = candidates[candidate_id]
            if event_type == 1:
                active.add(candidate_id)
                # Highest tier, score, and span win. PA and source line are
                # stable ascending tie-breakers.
                heapq.heappush(priority_heap, (
                    -candidate.tier,
                    -candidate.score,
                    -(candidate.end - candidate.start),
                    candidate.allele,
                    candidate.line_number,
                    candidate_id,
                ))
            else:
                active.discard(candidate_id)
            event_index += 1
        previous = coordinate
    return output


def _interval_lists_overlap(
    left: Sequence[Tuple[int, int]],
    right: Sequence[Tuple[int, int]],
) -> bool:
    """Return whether two sorted/unsorted half-open interval sets overlap."""
    return bool(_intersect_interval_lists(
        _merge_intervals(left), _merge_intervals(right),
    ))


def _suppress_contained_resurrected_pas(
    candidates_by_contig: Mapping[str, Sequence[OwnershipCandidate]],
) -> set:
    """Discard a resurrected PA contained by another resurrected PA.

    Callers must score and threshold candidates before this function. It
    avoids allowing a short inner resurrected PA to split one outer PA into
    two disconnected ownership islands. Equal spans are not containment;
    those continue to use alignment score and the stable sweep tie-breakers.
    """
    suppressed = set()
    for candidates in candidates_by_contig.values():
        intervals_by_allele: Dict[str, List[Tuple[int, int]]] = {}
        for candidate in candidates:
            if candidate.tier != OWNERSHIP_TIER_RESURRECTED:
                continue
            intervals_by_allele.setdefault(candidate.allele, []).append((
                candidate.start, candidate.end,
            ))
        envelopes = []
        for allele, intervals in intervals_by_allele.items():
            merged = _merge_intervals(intervals)
            if not merged:
                continue
            start = min(value[0] for value in merged)
            end = max(value[1] for value in merged)
            envelopes.append((start, end, allele))
        envelopes.sort(key=lambda value: (
            value[0], -value[1], value[2],
        ))
        active_outer: Optional[Tuple[int, int, str]] = None
        for start, end, allele in envelopes:
            if active_outer is not None:
                outer_start, outer_end, _outer_allele = active_outer
                if (
                    outer_end > start
                    and outer_end >= end
                    and (outer_start < start or outer_end > end)
                ):
                    suppressed.add(allele)
                    continue
                # Starts are nondecreasing, so the previous interval with the
                # farthest end is the only one that can contain this or any
                # later interval. Replacing it keeps the scan linear after
                # sorting even for a dense overlap pileup.
                if end <= outer_end:
                    continue
            active_outer = (start, end, allele)
    return suppressed


def determine_final_pa_ownership(
    annotations: Sequence[AnnotationRow],
    lift_rows: Sequence[OwnershipLiftRow],
    processes: int = 1,
    primary_reference_index: Optional[
        Mapping[str, Tuple[int, int, int, int]]
    ] = None,
    resurrected_alleles_out: Optional[set] = None,
) -> Tuple[
    Dict[str, Tuple[int, int]],
    Dict[str, Tuple[str, str]],
    Dict[str, int],
]:
    """Re-elect one connected ownership core per PA from graph evidence.

    Mapped finite PAs have the highest tier. Former ``-inf`` PAs whose full
    alignment score is >=1000 are resurrected at that score. Within either
    tier, alternative/novel-target alignments receive half priority. A
    score-qualified outer resurrected PA consumes a fully contained
    resurrected PA for gap-fill ownership unless that would let a non-primary
    outer suppress a primary inner PA. Contained qualified PAs remain marked
    for the later pseudo-linear assignment, where resurrection is the lowest
    region tier rather than a GenomeLift class.
    Unmapped-only PAs that overlap mapped evidence are discarded. A partially
    mapped PA may retain only the low-priority sequence connected to its
    winning mapped core.
    """
    lift_by_allele = {row.allele: row for row in lift_rows}
    candidates_by_contig: Dict[str, List[OwnershipCandidate]] = {}
    mapped_rows_by_allele: Dict[str, float] = {}
    resurrectable_rows_by_allele: Dict[str, float] = {}

    # Lowest-priority ownership covers wholly unmapped PAs and the clipped or
    # insertion-only portion of partially mapped PAs.
    for row in lift_rows:
        candidates_by_contig.setdefault(row.locus.chrom, []).append(
            OwnershipCandidate(
                row.locus.start,
                row.locus.end,
                row.allele,
                OWNERSHIP_TIER_UNMAPPED,
                0,
                row.line_number,
            )
        )

    # Column 3 is the block's owned query interval and its span was already
    # validated against the graph CIGAR. Column 4 classifies the coordinate
    # target without parsing the CIGAR in the usual case.
    deferred_resurrections: List[
        Tuple[AnnotationRow, str, object, List[Tuple[int, int]], bool]
    ] = []
    for annotation in annotations:
        non_primary = annotation_targets_non_primary(
            annotation, primary_reference_index,
        )
        mapped_intervals = [(
            annotation.query_coord.start, annotation.query_coord.end,
        )]
        for allele in query_name_parts(annotation.query_name):
            lift = lift_by_allele.get(allele)
            if lift is None or lift.locus.chrom != annotation.query_coord.chrom:
                continue
            intersections = _intersect_sorted_intervals_with_one(
                mapped_intervals,
                lift.locus.start,
                lift.locus.end,
            )
            if not intersections:
                continue
            if _lift_has_infinite_ownership(lift):
                # Scored lazily below, only when the candidate reaches far
                # enough outside the valid union to matter.
                deferred_resurrections.append(
                    (annotation, allele, lift, intersections, non_primary)
                )
                continue
            mapped_rows_by_allele[allele] = (
                mapped_rows_by_allele.get(allele, 0) + 1
            )
            bucket = candidates_by_contig.setdefault(lift.locus.chrom, [])
            for start, end in intersections:
                bucket.append(OwnershipCandidate(
                    start,
                    end,
                    allele,
                    OWNERSHIP_TIER_VALID_MAPPED,
                    ownership_priority_score(
                        annotation,
                        VALID_OWNERSHIP_PRIORITY_SCORE,
                        primary_reference_index,
                    ),
                    annotation.line_number,
                    non_primary,
                ))
            # Preserve GenomeLift's previous valid-owner decision as the
            # tie-breaker when two mapped valid PAs overlap. Positive gap
            # extensions are clipped back to the original PA locus here;
            # only negative overlap trims change this preferred core.
            owned_start, owned_end = apply_interval_extensions_to_coord(
                lift.locus.start,
                lift.locus.end,
                lift.locus.strand,
                lift.left_extension,
                lift.right_extension,
                DEFAULT_MAX_IMPUTE,
            )
            preferred = _intersect_sorted_intervals_with_one(
                intersections,
                max(lift.locus.start, owned_start),
                min(lift.locus.end, owned_end),
            )
            for start, end in preferred:
                bucket.append(OwnershipCandidate(
                    start,
                    end,
                    allele,
                    OWNERSHIP_TIER_VALID_MAPPED,
                    ownership_priority_score(
                        annotation,
                        VALID_OWNERSHIP_PRIORITY_SCORE,
                        primary_reference_index,
                    ) + 1,
                    annotation.line_number,
                    non_primary,
                ))

    # Score every intersecting former -inf alignment. The threshold is an
    # alignment score measured in points, not a length in bases: with +4 per
    # match, a perfect 251-bp alignment already exceeds the 1000-point gate.
    # The previous length shortcut therefore missed real resurrected PAs,
    # especially contained ones. Finite candidates still outrank them in the
    # ownership sweep, so scoring covered rows cannot displace a valid owner.
    eligible_by_contig: Dict[
        str, List[Tuple[int, int, str, AnnotationRow, bool]]
    ] = {}
    for (
        annotation, allele, lift, intersections, non_primary
    ) in deferred_resurrections:
        bucket = eligible_by_contig.setdefault(lift.locus.chrom, [])
        for start, end in intersections:
            bucket.append((start, end, allele, annotation, non_primary))

    # Score each eligible resurrection before applying
    # containment.  Suppressing first is incorrect: a low-scoring outer PA
    # could otherwise remove a high-scoring contained PA and then fail its own
    # score threshold, losing both alignments.
    unique_rows: Dict[int, AnnotationRow] = {}
    for entries in eligible_by_contig.values():
        for _start, _end, _allele, annotation, _non_primary in entries:
            unique_rows.setdefault(id(annotation), annotation)
    score_by_annotation = _score_annotations_parallel(
        list(unique_rows.values()), processes,
    )
    qualified_by_contig: Dict[
        str, List[Tuple[int, int, str, AnnotationRow, bool]]
    ] = {}
    qualified_resurrected_alleles = set()
    for contig, entries in eligible_by_contig.items():
        for entry in entries:
            annotation = entry[3]
            if (
                score_by_annotation[id(annotation)]
                < MIN_INFINITE_FALLBACK_ALIGNMENT_SCORE
            ):
                continue
            qualified_by_contig.setdefault(contig, []).append(entry)
            qualified_resurrected_alleles.add(entry[2])
    if resurrected_alleles_out is not None:
        resurrected_alleles_out.update(qualified_resurrected_alleles)

    # A contained resurrection remains represented in graphcigartoreffix and
    # is marked in genomeliftfix for the later pseudo-linear assignment.  It
    # is suppressed only from this gap-fill ownership election, where letting
    # it split the outer owner's connected core would create artificial gaps.
    surviving_resurrections: List[
        Tuple[int, int, str, AnnotationRow, bool]
    ] = []
    removed_alleles: set = set()
    surviving_alleles: set = set()
    for contig in sorted(qualified_by_contig):
        # Longest-first at equal starts, so an outer interval always precedes
        # every interval it contains, including ones sharing its start.
        entries = sorted(
            qualified_by_contig[contig],
            key=lambda entry: (entry[0], -entry[1], entry[2]),
        )
        removed = [False] * len(entries)
        for outer_index, entry in enumerate(entries):
            if removed[outer_index]:
                continue
            current_start, current_end = entry[0], entry[1]
            for inner_index in range(outer_index + 1, len(entries)):
                if removed[inner_index]:
                    continue
                inner_start, inner_end = entries[inner_index][:2]
                if inner_start >= current_end:
                    break
                # Containment may share either endpoint; identical spans are
                # not containment and compete by score instead.
                if (
                    inner_end <= current_end
                    and (inner_start, inner_end) != (current_start, current_end)
                    and not (entry[4] and not entries[inner_index][4])
                ):
                    removed[inner_index] = True
        for entry_index, entry in enumerate(entries):
            if removed[entry_index]:
                removed_alleles.add(entry[2])
            else:
                surviving_resurrections.append(entry)
                surviving_alleles.add(entry[2])
    contained_resurrected = removed_alleles - surviving_alleles

    for (
        start, end, allele, annotation, non_primary
    ) in surviving_resurrections:
        alignment_score = score_by_annotation[id(annotation)]
        priority_score = ownership_priority_score(
            annotation, alignment_score, primary_reference_index,
        )
        mapped_rows_by_allele[allele] = (
            mapped_rows_by_allele.get(allele, 0) + 1
        )
        resurrectable_rows_by_allele[allele] = max(
            priority_score,
            resurrectable_rows_by_allele.get(allele, priority_score),
        )
        lift = lift_by_allele[allele]
        candidates_by_contig.setdefault(lift.locus.chrom, []).append(
            OwnershipCandidate(
                start,
                end,
                allele,
                OWNERSHIP_TIER_RESURRECTED,
                priority_score,
                annotation.line_number,
                non_primary,
            )
        )
    effective_mapped_alleles = (
        set(mapped_rows_by_allele) - contained_resurrected
    )
    mapped_union_by_contig: Dict[str, List[Tuple[int, int]]] = {}
    for contig, candidates in candidates_by_contig.items():
        mapped_union_by_contig[contig] = _merge_intervals(
            (candidate.start, candidate.end)
            for candidate in candidates
            if (
                candidate.tier > OWNERSHIP_TIER_UNMAPPED
                and candidate.allele not in contained_resurrected
            )
        )

    # A wholly unmapped PA has no anchor to which a surviving fragment could
    # remain connected. If any mapped PA overlaps it, remove the entire
    # unmapped PA instead of preserving an arbitrary exposed edge.
    suppressed_unmapped = set()
    unmapped_rows_by_contig: Dict[str, List[OwnershipLiftRow]] = {}
    for row in lift_rows:
        if row.allele not in effective_mapped_alleles:
            unmapped_rows_by_contig.setdefault(row.locus.chrom, []).append(row)
    for contig, unmapped_rows in unmapped_rows_by_contig.items():
        mapped_intervals = mapped_union_by_contig.get(contig, ())
        mapped_index = 0
        for row in sorted(unmapped_rows, key=lambda value: (
            value.locus.start, value.locus.end, value.allele,
        )):
            while (
                mapped_index < len(mapped_intervals)
                and mapped_intervals[mapped_index][1] <= row.locus.start
            ):
                mapped_index += 1
            if (
                mapped_index < len(mapped_intervals)
                and mapped_intervals[mapped_index][0] < row.locus.end
            ):
                suppressed_unmapped.add(row.allele)

    winning_candidates_by_contig: Dict[
        str, List[OwnershipCandidate]
    ] = {}
    for contig, candidates in candidates_by_contig.items():
        winning_candidates_by_contig[contig] = [
            candidate for candidate in candidates
            if (
                candidate.allele not in contained_resurrected
                and not (
                    candidate.tier == OWNERSHIP_TIER_UNMAPPED
                    and candidate.allele in suppressed_unmapped
                )
            )
        ]

    components_by_allele: Dict[str, List[Tuple[int, int]]] = {}
    mapped_wins_by_allele: Dict[str, List[Tuple[int, int]]] = {}
    primary_winning_alleles = set()
    non_primary_winning_alleles = set()
    for contig in sorted(candidates_by_contig):
        for (
            start, end, allele, tier, non_primary
        ) in _winning_ownership_segments(
            winning_candidates_by_contig[contig],
        ):
            components_by_allele.setdefault(allele, []).append((start, end))
            if tier > OWNERSHIP_TIER_UNMAPPED:
                mapped_wins_by_allele.setdefault(allele, []).append((
                    start, end,
                ))
                if non_primary:
                    non_primary_winning_alleles.add(allele)
                else:
                    primary_winning_alleles.add(allele)

    final_core: Dict[str, Tuple[int, int]] = {}
    discarded_components = 0
    ambiguous_mapped_pas = 0
    for row in lift_rows:
        components = _merge_intervals(
            components_by_allele.get(row.allele, ()),
        )
        if not components:
            continue
        if row.allele in effective_mapped_alleles:
            mapped_wins = _merge_intervals(
                mapped_wins_by_allele.get(row.allele, ()),
            )
            anchored = [
                component for component in components
                if _interval_lists_overlap([component], mapped_wins)
            ]
            if len(anchored) != 1:
                # Do not choose a largest scattered enclave. A mapped PA that
                # remains split after containment/priority resolution is
                # ambiguous and is removed as a whole.
                discarded_components += len(components)
                ambiguous_mapped_pas += 1
                continue
            final_core[row.allele] = anchored[0]
            discarded_components += max(0, len(components) - 1)
            continue

        # An unmapped-only PA is already excluded if mapped evidence touched
        # it. It may survive only as one connected low-priority interval.
        if len(components) != 1:
            discarded_components += len(components)
            continue
        final_core[row.allele] = components[0]

    offsets: Dict[str, Tuple[str, str]] = {
        row.allele: ("-inf", "-inf") for row in lift_rows
    }
    rows_by_contig: Dict[str, List[OwnershipLiftRow]] = {}
    for row in lift_rows:
        if row.allele in final_core:
            rows_by_contig.setdefault(row.locus.chrom, []).append(row)
    for contig, contig_rows in rows_by_contig.items():
        regions = [
            (*final_core[row.allele], row.allele)
            for row in contig_rows
        ]
        unique_map = {
            row.allele: (
                final_core[row.allele][0],
                final_core[row.allele][1],
                final_core[row.allele][1] - final_core[row.allele][0],
                0,
                0,
            )
            for row in contig_rows
        }
        offsets.update(compute_priority_display_offsets_for_regions(
            regions, unique_map,
        ))

    # A PA backed only by an alternative/novel target owns its elected core
    # and no adjacent query gap. Classify the PA by the evidence that actually
    # won ownership, rather than by lower-priority alignments that lost.
    non_extendable_alleles = (
        non_primary_winning_alleles - primary_winning_alleles
    )
    for allele in non_extendable_alleles:
        if allele in final_core:
            offsets[allele] = ("0", "0")

    resurrected = sum(
        allele in final_core
        for allele in resurrectable_rows_by_allele
        if allele not in contained_resurrected
    )
    stats = {
        "pas": len(lift_rows),
        "mapped_pas": len(effective_mapped_alleles),
        "resurrected_pas": resurrected,
        "unmapped_only_pas": sum(
            row.allele in final_core and row.allele not in mapped_rows_by_allele
            for row in lift_rows
        ),
        "unowned_pas": len(lift_rows) - len(final_core),
        "discarded_components": discarded_components,
        "contained_resurrected_pas": len(contained_resurrected),
        "suppressed_unmapped_pas": len(suppressed_unmapped),
        "ambiguous_mapped_pas": ambiguous_mapped_pas,
        "non_extendable_pas": sum(
            allele in final_core for allele in non_extendable_alleles
        ),
    }
    return final_core, offsets, stats


def apply_final_ownership_to_lifts(
    lift_by_allele: Mapping[str, object],
    final_core: Mapping[str, Tuple[int, int]],
    offsets: Mapping[str, Tuple[str, str]],
) -> Dict[str, object]:
    """Return an in-memory GenomeLift overlay matching genomeliftfix.tsv."""
    output: Dict[str, object] = {}
    for allele, lift in lift_by_allele.items():
        core_interval = final_core.get(allele)
        if core_interval is None:
            locus = lift.locus
        else:
            locus = core.Coord(
                lift.locus.chrom,
                core_interval[0],
                core_interval[1],
                lift.locus.strand,
            )
        left_extension, right_extension = offsets.get(
            allele, ("-inf", "-inf"),
        )
        replacements = {
            "locus": locus,
            "left_extension": left_extension,
            "right_extension": right_extension,
        }
        if hasattr(lift, "locus_text"):
            replacements["locus_text"] = coord_text(locus)
        output[allele] = dataclasses.replace(lift, **replacements)
    return output


def select_annotations_for_final_ownership(
    annotations: Sequence[AnnotationRow],
    lift_by_allele: Mapping[str, object],
    max_impute: int = DEFAULT_MAX_IMPUTE,
) -> Tuple[List[AnnotationRow], Dict[str, int]]:
    """Slice the gap-analysis view to finalized PA-owned query intervals.

    Use the updated GenomeLift ownership to resolve overlapping source rows
    before projecting their boundaries to the reference. Each distinct owned
    interval of a merged annotation receives its own CIGAR slice and owner
    names for priority lookup. Rows without matching GenomeLift names remain
    unchanged. These analysis slices do not replace the trimmed source rows
    saved alongside the generated gaps for the final pseudo-linear election.
    """
    retained: List[AnnotationRow] = []
    stats = {
        "input_rows": len(annotations),
        "legacy_rows": 0,
        "logical_pa_rows": 0,
        "excluded_pa_rows": 0,
        "excluded_rows": 0,
        "retained_bases": 0,
    }
    for annotation in annotations:
        matched = [
            (allele, lift_by_allele[allele])
            for allele in query_name_parts(annotation.query_name)
            if (
                allele in lift_by_allele
                and lift_by_allele[allele].locus.chrom
                == annotation.query_coord.chrom
            )
        ]
        if matched:
            stats["logical_pa_rows"] += len(matched)
            owned = [
                (allele, lift) for allele, lift in matched
                if not _lift_has_infinite_ownership(lift)
            ]
            stats["excluded_pa_rows"] += len(matched) - len(owned)
            if not owned:
                stats["excluded_rows"] += 1
                continue

            owners_by_interval: Dict[Tuple[int, int], List[str]] = {}
            for allele, lift in owned:
                owned_start, owned_end = apply_interval_extensions_to_coord(
                    lift.locus.start,
                    lift.locus.end,
                    lift.locus.strand,
                    lift.left_extension,
                    lift.right_extension,
                    max_impute,
                )
                start = max(annotation.query_coord.start, owned_start)
                end = min(annotation.query_coord.end, owned_end)
                if end <= start:
                    stats["excluded_pa_rows"] += 1
                    continue
                owners_by_interval.setdefault((start, end), []).append(allele)

            if not owners_by_interval:
                stats["excluded_rows"] += 1
                continue

            ordered_intervals = sorted(owners_by_interval)
            for previous, current in zip(ordered_intervals, ordered_intervals[1:]):
                if previous[1] > current[0]:
                    raise ValueError(
                        f"{annotation.query_name}: finalized ownership "
                        f"intervals overlap: {previous} and {current}"
                    )

            slices = slice_annotation_query_intervals(annotation, ordered_intervals)
            for interval in ordered_intervals:
                owners = tuple(sorted(set(owners_by_interval[interval])))
                row = dataclasses.replace(slices[interval], query_name=";".join(owners))
                retained.append(row)
                stats["retained_bases"] += interval[1] - interval[0]
            continue
        else:
            stats["legacy_rows"] += 1
        retained.append(annotation)
        stats["retained_bases"] += (
            annotation.query_coord.end - annotation.query_coord.start
        )

    retained.sort(key=lambda row: (
        row.query_coord.chrom,
        row.query_coord.start,
        row.query_coord.end,
        row.line_number,
        row.query_name,
    ))
    return retained, stats


def _replace_part_value(
    fields: List[str], field_index: int, part_index: int, value: str,
) -> None:
    if not part_index:
        fields[field_index] = value
        return
    values = fields[field_index].split(";")
    if len(values) < part_index:
        raise ValueError(
            f"part_{part_index} cannot update field {field_index + 1}: "
            f"{fields[field_index]!r}"
        )
    values[part_index - 1] = value
    fields[field_index] = ";".join(values)


def write_genomeliftfix(
    path: str,
    lift_rows: Sequence[OwnershipLiftRow],
    final_core: Mapping[str, Tuple[int, int]],
    offsets: Mapping[str, Tuple[str, str]],
    resurrected_alleles: Optional[set] = None,
) -> int:
    """Write sparse ownership changes and resurrected-PA class markers."""
    path = os.path.abspath(os.path.expanduser(path))
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    temporary = path + f".tmp.{os.getpid()}"
    updated = 0
    try:
        with open(temporary, "wt") as output:
            output.write(
                "# sparse GenomeLift ownership/class overrides; later "
                "--coord-map entries replace earlier PA names\n"
            )
            resurrected_alleles = resurrected_alleles or set()
            for row in lift_rows:
                fields = list(row.fields)
                core_interval = final_core.get(row.allele)
                if core_interval is None:
                    new_coord = coord_text(row.locus)
                else:
                    new_coord = coord_text(core.Coord(
                        row.locus.chrom,
                        core_interval[0],
                        core_interval[1],
                        row.locus.strand,
                    ))
                new_left, new_right = offsets.get(
                    row.allele, ("-inf", "-inf"),
                )

                old_fields = tuple(fields)
                _replace_part_value(
                    fields, 2, row.part_index, new_coord,
                )
                _replace_part_value(
                    fields, 12, row.part_index, new_left,
                )
                _replace_part_value(
                    fields, 13, row.part_index, new_right,
                )
                if row.allele in resurrected_alleles:
                    # Columns 15/16 are optional downstream metadata. Keep a
                    # numeric stage placeholder in column 15 for compatibility
                    # and record the explicit lowest-priority class in 16.
                    while len(fields) < 15:
                        fields.append("0")
                    while len(fields) < 16:
                        fields.append("")
                    fields[15] = "resurrected"
                if tuple(fields) == old_fields:
                    continue
                output.write("\t".join(fields) + "\n")
                updated += 1
        os.replace(temporary, path)
    finally:
        try:
            os.remove(temporary)
        except FileNotFoundError:
            pass
    return updated


def default_genomeliftfix_path(genomelift_path: str) -> str:
    directory = os.path.dirname(os.path.abspath(genomelift_path))
    basename = os.path.basename(genomelift_path)
    if basename.endswith(".genomelift.tsv"):
        basename = basename[:-len(".genomelift.tsv")] + ".genomeliftfix.tsv"
    elif basename.endswith(".tsv"):
        basename = basename[:-4] + ".fix.tsv"
    else:
        basename += ".fix.tsv"
    return os.path.join(directory, basename)


def _subtract_coverage(
    start: int,
    end: int,
    coverage: Sequence[Tuple[int, int]],
) -> List[Tuple[int, int]]:
    if end <= start:
        return []
    output: List[Tuple[int, int]] = []
    cursor = start
    # ``coverage`` is merged/sorted by reference_coverage_by_contig(). Jump
    # directly to the interval that can touch ``start`` instead of rescanning
    # the contig from its first interval for every candidate deletion gap.
    # This changes G repeated queries from O(G*C) to O(G log C + overlaps).
    coverage_index = bisect.bisect_left(coverage, (start,))
    if coverage_index and coverage[coverage_index - 1][1] > start:
        coverage_index -= 1
    while coverage_index < len(coverage):
        covered_start, covered_end = coverage[coverage_index]
        coverage_index += 1
        if covered_end <= cursor:
            continue
        if covered_start >= end:
            break
        if covered_start > cursor:
            output.append((cursor, min(end, covered_start)))
        cursor = max(cursor, covered_end)
        if cursor >= end:
            break
    if cursor < end:
        output.append((cursor, end))
    return output


def reference_coverage_by_contig(
    annotations: Sequence[AnnotationRow],
    reference_index: Mapping[str, Tuple[int, int, int, int]],
    represented_deletions: Iterable[Tuple[str, int, int]] = (),
) -> Dict[str, List[Tuple[int, int]]]:
    """Return merged reference bases represented anywhere in the query."""
    coverage: Dict[str, List[Tuple[int, int]]] = {}
    for row in annotations:
        for segment in core.parse_reference_cigar_segments(
            row.graph_cigar, row.query_name,
        ):
            path = _resolve_reference_path(segment.path, reference_index)
            if path is None or segment.end <= segment.start:
                continue
            coverage.setdefault(path, []).append((
                min(segment.start, segment.end),
                max(segment.start, segment.end),
            ))
    # Existing explicit/synthetic deletion rows already represent a called
    # absence.  Count them here solely to avoid appending the same call twice.
    for path, start, end in represented_deletions:
        resolved = _resolve_reference_path(path, reference_index)
        if resolved is not None and end > start:
            coverage.setdefault(resolved, []).append((start, end))
    return {
        path: _merge_intervals(intervals)
        for path, intervals in coverage.items()
    }


def read_represented_deletions(path: str) -> List[Tuple[str, int, int]]:
    output: List[Tuple[str, int, int]] = []
    with open(path, "rt") as handle:
        for raw in handle:
            if not raw.strip() or raw.startswith("#"):
                continue
            fields = raw.rstrip("\r\n").split("\t")
            if len(fields) < 7 or not fields[0].startswith("DEL"):
                continue
            coord = core.parse_coord(fields[3])
            if coord is not None and coord.end > coord.start:
                output.append((coord.chrom, coord.start, coord.end))
    return output


@functools.lru_cache(maxsize=262144)
def _extended_coordinate_intervals(
    text: str,
) -> Tuple[Tuple[str, int, int], ...]:
    intervals = []
    for value in text.split(";"):
        coord = core.parse_coord(value.strip())
        if coord is not None and coord.end > coord.start:
            intervals.append((coord.chrom, coord.start, coord.end))
    return tuple(sorted(intervals))


def _extended_columns_overlap(
    left: str,
    right: str,
    reference_index: Optional[Mapping[str, Tuple[int, int, int, int]]] = None,
) -> bool:
    """Test positive overlap between two sorted extended-coordinate lists."""
    a = _extended_coordinate_intervals(left)
    b = _extended_coordinate_intervals(right)
    if reference_index is not None:
        a = tuple(sorted(
            (resolved, start, end)
            for path, start, end in a
            for resolved in (_resolve_reference_path(path, reference_index),)
            if resolved is not None
        ))
        b = tuple(sorted(
            (resolved, start, end)
            for path, start, end in b
            for resolved in (_resolve_reference_path(path, reference_index),)
            if resolved is not None
        ))
    i = j = 0
    while i < len(a) and j < len(b):
        ac, a0, a1 = a[i]
        bc, b0, b1 = b[j]
        if ac < bc:
            i += 1
        elif bc < ac:
            j += 1
        elif a1 <= b0:
            i += 1
        elif b1 <= a0:
            j += 1
        else:
            return True
    return False


def _deletion_anchors_have_overlapping_context(
    left: AnnotationRow,
    right: AnnotationRow,
    reference_index: Mapping[str, Tuple[int, int, int, int]],
) -> bool:
    return (
        _extended_columns_overlap(left.query_alignment, right.query_alignment)
        and _extended_columns_overlap(
            left.reference_alignment, right.reference_alignment,
            reference_index,
        )
    )


def discover_reference_gap_deletions(
    annotations: Sequence[AnnotationRow],
    lift_by_allele: Mapping[str, object],
    reference_index: Mapping[str, Tuple[int, int, int, int]],
    query_genome: str,
    represented_deletions: Iterable[Tuple[str, int, int]] = (),
) -> Tuple[List[SyntheticDeletionRow], Dict[str, int]]:
    """Emit pure deletions for positive reference gaps at touching query rows.

    The flanks must share a query contig, reference chromosome, and reference
    traversal direction. Overlap of their padded alignment windows is not
    required. Subtract represented intervals to avoid duplicate absence calls.
    """
    represented_deletions = tuple(represented_deletions)
    coverage = reference_coverage_by_contig(
        annotations, reference_index, represented_deletions,
    )
    by_contig: Dict[str, List[AnnotationRow]] = {}
    for row in annotations:
        by_contig.setdefault(row.query_coord.chrom, []).append(row)
    output: List[SyntheticDeletionRow] = []
    seen: set = set()
    stats = {
        "positive_reference_gaps": 0,
        "reference_gap_bases": 0,
        "reference_gap_covered_bases": 0,
        "reference_deletions": 0,
        "reference_deletion_bases": 0,
        "positive_query_gaps_skipped": 0,
        "positive_query_gap_bases_skipped": 0,
        "query_overlaps_skipped": 0,
    }
    for contig in sorted(by_contig):
        ordered = sorted(by_contig[contig], key=lambda row: (
            row.query_coord.start,
            row.query_coord.end,
            row.line_number,
        ))
        for left, right in zip(ordered, ordered[1:]):
            if left.alternative_intervals is not None or right.alternative_intervals is not None:
                continue
            relation = _signed_reference_gap(
                left, right, reference_index,
            )
            if relation is None or relation[0] <= 0:
                continue
            gap_size, left_boundary, right_boundary = relation
            path = _resolve_reference_path(
                left_boundary.path, reference_index,
            )
            if path is None:
                continue
            gap_start = min(left_boundary.position, right_boundary.position)
            gap_end = max(left_boundary.position, right_boundary.position)
            stats["positive_reference_gaps"] += 1
            stats["reference_gap_bases"] += gap_size
            query_gap = right.query_coord.start - left.query_coord.end
            if query_gap > 0:
                stats["positive_query_gaps_skipped"] += 1
                stats["positive_query_gap_bases_skipped"] += query_gap
                continue
            if query_gap < 0:
                # Overlapping query observations do not define a deletion
                # breakpoint either.  They require ownership reconciliation,
                # not an absence call inferred from missing graph coverage.
                stats["query_overlaps_skipped"] += 1
                continue
            uncovered = _subtract_coverage(
                gap_start, gap_end, coverage.get(path, ()),
            )
            uncovered_bases = sum(end - start for start, end in uncovered)
            stats["reference_gap_covered_bases"] += gap_size - uncovered_bases
            if not uncovered:
                continue
            selected_side = _pair_priority_side(
                left, right, lift_by_allele,
            ) or "left"
            selected = left if selected_side == "left" else right
            query_breakpoint = (
                left.query_coord.end + right.query_coord.start
            ) // 2
            query_strand = (
                left.query_coord.strand
                if left.query_coord.strand == right.query_coord.strand
                else "+"
            )
            for deletion_start, deletion_end in uncovered:
                key = (path, deletion_start, deletion_end, contig, query_breakpoint)
                if key in seen:
                    continue
                seen.add(key)
                safe_path = re.sub(r"[^A-Za-z0-9]+", "p", path).strip("p")
                query_name = (
                    f"DEL{safe_path}p{deletion_start}p{deletion_end}_"
                    f"{query_genome}_{len(output) + 1}"
                )
                output.append(SyntheticDeletionRow(
                    query_name=query_name,
                    query_coord=core.Coord(
                        contig,
                        query_breakpoint,
                        query_breakpoint,
                        query_strand,
                    ),
                    ref_name=selected.reference_name,
                    ref_coord=core.Coord(
                        path, deletion_start, deletion_end, "+",
                    ),
                ))
                stats["reference_deletions"] += 1
                stats["reference_deletion_bases"] += (
                    deletion_end - deletion_start
                )
    return output, stats


def _read_location_assignments(path: str) -> List[dict]:
    """Location-layer rows of a pseudo-linear table (alternative sources excluded)."""
    rows: List[dict] = []
    with open(path, "rt") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        for raw in handle:
            if not raw.strip():
                continue
            row = dict(zip(header, raw.rstrip("\r\n").split("\t")))
            if row.get("pa_path", "pri") == "alt":
                continue
            query = core.parse_coord(row.get("query_interval", ""))
            if query is None:
                continue
            row["query"] = query
            row["reference"] = core.parse_coord(row.get("reference_interval", ""))
            rows.append(row)
    return rows


# Two PRIMARY rows next to each other on the query but further apart than this
# on the reference are not taken as the flanks of a deletion: in repeated
# regions one of them is placed on a look-alike locus (chr9: blocks at 41 Mb
# and 79 Mb side by side, which made the centromere and the 28 Mb satellite
# block between them "deleted"). The distance is --maximum-gap, which also
# bounds fillable gaps; this name is its default.
ELECTED_DELETION_MAX_REFERENCE_GAP = DEFAULT_MAXIMUM_GAP


def elected_map_deletions(
    pseudo_linear_path: str,
    reference_index: Mapping[str, Tuple[int, int, int, int]],
    query_genome: str,
    represented_deletions: Iterable[Tuple[str, int, int]] = (),
    maximum_reference_gap: Optional[int] = None,
) -> Tuple[List[Tuple[SyntheticDeletionRow, dict]], Dict[str, int]]:
    """Deletions implied by the elected location layer.

    Along each query contig, two PRIMARY rows joined on the query only through
    elected INSERTION/DELETION rows (no query gap, overlap or UNMAPPED row)
    on the same reference contig, with a positive reference gap between
    them, delete that gap minus the reference the elected rows (or existing
    deletion rows) already map. An insertion between them makes the event an
    insertion plus deletion. Returns each deletion with its left PRIMARY row.

    The gap of two rows traversed in the same direction lies between the
    edges the query crosses (the left row's exit, the right row's entry; a
    step backwards on the reference gives none). Two rows traversed in
    opposite directions (an inversion breakpoint) are flanks too: their gap
    is the reference between the two rows, whichever comes first.

    A pair whose reference gap exceeds MAXIMUM_REFERENCE_GAP (--maximum-gap;
    default ELECTED_DELETION_MAX_REFERENCE_GAP) is not a pair of flanks and
    gives no deletion.

    A reference base is deleted once per haplotype. Where the gaps of several
    such pairs span the same unmapped reference (two contigs bridging one
    unassembled region), the pair with the smallest gap gets the deletion and
    the others only what is left; each pair used to report it again.
    """
    if maximum_reference_gap is None:
        maximum_reference_gap = ELECTED_DELETION_MAX_REFERENCE_GAP
    rows = _read_location_assignments(pseudo_linear_path)
    coverage: Dict[str, List[Tuple[int, int]]] = {}
    for row in rows:
        reference = row["reference"]
        if row.get("type") not in {"PRIMARY", "DELETION"} or reference is None:
            continue
        path = _resolve_reference_path(reference.chrom, reference_index)
        if path is not None and reference.end > reference.start:
            coverage.setdefault(path, []).append((reference.start, reference.end))
    for path, start, end in represented_deletions:
        resolved = _resolve_reference_path(path, reference_index)
        if resolved is not None and end > start:
            coverage.setdefault(resolved, []).append((start, end))
    coverage = {path: _merge_intervals(spans) for path, spans in coverage.items()}

    stats = {
        "positive_reference_gaps": 0,
        "reference_gap_bases": 0,
        "reference_gap_covered_bases": 0,
        "reference_deletions": 0,
        "reference_deletion_bases": 0,
        "positive_query_gaps_skipped": 0,
        "positive_query_gap_bases_skipped": 0,
        "query_overlaps_skipped": 0,
        "insertion_joined_gaps": 0,
        "reference_bases_deleted_by_another_pair": 0,
        "opposite_direction_gaps": 0,
        "reference_gaps_over_limit": 0,
        "reference_gap_bases_over_limit": 0,
    }
    by_contig: Dict[str, List[dict]] = {}
    for row in rows:
        by_contig.setdefault(row["query"].chrom, []).append(row)
    output: List[Tuple[SyntheticDeletionRow, dict]] = []
    candidates: list = []
    for contig in sorted(by_contig):
        ordered = sorted(
            by_contig[contig],
            key=lambda row: (row["query"].start, row["query"].end),
        )
        left: Optional[dict] = None
        joined_by_insertion = False
        cursor: Optional[int] = None
        for row in ordered:
            query = row["query"]
            if cursor is not None and query.start != cursor:
                if query.start > cursor:
                    stats["positive_query_gaps_skipped"] += 1
                    stats["positive_query_gap_bases_skipped"] += query.start - cursor
                else:
                    stats["query_overlaps_skipped"] += 1
                left, joined_by_insertion = None, False
            cursor = query.end if cursor is None else max(cursor, query.end)
            kind = row.get("type")
            if kind == "INSERTION":
                joined_by_insertion = joined_by_insertion or query.end > query.start
                continue
            if kind == "DELETION":
                continue
            if kind != "PRIMARY" or row["reference"] is None:
                left, joined_by_insertion = None, False
                continue
            right = row
            pair_left, insertion_between = left, joined_by_insertion
            left, joined_by_insertion = right, False
            if pair_left is None:
                continue
            left_ref, right_ref = pair_left["reference"], right["reference"]
            left_same = pair_left["query"].strand == left_ref.strand
            if left_ref.chrom != right_ref.chrom:
                continue
            path = _resolve_reference_path(left_ref.chrom, reference_index)
            if path is None:
                continue
            opposite = left_same != (right["query"].strand == right_ref.strand)
            if opposite:
                gap_start = min(left_ref.end, right_ref.end)
                gap_end = max(left_ref.start, right_ref.start)
            elif left_same:
                gap_start, gap_end = left_ref.end, right_ref.start
            else:
                gap_start, gap_end = right_ref.end, left_ref.start
            if gap_end <= gap_start:
                continue
            if gap_end - gap_start > maximum_reference_gap:
                stats["reference_gaps_over_limit"] += 1
                stats["reference_gap_bases_over_limit"] += gap_end - gap_start
                continue
            stats["positive_reference_gaps"] += 1
            stats["opposite_direction_gaps"] += opposite
            stats["reference_gap_bases"] += gap_end - gap_start
            reference_name = (
                pair_left.get("reference_pa")
                if pair_left.get("reference_pa") not in {None, "", "."}
                else right.get("reference_pa", ".")
            )
            candidates.append((
                gap_end - gap_start, contig, pair_left["query"].end, path,
                gap_start, gap_end, insertion_between, reference_name, pair_left,
            ))

    # The smallest gap first: the most specific pair of flanks owns a deleted
    # stretch; a wider gap spanning it keeps only the rest.
    deleted: Dict[str, List[Tuple[int, int]]] = {}
    candidates.sort(key=lambda item: item[:6])
    for (
        _size, contig, query_point, path, gap_start, gap_end,
        insertion_between, reference_name, pair_left,
    ) in candidates:
        unmapped = _subtract_coverage(gap_start, gap_end, coverage.get(path, ()))
        already = deleted.get(path, [])
        uncovered = [
            piece for start, end in unmapped
            for piece in _subtract_coverage(start, end, already)
        ] if already else unmapped
        stats["reference_gap_covered_bases"] += (
            gap_end - gap_start - sum(end - start for start, end in unmapped)
        )
        stats["reference_bases_deleted_by_another_pair"] += (
            sum(end - start for start, end in unmapped)
            - sum(end - start for start, end in uncovered)
        )
        if uncovered and insertion_between:
            stats["insertion_joined_gaps"] += 1
        for deletion_start, deletion_end in uncovered:
            safe_path = re.sub(r"[^A-Za-z0-9]+", "p", path).strip("p")
            output.append((SyntheticDeletionRow(
                query_name=(
                    f"DEL{safe_path}p{deletion_start}p{deletion_end}_"
                    f"{query_genome}_{len(output) + 1}"
                ),
                query_coord=core.Coord(
                    contig, query_point, query_point,
                    pair_left["query"].strand,
                ),
                ref_name=reference_name,
                ref_coord=core.Coord(path, deletion_start, deletion_end, "+"),
            ), pair_left))
            stats["reference_deletions"] += 1
            stats["reference_deletion_bases"] += deletion_end - deletion_start
        if uncovered:
            deleted[path] = _merge_intervals(already + uncovered)
    return output, stats


def append_elected_deletions(
    output_path: str,
    pseudo_linear_path: str,
    deletions: Sequence[Tuple[SyntheticDeletionRow, dict]],
    reference_lengths: Mapping[str, int],
) -> Tuple[int, int]:
    """Append deletion rows to the graph-CIGAR table and, citing those lines,
    DELETION assignments to the pseudo-linear table. Returns (rows, bases)."""
    with open(output_path, "rt") as handle:
        line_count = sum(1 for _ in handle)
    with open(pseudo_linear_path, "rt") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        last_id = 0
        for raw in handle:
            identifier = raw.split("\t", 1)[0]
            if identifier[1:].isdigit():
                last_id = max(last_id, int(identifier[1:]))
    graph_lines: List[str] = []
    assignment_lines: List[str] = []
    bases = 0
    for row, left in deletions:
        rendered = render_synthetic_deletion_or_warn(
            row, reference_lengths[row.ref_coord.chrom], "fill_graphcigartoref_gaps",
        )
        if rendered is None:
            continue
        fields = rendered.split("\t")
        graph_lines.append(rendered)
        reference = core.parse_coord(fields[3])
        bases += reference.end - reference.start
        last_id += 1
        values = {
            "assignment_id": f"A{last_id}",
            "pa_name": ".",
            "query_interval": fields[2],
            "type": "DELETION",
            "reference_interval": fields[3],
            "reference_alignment_cigar": fields[6],
            "alternative_interval": ".",
            "alternative_alignment_cigar": ".",
            "reference_pa": row.ref_name,
            "operation": "D",
            "source_line": f"line:{line_count + len(graph_lines)}",
            "anchor": ".", "dependency": ".", "dup_group": ".",
            "insertion_group": ".", "insertion_anchor_interval": ".",
            "region_tier": left.get("region_tier", "."),
            "trimmed": "0", "encoded": "0",
            "lift_stage": left.get("lift_stage", "."),
            "secondary_lift": "0", "lift_kind": "location", "lift_role": "main",
            "alignment_score": "0.000000", "resurrected_lift": "0",
            "pa_path": "pri",
        }
        assignment_lines.append("\t".join(values.get(name, ".") for name in header))
    with open(output_path, "at") as handle:
        for line in graph_lines:
            handle.write(line + "\n")
    with open(pseudo_linear_path, "at") as handle:
        for line in assignment_lines:
            handle.write(line + "\n")
    return len(graph_lines), bases


def _build_tandem_duplication_row(
    task: GapTask,
    query_reader: core.FastaRegionReader,
    reference_reader: core.FastaRegionReader,
) -> str:
    if task.insertion_start is None or task.insertion_end is None:
        raise ValueError(f"{task.name}: tandem duplication lacks its query interval")
    if task.insertion_end <= task.insertion_start:
        raise ValueError(f"{task.name}: tandem duplication query interval is empty")
    selected_boundary = (
        task.left_boundary
        if task.selected_side == "left"
        else task.right_boundary
    )
    path = _resolve_reference_path(
        selected_boundary.path, reference_reader.index,
    )
    if path is None:
        raise KeyError(
            f"reference path {selected_boundary.path!r} is absent from the FAI"
        )
    position = selected_boundary.position
    contig_size = reference_reader.index[path][0]
    if position < 0 or position > contig_size:
        raise ValueError(
            f"{task.name}: insertion breakpoint {path}:{position} is outside "
            f"the reference contig length {contig_size}"
        )
    insertion_sequence = query_reader.fetch(
        task.contig,
        task.insertion_start,
        task.insertion_end,
        "+",
    )
    direction = ">" if selected_boundary.strand == "+" else "<"
    graph_cigar = core._format_interval_gcigar(
        direction,
        path,
        contig_size,
        position,
        position,
        (core.CigarOp(len(insertion_sequence), "I", insertion_sequence),),
    )
    if core.graph_cigar_query_span(graph_cigar, task.name) != len(
        insertion_sequence
    ):
        raise ValueError(f"{task.name}: pure-insertion graph CIGAR span mismatch")
    overlap_start = min(
        task.left_boundary.position, task.right_boundary.position,
    )
    overlap_end = max(
        task.left_boundary.position, task.right_boundary.position,
    )
    query_coord = core.Coord(
        task.contig, task.insertion_start, task.insertion_end, "+",
    )
    reference_coord = core.Coord(
        path, position, position, selected_boundary.strand,
    )
    overlap_coord = core.Coord(
        path, overlap_start, overlap_end, selected_boundary.strand,
    )
    return "\t".join((
        task.name,
        task.selected.reference_name,
        coord_text(query_coord),
        coord_text(reference_coord),
        coord_text(query_coord),
        coord_text(overlap_coord),
        graph_cigar,
    ))


def build_gap_row(
    task: GapTask,
    query_reader: core.FastaRegionReader,
    reference_reader: core.FastaRegionReader,
    anchor: int = DEFAULT_ANCHOR,
    maximum_reference_extension: int = DEFAULT_REFERENCE_EXTENSION,
) -> str:
    if task.mode in {"pure-insertion", "tandem-duplication"}:
        return _build_tandem_duplication_row(
            task, query_reader, reference_reader,
        )
    query_start, query_end, left_anchor, _right_anchor = _query_window(
        task, query_reader, anchor,
    )
    query_sequence = query_reader.fetch(
        task.contig, query_start, query_end, "+",
    )
    path, reference_start, reference_end, reference_strand = _reference_window(
        task, reference_reader, anchor, maximum_reference_extension,
    )
    reference_sequence = reference_reader.fetch(
        path, reference_start, reference_end, reference_strand,
    )
    operations = _align_reference_flank_ops(
        reference_sequence,
        query_sequence,
        # The existing upstream rescue aligns core-first, then restores the
        # original far-to-core traversal.  Reuse that tie-breaking behavior
        # for a gap owned by its right-hand neighbor.
        reverse_from_core=(
            task.mode == "one-sided" and task.selected_side == "right"
        ),
    )
    direction = ">" if reference_strand == "+" else "<"
    complete_cigar = core._format_interval_gcigar(
        direction,
        path,
        reference_reader.index[path][0],
        reference_start,
        reference_end,
        operations,
    )
    gap_size = task.end - task.start
    graph_cigar = core.slice_reference_cigar_by_query(
        complete_cigar,
        left_anchor,
        left_anchor + gap_size,
        task.name,
        # A one-sided alignment must remain connected to the selected
        # neighboring block's reference boundary.  Keep a terminal deletion
        # only on that core-facing side; terminal reference sequence on the
        # far/search-window side is not owned by this query gap. Bounded
        # alignments have anchors on both sides: a deletion exactly at either
        # inner slice boundary belongs to the gap and must survive removing
        # the anchors (e.g. 100=1000D5=100= becomes 1000D5=).
        include_left_boundary_deletions=(
            task.mode == "bounded"
            or (task.mode == "one-sided" and task.selected_side == "left")
        ),
        include_right_boundary_deletions=(
            task.mode == "bounded"
            or (task.mode == "one-sided" and task.selected_side == "right")
        ),
    )
    if core.graph_cigar_query_span(graph_cigar, task.name) != gap_size:
        raise ValueError(f"{task.name}: anchor truncation changed the query gap span")
    reference_coord = _reference_coord_from_cigar(graph_cigar, task.name)
    graph_cigar = query_only_graph_cigar(graph_cigar)
    return "\t".join((
        task.name,
        task.selected.reference_name,
        coord_text(core.Coord(task.contig, task.start, task.end, "+")),
        coord_text(reference_coord),
        coord_text(core.Coord(task.contig, query_start, query_end, "+")),
        coord_text(core.Coord(
            path,
            reference_start,
            reference_end,
            reference_strand,
        )),
        graph_cigar,
    ))


def _init_worker(
    query_path: str,
    reference_path: str,
    local_reference_templates: str,
    anchor: int,
    maximum_reference_extension: int,
) -> None:
    global _WORKER_QUERY_READER
    global _WORKER_REFERENCE_READER
    global _WORKER_ANCHOR
    global _WORKER_REFERENCE_EXTENSION
    _WORKER_QUERY_READER = core.FastaRegionReader(query_path)
    _WORKER_REFERENCE_READER = core.FastaRegionReader(
        reference_path,
        template_fasta=(local_reference_templates or None),
    )
    _WORKER_ANCHOR = anchor
    _WORKER_REFERENCE_EXTENSION = maximum_reference_extension


def _worker(task: GapTask) -> GapResult:
    task_started = time.monotonic()
    try:
        if _WORKER_QUERY_READER is None or _WORKER_REFERENCE_READER is None:
            raise RuntimeError("gap worker FASTA readers were not initialized")
        result = GapResult(
            task.index,
            build_gap_row(
                task,
                _WORKER_QUERY_READER,
                _WORKER_REFERENCE_READER,
                _WORKER_ANCHOR,
                _WORKER_REFERENCE_EXTENSION,
            ),
        )
    except Exception:
        result = GapResult(task.index, None, traceback.format_exc())
    task_elapsed = time.monotonic() - task_started
    if task_elapsed > 10:
        sys.stderr.write(
            "[fill_graphcigartoref_gaps] slow gap task "
            f"{task.name} ({task.end - task.start}bp/{task.mode}) "
            f"took {task_elapsed:.0f}s\n"
        )
    return result


def _worker_batch(batch: Sequence[GapTask]) -> List[GapResult]:
    return [_worker(task) for task in batch]


def _gap_task_batches(
    tasks: Sequence[GapTask], worker_count: int, chunksize: int,
) -> List[List[GapTask]]:
    """Order work largest-first and batch only the small gaps.

    Every aligner call is single-threaded (in-process mappy, or SSW/DP), so a
    large gap gains nothing from running alone in the parent.  Scheduling the
    longest tasks first keeps them from becoming the tail of the pool, while
    batching small gaps keeps IPC overhead negligible.
    """
    ordered = sorted(
        tasks, key=lambda task: (-(task.end - task.start), task.index),
    )
    large = [task for task in ordered if task.end - task.start >= 1_000]
    small = [task for task in ordered if task.end - task.start < 1_000]
    small_batch = chunksize or max(
        1, min(64, len(small) // max(1, worker_count * 8)),
    )
    batches: List[List[GapTask]] = [[task] for task in large]
    batches.extend(
        small[offset:offset + small_batch]
        for offset in range(0, len(small), small_batch)
    )
    return batches


def align_gap_tasks(
    tasks: Sequence[GapTask],
    query_path: str,
    reference_path: str,
    local_reference_templates: str,
    processes: int,
    chunksize: int,
    start_method: str,
    anchor: int,
    maximum_reference_extension: int,
) -> Tuple[List[str], List[GapResult]]:
    if not tasks:
        return [], []
    largest = sorted(
        tasks, key=lambda task: task.end - task.start, reverse=True,
    )[:5]
    sys.stderr.write(
        "[fill_graphcigartoref_gaps] aligning "
        f"{len(tasks)} gap task(s); largest: "
        + ", ".join(
            f"{task.name}={task.end - task.start}bp/{task.mode}"
            for task in largest
        )
        + "\n"
    )
    started = time.monotonic()
    completed = 0
    results: List[GapResult] = []

    # Every aligner call is single-threaded, so all gaps share one worker
    # pool. Large gaps are scheduled first, one per batch.
    worker_count = min(processes, len(tasks))
    large_count = sum(task.end - task.start >= 1_000 for task in tasks)
    sys.stderr.write(
        "[fill_graphcigartoref_gaps] scheduling "
        f"{len(tasks) - large_count} small (<1000bp) and {large_count} large "
        f"task(s) largest-first across {max(1, worker_count)} process(es)\n"
    )

    def report_progress(force: bool = False) -> None:
        if force or completed % 25 == 0:
            elapsed = max(1e-6, time.monotonic() - started)
            sys.stderr.write(
                "[fill_graphcigartoref_gaps] aligned "
                f"{completed}/{len(tasks)} gap task(s) "
                f"({elapsed:.0f}s elapsed)\n"
            )

    def run_serial(
        serial_tasks: Sequence[GapTask],
        query_reader: core.FastaRegionReader,
        reference_reader: core.FastaRegionReader,
    ) -> None:
        nonlocal completed
        for task in serial_tasks:
            task_started = time.monotonic()
            try:
                row = build_gap_row(
                    task,
                    query_reader,
                    reference_reader,
                    anchor,
                    maximum_reference_extension,
                )
                results.append(GapResult(task.index, row))
            except Exception:
                results.append(
                    GapResult(task.index, None, traceback.format_exc())
                )
            completed += 1
            task_elapsed = time.monotonic() - task_started
            if task_elapsed > 10:
                sys.stderr.write(
                    "[fill_graphcigartoref_gaps] slow gap task "
                    f"{task.name} ({task.end - task.start}bp/{task.mode}) "
                    f"took {task_elapsed:.0f}s\n"
                )
            report_progress()

    if worker_count > 1:
        context = mp.get_context(start_method)
        batches = _gap_task_batches(tasks, worker_count, chunksize)
        with context.Pool(
            processes=worker_count,
            initializer=_init_worker,
            initargs=(
                query_path,
                reference_path,
                local_reference_templates,
                anchor,
                maximum_reference_extension,
            ),
        ) as pool:
            result_iter = pool.imap_unordered(_worker_batch, batches, 1)
            pool_pending = len(batches)
            # A killed worker's batch is never re-run; stop instead of waiting.
            seen_workers: Dict[int, object] = {}
            while pool_pending > 0:
                try:
                    batch_results = _next_result(result_iter, pool, seen_workers, 60)
                except mp.TimeoutError:
                    elapsed = max(1e-6, time.monotonic() - started)
                    sys.stderr.write(
                        "[fill_graphcigartoref_gaps] still aligning: "
                        f"{completed}/{len(tasks)} gap task(s) done after "
                        f"{elapsed:.0f}s\n"
                    )
                    continue
                except StopIteration:
                    break
                pool_pending -= 1
                for result in batch_results:
                    results.append(result)
                    completed += 1
                    report_progress()
    else:
        query_reader = core.FastaRegionReader(query_path)
        reference_reader = core.FastaRegionReader(
            reference_path,
            template_fasta=(local_reference_templates or None),
        )
        try:
            run_serial(tasks, query_reader, reference_reader)
        finally:
            query_reader.handle.close()
            reference_reader.close()
    report_progress(force=True)
    results.sort(key=lambda result: result.index)
    return [result.row for result in results if result.row is not None], results


def _render_annotation_row(row: AnnotationRow) -> str:
    if len(row.fields) < 7:
        raise ValueError(f"{row.query_name}: missing original TSV fields")
    fields = list(row.fields)
    fields[2] = coord_text(row.query_coord)
    fields[5] = row.reference_alignment
    fields[6] = row.graph_cigar
    return "\t".join(fields)


def _base_rows_after_gapfill_trimming(
    input_path: str,
    original_rows: Sequence[AnnotationRow],
    trimmed_rows: Sequence[AnnotationRow],
) -> Iterable[str]:
    """Replace positive-width input rows with their gapfill-trimmed view."""
    original_lines = {row.line_number for row in original_rows}
    replacement = {
        row.line_number: _render_annotation_row(row)
        for row in trimmed_rows
    }
    with open(input_path, "rt") as source:
        for line_number, raw in enumerate(source, 1):
            text = raw.rstrip("\r\n")
            if not text:
                continue
            if line_number not in original_lines:
                yield text
            elif line_number in replacement:
                yield replacement[line_number]


def _write_output(
    input_path: str,
    output_path: str,
    base_rows: Iterable[str],
    added_rows: Iterable[str],
    gaps_only: bool,
) -> None:
    if not output_path:
        if not gaps_only:
            for row in base_rows:
                sys.stdout.write(row + "\n")
        for row in added_rows:
            sys.stdout.write(row + "\n")
        return

    output_path = os.path.abspath(os.path.expanduser(output_path))
    input_path = os.path.abspath(os.path.expanduser(input_path))
    same_path = output_path == input_path
    if same_path:
        directory = os.path.dirname(output_path) or "."
        fd, temporary = tempfile.mkstemp(
            prefix=os.path.basename(output_path) + ".gapfill.",
            dir=directory,
            text=True,
        )
        os.close(fd)
    else:
        temporary = output_path
    try:
        with open(temporary, "wt") as output:
            if not gaps_only:
                for row in base_rows:
                    output.write(row + "\n")
            for row in added_rows:
                output.write(row + "\n")
        if same_path:
            os.replace(temporary, output_path)
    finally:
        if same_path:
            try:
                os.remove(temporary)
            except FileNotFoundError:
                pass


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "-i", "--input", required=True,
        help="seven-column graphcigartoref_persample.py output",
    )
    parser.add_argument("--genomelift", required=True)
    parser.add_argument(
        "--genomelift-fix-output",
        default="",
        help=(
            "sparse corrected GenomeLift ownership TSV; defaults beside "
            "--genomelift with .genomeliftfix.tsv/.fix.tsv suffix"
        ),
    )
    parser.add_argument(
        "-q", "--fasta-query", required=True,
        help="faidxed query assembly FASTA",
    )
    parser.add_argument(
        "-r", "--reference", required=True,
        help="faidxed reference FASTA used by the input graph CIGAR",
    )
    parser.add_argument(
        "--local-reference-templates",
        default="",
        help="optional sparse local-template FASTA for reference-free graphs",
    )
    parser.add_argument("-o", "--output", default="")
    parser.add_argument(
        "--pseudo-linear-output",
        default="",
        help=(
            "exclusive pseudo-linear assignment TSV written after gap "
            "filling; defaults to SAMPLE.pseudolinear.tsv beside --output"
        ),
    )
    parser.add_argument(
        "--gaps-only", action="store_true",
        help="write only new gap rows instead of copying the input first",
    )
    parser.add_argument(
        "--query-genome", default="",
        help="sample_haplotype for gap names; inferred when omitted",
    )
    parser.add_argument("-t", "--processes", type=int, default=1)
    parser.add_argument("--chunksize", type=int, default=0)
    parser.add_argument(
        "--mp-start-method",
        choices=("fork", "spawn", "forkserver"),
        default="fork",
    )
    parser.add_argument("--anchor", type=int, default=DEFAULT_ANCHOR)
    parser.add_argument(
        "--maximum-gap", type=int, default=DEFAULT_MAXIMUM_GAP,
        help="maximum insertion/deletion size of this stage (default "
             f"{DEFAULT_MAXIMUM_GAP}): exclusive query-gap cost limit (ACGT x1, "
             "acgt x10; ambiguity rejected), the limit of two-sided gap "
             "alignment, and the largest reference gap between two mapped "
             "blocks that is called a deletion",
    )
    parser.add_argument(
        "--minimum-unmasked", type=int, default=None,
        help="deprecated; ignored under the weighted gap-cost rule",
    )
    parser.add_argument(
        "--minimum-unmasked-fraction",
        type=float,
        default=None,
        help="deprecated; ignored under the weighted gap-cost rule",
    )
    parser.add_argument(
        "--maximum-reference-extension",
        type=int,
        default=DEFAULT_REFERENCE_EXTENSION,
    )
    parser.add_argument(
        "--max-impute",
        type=int,
        default=DEFAULT_MAX_IMPUTE,
        help=(
            "ownership extension cap; keep equal to graphreftovcf.py "
            "--max-impute (default: 10000)"
        ),
    )
    parser.add_argument(
        "--strict", action="store_true", default=True,
        help="fail when any eligible gap cannot be aligned (default)",
    )
    parser.add_argument(
        "--allow-failed-gaps", dest="strict", action="store_false",
        help="continue with a warning if an eligible gap cannot be aligned",
    )
    args = parser.parse_args(argv)
    if args.processes < 1:
        parser.error("--processes must be >= 1")
    if args.chunksize < 0:
        parser.error("--chunksize must be >= 0")
    if args.anchor < 1:
        parser.error("--anchor must be >= 1")
    if args.maximum_gap < 1:
        parser.error("--maximum-gap must be >= 1")
    if args.minimum_unmasked is not None or args.minimum_unmasked_fraction is not None:
        sys.stderr.write(
            "[fill_graphcigartoref_gaps] --minimum-unmasked and "
            "--minimum-unmasked-fraction are deprecated and ignored; "
            "selection uses the weighted --maximum-gap cutoff\n"
        )
    if args.maximum_reference_extension < 1:
        parser.error("--maximum-reference-extension must be >= 1")
    if args.max_impute < 0:
        parser.error("--max-impute must be >= 0")
    return args


def run(args: argparse.Namespace) -> int:
    run_started = time.monotonic()
    input_path = os.path.abspath(os.path.expanduser(args.input))
    genomelift_path = os.path.abspath(os.path.expanduser(args.genomelift))
    genomelift_fix_path = (
        os.path.abspath(os.path.expanduser(args.genomelift_fix_output))
        if args.genomelift_fix_output
        else default_genomeliftfix_path(genomelift_path)
    )
    output_path = (
        os.path.abspath(os.path.expanduser(args.output)) if args.output else ""
    )
    pseudo_linear_path = (
        os.path.abspath(os.path.expanduser(args.pseudo_linear_output))
        if args.pseudo_linear_output
        else default_pseudolinear_path(output_path) if output_path else ""
    )
    if args.pseudo_linear_output and not output_path:
        raise ValueError("--pseudo-linear-output requires --output")
    if args.pseudo_linear_output and args.gaps_only:
        raise ValueError(
            "pseudo-linear assignment requires the complete post-gapfill "
            "table; do not combine --gaps-only with --pseudo-linear-output"
        )
    if args.gaps_only:
        pseudo_linear_path = ""
    query_path = os.path.abspath(os.path.expanduser(args.fasta_query))
    reference_path = os.path.abspath(os.path.expanduser(args.reference))
    local_reference_templates = (
        os.path.abspath(os.path.expanduser(args.local_reference_templates))
        if args.local_reference_templates else ""
    )
    for path in (
        input_path, genomelift_path, query_path, reference_path,
        local_reference_templates,
    ):
        if not path:
            continue
        if not os.path.isfile(path):
            raise FileNotFoundError(path)

    # This index deliberately excludes --local-reference-templates. It is the
    # authoritative distinction between primary-reference targets and the
    # alternative/novel loci added by that sparse template catalog.
    primary_reader = core.FastaRegionReader(reference_path)
    try:
        primary_reference_index = dict(primary_reader.index)
    finally:
        primary_reader.close()

    input_annotations = read_annotations(input_path)
    annotations, trim_stats = trim_annotations_for_gapfill(input_annotations)
    # A sequence alternative is an independent duplication/source alignment.
    # Preserve it in the output, but never let it extend PA ownership, fill a
    # location-layer gap, or manufacture a reference deletion.  Sequence-only
    # mappings carry role=main and remain eligible.
    ownership_annotations = [
        row for row in annotations
        if annotation_lift_role(row) != "alternative"
    ]
    lift_rows = read_genomelift(genomelift_path)
    lift_by_allele = {row.allele: row for row in lift_rows}
    query_genome = args.query_genome or infer_query_genome(
        input_annotations, lift_by_allele,
    )
    selected_lift_rows = {}
    for allele, row in lift_by_allele.items():
        try:
            genome = parse_allele_name(allele)[4]
        except ValueError:
            continue
        if genome == query_genome:
            selected_lift_rows[allele] = row
    lift_by_allele = selected_lift_rows

    ownership_started = time.monotonic()
    ownership_lift_rows = read_ownership_lift_rows(
        genomelift_path, query_genome,
    )
    resurrected_alleles = set()
    final_core, final_offsets, final_ownership_stats = (
        determine_final_pa_ownership(
            ownership_annotations,
            ownership_lift_rows,
            args.processes,
            primary_reference_index,
            resurrected_alleles,
        )
    )
    updated_pa_count = write_genomeliftfix(
        genomelift_fix_path,
        ownership_lift_rows,
        final_core,
        final_offsets,
        resurrected_alleles,
    )
    lift_by_allele = apply_final_ownership_to_lifts(
        lift_by_allele,
        final_core,
        final_offsets,
    )
    analysis_annotations, ownership_stats = (
        select_annotations_for_final_ownership(
            ownership_annotations,
            lift_by_allele,
            args.max_impute,
        )
    )
    ownership_elapsed = time.monotonic() - ownership_started

    sys.stderr.write(
        "[fill_graphcigartoref_gaps] finalized PA ownership before gap "
        f"analysis: {final_ownership_stats['mapped_pas']} mapped PA(s), "
        f"{final_ownership_stats['resurrected_pas']} resurrected PA(s), "
        f"{final_ownership_stats['contained_resurrected_pas']} contained "
        "resurrected PA(s) deferred to pseudo-linear assignment, "
        f"{final_ownership_stats['suppressed_unmapped_pas']} overlapping "
        "unmapped-only PA(s) removed, "
        f"{final_ownership_stats['ambiguous_mapped_pas']} disconnected "
        "mapped PA(s) removed, "
        f"{final_ownership_stats['unmapped_only_pas']} unmapped-only PA(s) "
        "retained at lowest priority, "
        f"{final_ownership_stats['non_extendable_pas']} alternative/novel "
        "PA(s) retained without extension, "
        f"{final_ownership_stats['unowned_pas']} PA(s) left unowned; wrote "
        f"{updated_pa_count} sparse override row(s) to "
        f"{genomelift_fix_path} in {ownership_elapsed:.2f}s\n"
    )

    discovery_started = time.monotonic()
    represented_deletions = read_represented_deletions(input_path)
    query_reader = core.FastaRegionReader(query_path)
    reference_reader = core.FastaRegionReader(
        reference_path,
        template_fasta=(local_reference_templates or None),
    )
    try:
        reference_lengths = {
            name: values[0] for name, values in reference_reader.index.items()
        }
        tasks, stats = discover_gap_tasks(
            analysis_annotations,
            lift_by_allele,
            query_reader,
            primary_reference_index,
            query_genome,
            args.maximum_gap,
        )
    finally:
        query_reader.handle.close()
        reference_reader.close()
    discovery_elapsed = time.monotonic() - discovery_started

    sys.stderr.write(
        "[fill_graphcigartoref_gaps] linear edge trimming before gap "
        f"analysis: {trim_stats['unchanged']} unchanged, "
        f"{trim_stats['trimmed']} trimmed, {trim_stats['removed']} without "
        "a confident core removed; trimmed rows replace their input rows\n"
    )
    sys.stderr.write(
        "[fill_graphcigartoref_gaps] corrected ownership analysis view: "
        f"{ownership_stats['logical_pa_rows']} logical PA row(s), "
        f"{ownership_stats['excluded_pa_rows']} disowned PA name(s), "
        f"{ownership_stats['excluded_rows']} row(s) excluded outright, "
        f"{ownership_stats['legacy_rows']} legacy generated row(s), "
        f"{ownership_stats['retained_bases']} retained query bp\n"
    )
    sys.stderr.write(
        "[fill_graphcigartoref_gaps] discovered "
        f"{stats['internal_gaps']} internal gap(s): "
        f"{stats['eligible_gaps']} queued, "
        f"{stats['masked_or_large']} failed size/masking thresholds, "
        f"{stats['missing_priority']} lacked usable neighboring priority, "
        f"{stats['non_primary_reference_boundary']} touched an alternative/"
        "novel target and were skipped, "
        f"{stats['unresolvable_reference_boundary']} had a non-reference-"
        "anchored selected neighbor, "
        f"{stats['zero_reference']} had zero-size same-reference gaps "
        f"({stats['query_insertion']} retained as pure query insertions), "
        f"{stats['unprojectable_tandem']} tandem overlap(s) could not be "
        "projected; "
        f"queued tandem duplications={stats['tandem_duplication']}, "
        f"queued modes bounded={stats['bounded_reference']}, "
        f"one-sided={stats['one_sided_reference']} in "
        f"{discovery_elapsed:.2f}s\n"
    )
    alignment_started = time.monotonic()
    rows, results = align_gap_tasks(
        tasks,
        query_path,
        reference_path,
        local_reference_templates,
        args.processes,
        args.chunksize,
        args.mp_start_method,
        args.anchor,
        args.maximum_reference_extension,
    )
    alignment_elapsed = time.monotonic() - alignment_started
    failures = [result for result in results if result.error]
    for result in failures:
        task = tasks[result.index - 1]
        sys.stderr.write(
            "[fill_graphcigartoref_gaps] warning: failed to align "
            f"{task.name} ({task.contig}:{task.start}-{task.end}):\n"
            f"{result.error}"
        )
    if failures and args.strict:
        raise RuntimeError(f"failed to align {len(failures)} eligible gap(s)")

    deletion_started = time.monotonic()
    generated_annotations = [
        annotation_from_tsv(row, len(input_annotations) + index + 1)
        for index, row in enumerate(rows)
    ]
    # With a pseudo-linear table, deletions are derived after the election
    # from the elected map (append_elected_deletions below), so the graph-CIGAR
    # DEL rows and the DELETION assignments agree with the elected flanks.
    deletion_rows, deletion_stats = ([], {}) if pseudo_linear_path else (
        discover_reference_gap_deletions(
            tuple(analysis_annotations) + tuple(generated_annotations),
            lift_by_allele,
            primary_reference_index,
            query_genome,
            represented_deletions,
        )
    )
    chrom_lengths = reference_lengths
    rendered_deletions = []
    rendered_deletion_bases = 0
    for row in deletion_rows:
        chrom_length = chrom_lengths[row.ref_coord.chrom]
        rendered = render_synthetic_deletion_or_warn(
            row,
            chrom_length,
            "fill_graphcigartoref_gaps",
        )
        if rendered is not None:
            rendered_deletions.append(rendered)
            clipped_start = max(0, min(row.ref_coord.start, chrom_length))
            clipped_end = max(
                clipped_start, min(row.ref_coord.end, chrom_length),
            )
            rendered_deletion_bases += clipped_end - clipped_start
    base_rows = _base_rows_after_gapfill_trimming(
        input_path, input_annotations, annotations,
    )
    def added_rows_iter() -> Iterable[str]:
        yield from rows
        yield from rendered_deletions

    _write_output(
        input_path,
        output_path,
        base_rows,
        added_rows_iter(),
        args.gaps_only,
    )
    assignment_counts = {}
    emitted_deletions = len(rendered_deletions)
    if pseudo_linear_path:
        assignment_counts = pseudolinear.build_assignments(
            output_path,
            (genomelift_path, genomelift_fix_path),
            pseudo_linear_path,
            args.max_impute,
        )
        deletions, deletion_stats = elected_map_deletions(
            pseudo_linear_path,
            primary_reference_index,
            query_genome,
            represented_deletions,
            args.maximum_gap,
        )
        emitted_deletions, rendered_deletion_bases = append_elected_deletions(
            output_path, pseudo_linear_path, deletions, chrom_lengths,
        )
        assignment_counts = dict(assignment_counts)
        assignment_counts["DELETION"] = (
            assignment_counts.get("DELETION", 0) + emitted_deletions
        )
        sys.stderr.write(
            "[fill_graphcigartoref_gaps] elected-map deletions: "
            f"{emitted_deletions} row(s) ({rendered_deletion_bases} bp), "
            f"{deletion_stats['insertion_joined_gaps']} joined through an "
            "elected insertion (insertion plus deletion); "
            f"{deletion_stats['opposite_direction_gaps']} gap(s) lie between "
            "blocks traversed in opposite directions; "
            f"{deletion_stats['reference_gaps_over_limit']} pair(s) further "
            f"apart than {args.maximum_gap} bp on the "
            f"reference ({deletion_stats['reference_gap_bases_over_limit']} "
            "bp) gave no deletion; "
            f"{deletion_stats['reference_bases_deleted_by_another_pair']} bp "
            "were already deleted by a closer pair\n"
        )
    deletion_elapsed = time.monotonic() - deletion_started
    sys.stderr.write(
        f"[fill_graphcigartoref_gaps] emitted {len(rows)}/{len(tasks)} gap row(s)"
        f" with {args.processes} requested process(es); inspected "
        f"{deletion_stats['positive_reference_gaps']} positive reference "
        f"gap(s) ({deletion_stats['reference_gap_bases']} bp), found "
        f"{deletion_stats['reference_gap_covered_bases']} bp represented by "
        "another query alignment; skipped "
        f"{deletion_stats['positive_query_gaps_skipped']} gap(s) "
        f"({deletion_stats['positive_query_gap_bases_skipped']} query bp) "
        "with unresolved query sequence and "
        f"{deletion_stats['query_overlaps_skipped']} pair(s) with query "
        "overlap; emitted "
        f"{emitted_deletions}/"
        f"{deletion_stats['reference_deletions']} uncovered deletion row(s) "
        f"({rendered_deletion_bases} bp); alignment "
        f"{alignment_elapsed:.2f}s, deletion/output "
        f"{deletion_elapsed:.2f}s; pseudo-linear assignments "
        f"primary={assignment_counts.get('PRIMARY', 0)}, "
        f"insertion={assignment_counts.get('INSERTION', 0)}, "
        f"deletion={assignment_counts.get('DELETION', 0)}, "
        f"unmapped={assignment_counts.get('UNMAPPED', 0)}"
        + (f" in {pseudo_linear_path}" if pseudo_linear_path else " skipped (stdout/gaps-only)")
        + "; total "
        f"{time.monotonic() - run_started:.2f}s\n"
    )
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    try:
        return run(parse_args(argv))
    except Exception as error:
        print(f"fill_graphcigartoref_gaps.py: error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
