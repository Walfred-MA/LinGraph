"""The run-chroms launcher must expect the settings the chromosome jobs
record in merge.done (graphvcfmerge.merge_locus_vcfs), else every finished
chromosome looks stale (11-04: --merge-recurrent was missing)."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(HERE / "cohort_call_snakemake" / "workflow" / "scripts"), str(HERE)]

import graphvcfmerge_checkpoints as checkpoints  # noqa: E402
import graphvcfmerge_stages as stages  # noqa: E402

BASE = ["python", "graphvcfmerge.py", "--stage", "chrom", "--minsvsize", "20",
        "--size-similarity", "0.5", "--kmermatch", "/x/KmerMatch"]


def expected(**extra):
    return checkpoints.settings({**checkpoints.DEFAULT_SETTINGS, "minsvsize": 20,
                                 "size_similarity": 0.5, "kmermatch": "/x/KmerMatch",
                                 **extra})


def test_merge_recurrent_recorded():
    got = checkpoints.settings(stages.completion_context(BASE + ["--merge-recurrent"]))
    assert got == expected(merge_recurrent=True, partial_merge_min_size=300)
    got = checkpoints.settings(stages.completion_context(
        BASE + ["--merge-recurrent", "--partial-merge-min-size", "500"]))
    assert got == expected(merge_recurrent=True, partial_merge_min_size=500)


def test_partial_merge_recorded():
    got = checkpoints.settings(stages.completion_context(BASE + ["--partial-merge"]))
    assert got == expected(partial_merge=True, partial_merge_singleton=(10_000, 0.5),
                           partial_merge_min_size=300, size_similarity=0.0)


def test_plain_unchanged():
    assert checkpoints.settings(stages.completion_context(BASE)) == expected()
