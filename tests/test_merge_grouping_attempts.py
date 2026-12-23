"""Initial grouping shares an input-VCF-count budget across both paths."""
from pathlib import Path
import random
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import graphvcfmerge_kmer as kmer


def test_related_sequences_group_after_two_unrelated_templates():
    rng = random.Random(76)
    base = ''.join(rng.choice('ACGT') for _ in range(600))
    related = []
    for i in range(6):
        position = 20 + i * 70
        alternative = next(b for b in 'ACGT' if b != base[position])
        related.append(base[:position] + alternative + base[position + 1:])
    sequences = ['A' * 620, 'C' * 610] + related
    members = [(1000, 1000, len(sequence), (i, 0, 'INS'), i)
               for i, sequence in enumerate(sequences)]
    groups = kmer.refine_loaded(members, sequences, {}, {
        'size_similarity': .5, 'sequence_similarity': .5,
        'input_paths': [f'{i}.vcf' for i in range(len(members))],
    })
    assert {frozenset(member[4] for member in group) for _, group in groups} == {
        frozenset([0]), frozenset([1]), frozenset(range(2, 8)),
    }
    for representative, group in groups:
        for member in group:
            if member[4] != representative[4]:
                assert member[5]


@pytest.mark.parametrize('vcf_count', [1, 3, 4, 6])
def test_template_and_fallback_attempts_share_cohort_file_count(monkeypatch, vcf_count):
    # Four groups each accept one member, providing an ordered fallback for the
    # final query. All records here come from one file; use the whole cohort's
    # VCF count, not the files at this site or the number of sample columns.
    sequences = ['A' * (1000 - i) for i in range(9)]
    members = [(1000, 1000, len(sequence), (0, i, 'INS'), i)
               for i, sequence in enumerate(sequences)]
    attempts = []

    def align(args):
        _store, template_locator, batch = args
        template = 1000 - template_locator[1]
        results = []
        for query, _locator in batch:
            if query == 8:
                attempts.append(('direct', template))
            passes = template % 2 == 0 and query == template + 1
            results.append((query, float(passes), '900=' if passes else None))
        return results

    def score(args):
        raise AssertionError("Initial fallback must use ordered alignments, not k-mer ranking")

    def align_fallback(args):
        results = []
        for query, _q, candidate, _c in args[1]:
            if query == 8:
                attempts.append(('fallback', candidate))
            # The third fallback attempt (sixth total) is a match. It must be
            # accepted with six VCFs, and never attempted with a smaller cap.
            passes = query == 8 and candidate == 5
            results.append((query, candidate, float(passes), '900=' if passes else None))
        return results

    monkeypatch.setattr(kmer, '_alignment_task', align)
    monkeypatch.setattr(kmer, '_paired_score_task', score)
    monkeypatch.setattr(kmer, '_alignment_pair_task', align_fallback)
    # Inspect initial grouping without the independent bridge rescue.
    monkeypatch.setattr(kmer, '_bridge_later_groups', lambda partitions, *args: partitions)
    groups = kmer.refine_loaded(members, sequences, {}, {
        'input_paths': [f'{i}.vcf' for i in range(vcf_count)],
        'sample_names': [f's{i}' for i in range(20)],
        'size_similarity': .5, 'sequence_similarity': .5,
    })
    expected = [('direct', 0), ('fallback', 1), ('direct', 2),
                ('fallback', 3), ('direct', 4), ('fallback', 5)]
    assert attempts == expected[:vcf_count]
    actual = next({m[4] for m in group} for _, group in groups if any(m[4] == 8 for m in group))
    assert actual == ({4, 5, 8} if vcf_count == 6 else {8})
