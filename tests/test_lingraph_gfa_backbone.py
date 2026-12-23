"""LinGraph's GFA export uses the backbone the cohort was called against."""
from argparse import Namespace
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'scripts'))
import LinGraph  # noqa: E402


def fasta(path, records):
    data, index = bytearray(), []
    for header, sequence in records:
        data.extend(b'>' + header.encode() + b'\n')
        index.append(f'{header.split()[0]}\t{len(sequence)}\t{len(data)}\t{len(sequence)}\t{len(sequence) + 1}\n')
        data.extend(sequence.encode() + b'\n')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(bytes(data))
    Path(str(path) + '.fai').write_text(''.join(index))
    return path


def choose(tmp_path, records, reference=None, ref=('CHM13_h1', 'chm13.fa')):
    if records is not None:
        fasta(tmp_path / 'graph' / 'inputs' / 'reference_alternatives_novels.fa', records)
    return LinGraph.gfa_backbone(Namespace(reference=reference), tmp_path / 'graph', (ref[0], Path(ref[1])))


def test_cohort_called_against_another_backbone_uses_its_own_fasta(tmp_path):
    # The 11-08 test2 case: graph built on HG38, cohort called against CHM13.
    records = [('chr1 source=HG38_h1:chr1:0-8+', 'ACGTACGT'), ('chr2 source=HG38_h1:chr2:0-4+', 'ACGT')]
    assert choose(tmp_path, records) == Path('chm13.fa')


def test_matching_backbone_keeps_the_combined_fasta(tmp_path):
    records = [('chr1 source=CHM13_h1:chr1:0-8+', 'ACGTACGT'), ('novel_1 source=Q1:c:0-4+', 'ACGT')]
    assert choose(tmp_path, records) == tmp_path / 'graph/inputs/reference_alternatives_novels.fa'


def test_imported_alternatives_do_not_name_the_backbone(tmp_path):
    records = [('alt1 source=HG38_h1:chr9:0-4+ sequence_role=imported_alternative', 'ACGT'),
               ('chr1 source=CHM13_h1:chr1:0-8+', 'ACGTACGT')]
    assert choose(tmp_path, records) == tmp_path / 'graph/inputs/reference_alternatives_novels.fa'


def test_unsourced_combined_fasta_and_explicit_reference(tmp_path):
    combined = tmp_path / 'graph/inputs/reference_alternatives_novels.fa'
    assert choose(tmp_path, [('chr1', 'ACGTACGT')]) == combined
    assert choose(tmp_path, [('chr1 source=HG38_h1:chr1:0-8+', 'ACGTACGT')], reference='CHM13_h1') == Path('chm13.fa')


def test_missing_combined_fasta_is_left_to_the_caller(tmp_path):
    assert choose(tmp_path, None) == tmp_path / 'graph/inputs/reference_alternatives_novels.fa'
