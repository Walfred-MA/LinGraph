"""Coverage must include emitted main-path insertions absent from graph rows."""
import csv
from pathlib import Path
import subprocess
import sys

import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
import compare_vcf_coverage as coverage


def mapping(identifier, start, end, *, path='pri', category='INSERTION', sample='S', reference='chr1:10-10+'):
    return (f'##pseudoLinearMapping=<ID="{identifier}",Sample="{sample}",'
            f'Query="q:{start}-{end}+",Reference="{reference}",Category="{category}",Path="{path}">\n')


def record(identifier, coord, *, sample='1:q:', other='.', filter_value='PASS'):
    return (f'chr1\t10\tcall\tA\t<INS>\t.\t{filter_value}\tPAMAP={identifier}\t'
            f'GT:ASSEMBLYCONTIG:QUERYCOORD\t{sample}{coord}\t{other}\n')


def write_vcf(tmp_path, mappings='', records='', system='0-based-half-open', alphabet='ACGT_only'):
    path = tmp_path / 'calls.vcf'
    path.write_text(
        '##fileformat=VCFv4.2\n'
        '##referenceCoverageCoordinateSystem=0-based-half-open\n'
        '##referenceCoverage=<Sample="S",Chrom="chr1",Start=0,End=20>\n'
        f'##querySequenceAlphabetFilter={alphabet}\n'
        f'##pseudoLinearMappingCoordinateSystem={system}\n' + mappings +
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\tT\n' + records)
    return path


def called(path):
    header = coverage.read_vcf_reference_coverage(str(path))
    return coverage.read_called_insertion_query_rows(str(path), header, 'S', {'q': 30}, {'q': 'q'})


def test_only_emitted_main_insertions_and_exact_observation_spans(tmp_path):
    maps = (mapping(1, 5, 15) + mapping(2, 16, 19, path='alt')
            + mapping(3, 19, 21, category='UNMAPPED')
            + mapping(4, 21, 25)  # Header-only: no emitted record.
            + mapping(5, 25, 28, sample='T')
            + mapping(6, 28, 30, reference='.'))
    records = (record('1', '8-18-') + record('1', '8-18-')
               + record('2,3,5,6', '0-30+') + record('1', '5-15+', filter_value='FAIL'))
    assert called(write_vcf(tmp_path, maps, records)) == [('q', 8, 15)]


def test_multi_observations_and_no_call(tmp_path):
    maps = mapping(1, 0, 30)
    records = record('1', '2-4+,6-8-', sample='1:q,q:') + record('1', '10-20+', sample='0:q:')
    assert called(write_vcf(tmp_path, maps, records)) == [('q', 2, 4), ('q', 6, 8)]


def test_legacy_header_preserves_graph_only_behavior(tmp_path):
    assert called(write_vcf(tmp_path)) == []


def test_bad_coordinates_fail_instead_of_inflating_coverage(tmp_path):
    for system, span in [('1-based', (5, 10)), ('0-based-half-open', (5, 35)), ('0-based-half-open', (10, 5))]:
        with unittest.TestCase().assertRaises(ValueError):
            called(write_vcf(tmp_path, mapping(1, *span), record('1', '5-10+'), system=system))


def fasta(path, name, sequence):
    path.write_text(f'>{name}\n{sequence}\n')
    Path(str(path) + '.fai').write_text(f'{name}\t{len(sequence)}\t{len(name) + 2}\t{len(sequence)}\t{len(sequence) + 1}\n')


def check_cli(tmp_path, alphabet):
    # The graph covers 0:5 and 15:20. An insertion adds 5:10, overlapping
    # the graph by two bases. A second insertion at 10:15 includes N.
    fasta(tmp_path / 'q.fa', 'q', 'AAAAA' + 'acgAA' + 'NNaaA' + 'AAAAA')
    fasta(tmp_path / 'r.fa', 'chr1', 'A' * 20)
    graph = tmp_path / 'graph.tsv'
    graph.write_text('x\ty\tq:0-5+\t.\t.\t.\t.\nx\ty\tq:15-20+\t.\t.\t.\t.\n')
    vcf = write_vcf(tmp_path, mapping(1, 3, 10) + mapping(2, 10, 15),
                    record('1', '3-10+') + record('2', '10-15+'), alphabet=alphabet)
    prefix = tmp_path / 'audit'
    subprocess.run([sys.executable, str(SCRIPTS / 'compare_vcf_coverage.py'),
                    '--vcf', str(vcf), '--graphcigar', str(graph), '--sample', 'S',
                    '--reference-fai', str(tmp_path / 'r.fa.fai'),
                    '--query-fai', str(tmp_path / 'q.fa.fai'), '--threads', '1', '-o', str(prefix)],
                   check=True, capture_output=True, text=True)
    with Path(str(prefix) + '.summary.tsv').open() as handle:
        rows = list(csv.DictReader((line for line in handle if not line.startswith('#')), delimiter='\t'))
    row = next(row for row in rows if row['scope'] == 'query' and row['category'] == 'total_unannotated')
    # Exactly the second span remains when ACGT_only is enforced; none with
    # the filter disabled. No double count from the first span's graph overlap.
    assert tuple(int(row[k]) for k in ('total_bases', 'masked_bases', 'unmasked_bases', 'ambiguous_bases')) == (
        (5, 2, 1, 2) if alphabet == 'ACGT_only' else (0, 0, 0, 0))


def test_cli_union_mask_counts_and_ambiguous_filter(tmp_path):
    check_cli(tmp_path, 'ACGT_only')
    check_cli(tmp_path, 'disabled')


class QueryInsertionCoverageTests(unittest.TestCase):
    pass


def isolated(function):
    def run(self):
        with tempfile.TemporaryDirectory() as directory:
            function(Path(directory))
    return run


for name, function in list(globals().items()):
    if name.startswith('test_') and callable(function):
        setattr(QueryInsertionCoverageTests, name, isolated(function))
        del globals()[name]


if __name__ == '__main__':
    unittest.main()
