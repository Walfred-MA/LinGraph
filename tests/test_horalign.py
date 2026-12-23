import importlib.util
import random
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
sys.path.insert(0, str(SCRIPTS))


def load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f'{name}.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


bga = load('block_guided_align')
plot = load('horalign_plot')


def rc(seq):
    return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def example():
    rng = random.Random(1)
    T = ''.join(rng.choice('ACGT') for _ in range(400))
    novel = ''.join(rng.choice('ACGT') for _ in range(60))
    mismatch = 'A' if T[150] != 'A' else 'C'
    Q = T[:100] + rc(T[300:350]) + T[100:150] + mismatch + T[151:200] + novel
    bga.T, bga.Q = T, Q
    a = bga.Piece('block', 0, 0, [(100, '=')])
    moved = bga.Piece('relocated', 100, 300, [(50, '=')], strand='-')
    b = bga.Piece('block', 150, 100, [(50, '='), (1, 'X'), (49, '=')])
    return T, Q, novel, mismatch, a, moved, b


def test_graph_cigar_main_path_and_reverse_relocation():
    T, Q, novel, mismatch, a, moved, b = example()
    text = bga.graph_cigar([a, b], [moved], 'ref')
    assert text == (f'>ref:100=<ref:50H50=300H>50=1X{T[150]}{mismatch}49=200D60I{novel}')
    query, main_length = bga.decode_graph_cigar(text)
    assert query == Q and main_length == len(T)


def test_leading_relocation_declares_the_main_path():
    T, Q, novel, mismatch, a, moved, b = example()
    first = bga.Piece('relocated', 0, 300, [(100, '=')])
    bga.Q = T[300:400] + Q[100:]
    text = bga.graph_cigar([b], [first, moved], 'ref')
    assert text.startswith('>ref:100D>ref:300H100=0H')
    query, main_length = bga.decode_graph_cigar(text)
    assert query == bga.Q and main_length == len(T)


def test_main_chain_keeps_the_reference_forward_pieces():
    example()
    a = bga.Piece('block', 0, 0, [(100, '=')])
    back = bga.Piece('block', 100, 50, [(30, '=')])
    b = bga.Piece('block', 130, 100, [(100, '=')])
    assert bga.main_chain([b, back, a]) == [a, b]


def test_plot_reads_relocations_as_insertions(tmp_path):
    T, Q, novel, mismatch, a, moved, b = example()
    path = tmp_path / 'x.gcigar'
    path.write_text(bga.graph_cigar([a, b], [moved], 'ref') + '\n')
    name, ref_length, events, qlen = plot.read_gcigar(str(path), 50)
    assert (name, ref_length, qlen) == ('ref', 400, len(Q))
    assert [(e['kind'], e['r0'], e['r1'], e['q0'], e['q1']) for e in events] == [
        ('aligned', 0, 100, 0, 100), ('ins', 100, 100, 100, 150),
        ('aligned', 100, 200, 150, 250), ('del', 200, 400, 250, 250), ('ins', 400, 400, 250, 310)]




def test_replace_uncertain_left_aligns_expansions_between_anchors():
    def pair(q, t): return {'op': 'pair', 'query_cell': q, 'target_cell': t}
    def qgap(q): return {'op': 'query_gap', 'query_cell': q, 'target_cell': None}
    # anchor 0-100; stretch of 25 query cells against 3 target cells; anchor 26-104
    rows = [pair(0, 100)] + [qgap(q) for q in range(1, 10)] + [pair(10, 101)] + \
           [qgap(q) for q in range(11, 20)] + [pair(20, 102), pair(21, 103)] + \
           [qgap(q) for q in range(22, 26)] + [pair(26, 104)]
    best = {0: (100, 0.9, 0.2), 26: (104, 0.8, 0.1), 10: (101, 0.05, 0.05)}
    pairs, replaced = bga.replace_uncertain(rows, best, min_extra=20)
    assert replaced == 1
    assert pairs == [(0, 100), (1, 101), (2, 102), (3, 103), (26, 104)]
    # too few extra copies: the DP's pairs stay
    pairs, replaced = bga.replace_uncertain(rows, best, min_extra=30)
    assert replaced == 0 and pairs == [(0, 100), (10, 101), (20, 102), (21, 103), (26, 104)]
