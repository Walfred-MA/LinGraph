import importlib.util
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import localgraphtolinear as linear

spec = importlib.util.spec_from_file_location(
    "reconstruct_local_linear", ROOT / "tools/reconstruct_local_linear.py",
)
reconstruct = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reconstruct)


class PayloadTests(unittest.TestCase):
    def test_clipping_mismatch_payload_and_pairwise_legacy_payload(self):
        self.assertEqual(linear.cigar_cutrrange("3M4XtGca2M", 4, 8),
                         (4, 8, "3XGca1M"))
        self.assertEqual(linear.cigar_cutrrange("3M4XAAAAttgc2M", 4, 8),
                         (4, 8, "3Xtgc1M"))
        self.assertEqual(linear.cigar_cutrrange("3M4Xtt2M", 4, 8),
                         (4, 8, "3Xt1M"))
        self.assertEqual(linear.cigar_cutrrange("3M4X2M", 4, 8),
                         (4, 8, "3X1M"))

    def test_insertions_at_chunk_boundaries_and_ends(self):
        chunks = [["ref_0_6", 0, 3, 1, 0, 3, "1"],
                  ["ref_0_6", 3, 6, 1, 0, 3, "2"]]
        _, _, cigars = linear.findglobalcigar(
            [">ref_0_6:2Iac3M2Igt3M2Ita"], chunks, 12, "", "",
        )
        self.assertEqual(cigars, [">2Iac3M2Igt", ">3M2Ita"])

    def test_gap_preserves_partial_available_bases(self):
        chunks = [["ref_0_10", 3, 10, 1, 0, 7, "1"]]
        _, _, cigars = linear.findglobalcigar(
            [">ref_0_10:2Iac3Xtt10M"], chunks, 15, "", "",
        )
        self.assertEqual(cigars, [">2Iac2Itt1I7M3I"])

    def test_reverse_cut(self):
        self.assertEqual(linear.cigar_cutrrange("2M3Xacg2M", 2, 5, -1),
                         (2, 5, "3Xcgt"))

    def test_matching_bases_moved_to_gaps_are_recoverable(self):
        alignment = linear._QueryCigar(
            ">ref:10M", reference="ACGTACGTAA",
        )
        _, _, cigars = linear.findglobalcigar(
            [alignment], [["ref", 1, 9, 1, 0, 8, "1"]], 10, "", "",
        )
        self.assertEqual(cigars, [">1IA8M1IA"])
        self.assertEqual(reconstruct.reconstruct_cigar("CGTACGTA", cigars[0]),
                         "ACGTACGTAA")

    def test_query_offsets_leave_unrepresented_flanks_unknown(self):
        alignment = linear._QueryCigar(
            ">ref:10M", query_start=5, reference="ACGTACGTAA",
        )
        _, _, cigars = linear.findglobalcigar(
            [alignment], [["ref", 2, 8, 1, 0, 6, "1"]], 20, "", "",
        )
        self.assertEqual(cigars, [">5I2IAC6M2IAA5I"])

    def test_msa_order_preserved_with_column_membership_cache(self):
        paths = [["1", "2", "3", "5"], ["1", "2", "4", "5"],
                 ["1", "2", "2_2", "3", "5"]]
        order = linear.msa_linear_path(paths)
        self.assertEqual(set(order), {token for path in paths for token in path})
        for path in paths:
            self.assertEqual([order[token] for token in path],
                             sorted(order[token] for token in path))

    def test_payload_free_clipping_preserves_legacy_results(self):
        legacy = linear._load_legacy()
        body = "2I3M2I4X2D7M2I"
        for start in range(16):
            for end in range(start + 1, 17):
                self.assertEqual(linear.cigar_cutrrange(body, start, end),
                                 legacy.cigar_cutrrange(body, start, end))

    def test_cli_roundtrip_and_missing_payloads(self):
        rng = random.Random(42)
        reference = "".join(rng.choice("ACGT") for _ in range(240))
        node = "ref_0_240"
        payload = "3Iacg60M4Xttaa50M2D124M2Igg"
        query = "acg" + reference[:60] + "ttaa" + reference[64:114] + reference[116:] + "gg"
        examples = [
            ("reference", "+", f">{node}", f">{node}:240M", "0_240", "0_240", reference),
            ("payload", "+", f">{node}", f">{node}:{payload}", "0_240", "0_243", query),
            ("minus_row", "-", f">{node}", f">{node}:{payload}", "0_240", "0_243", linear.reverse_complement(query)),
            ("split", "+", f">{node}", f">{node}:60H120M60H", "60_180", "0_120", reference[60:180]),
            ("reverse", "+", f"<{node}", f"<{node}:5IATcga240M3ICca", "0_240", "0_248", "ATcga" + linear.reverse_complement(reference) + "Cca"),
            ("repeat", "+", f">{node}<{node}", f">{node}:240M<{node}:240M", "0_240;0_240", "0_240;240_480", reference + linear.reverse_complement(reference)),
            ("missing", "+", f">{node}", f">{node}:60M3I60M2X118M", "0_240", "0_243", "N" * 243),
            ("unaligned", "-", "*", "4Iacgt", ".", "0_4", "acgt"),
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            ref, fasta, align, output = [root / name for name in ("ref.FA", "query.fa", "align.txt", "linear.gaf")]
            ref.write_text(f">{node}\n{reference}\n")
            fasta.write_text("".join(f">{row[0]}\n{row[-1]}\n" for row in examples))
            align.write_text("hotspot_index\tcontig\tstart\tend\tstrand\tqueryname\tgraph_path\tgraphcigar\trefpositions\tqpositions\n" + "".join(
                f"1\tchr1\t0\t{len(seq)}\t{strand}\t{name}\t{path}\t{cigar}\t{rp}\t{qp}\n"
                for name, strand, path, cigar, rp, qp, seq in examples
            ))
            process = subprocess.run(
                [sys.executable, str(ROOT / "scripts/localgraphtolinear.py"),
                 "-i", str(align), "-q", str(fasta), "-r", str(ref),
                 "-o", str(output), "-t", "2"], capture_output=True, text=True,
            )
            self.assertEqual(process.returncode, 0, process.stderr)
            segments, rows = {}, {}
            for line in output.read_text().splitlines():
                fields = line.split("\t")
                if fields[0] == "S":
                    segments[fields[1]] = fields[2]
                else:
                    rows[fields[1]] = fields
            for name, _strand, _path, _cigar, _rp, _qp, seq in examples:
                if name == "missing":
                    with self.assertRaisesRegex(ValueError, "missing query payload"):
                        reconstruct.reconstruct_row(segments, rows[name])
                else:
                    self.assertEqual(reconstruct.reconstruct_row(segments, rows[name]), seq, name)


if __name__ == "__main__":
    unittest.main()
