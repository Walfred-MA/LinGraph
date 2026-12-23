"""A called synthetic deletion row counts as reference coverage."""
import random
import subprocess
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1]


def test_called_synthetic_deletion_is_reference_coverage(tmp_path):
    rng = random.Random(1)
    ref = "".join(rng.choice("ACGT") for _ in range(2000))
    query = ref[:500] + ref[800:1300]
    (tmp_path / "ref.fa").write_text(">chr1\n" + ref + "\n")
    (tmp_path / "ref.fa.fai").write_text("chr1\t2000\t6\t2000\t2001\n")
    (tmp_path / "q.fa").write_text(">S#1#ctg1\n" + query + "\n")
    (tmp_path / "q.fa.fai").write_text("S#1#ctg1\t1000\t10\t1000\t1001\n")
    rows = [
        ("g1_S_h1_1", "g1_CHM13_h1_1", "S#1#ctg1:0-500+", "chr1:0-500+",
         "S#1#ctg1:0-500+", "chr1:0-500+", ">chr1:500=1500H"),
        ("g2_S_h1_2", "g2_CHM13_h1_2", "S#1#ctg1:500-1000+", "chr1:800-1300+",
         "S#1#ctg1:500-1000+", "chr1:800-1300+", ">chr1:800H500=700H"),
        ("DELchr1p500p800_S_h1_1", "g1_CHM13_h1_1", "S#1#ctg1:500-500+",
         "chr1:500-800+", ".", "chr1:500-800+", ">chr1:500H300D1200H"),
    ]
    (tmp_path / "in.tsv").write_text("".join("\t".join(r) + "\n" for r in rows))
    out = tmp_path / "out.vcf"
    subprocess.run([
        sys.executable, str(SCRIPTS / "graphreftovcf_persample.py"),
        "-i", str(tmp_path / "in.tsv"), "-r", str(tmp_path / "ref.fa"),
        "-s", str(tmp_path / "q.fa"), "-o", str(out), "-c", "S_h1", "--noPAtag",
    ], check=True, capture_output=True)
    lines = out.read_text().splitlines()
    coverage = [line for line in lines if line.startswith("##referenceCoverage=<")]
    assert coverage == [
        '##referenceCoverage=<Sample="S_h1",Chrom="chr1",Start=0,End=1300>'
    ]
    assert any(
        line.startswith("chr1\t500\t") and "SVTYPE=DEL;END=800;" in line
        for line in lines
    )
