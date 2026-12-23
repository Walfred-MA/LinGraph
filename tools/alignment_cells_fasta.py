#!/usr/bin/env python3
"""Write one FASTA record per graph-path step of an _align.txt, plus the graph.

Each row's graph path is split into its steps (column 7) and query segments
(column 10, coordinates on the oriented query). The oriented query is the
row's record from the align query FASTA, reverse-complemented when column 5
is '-'. Records are named WINDOW:START-END|>NODE (or |<NODE); with --graph,
every graph record follows as graph|NAME. The output is the input for
KmerNormSparse. With --genome-order, the steps of a '-' row are written in
reverse so that all cells follow the query's forward genome order (their
coordinates stay on the oriented query); use this for block-level DP.
With --aligned-only, a cell is only the part of the step aligned to its graph
block (first to last aligned base, using the step's graph CIGAR in column 8);
leading and trailing inserted query bases are written to OUTPUT.insertions.tsv
instead, and a step with no aligned base becomes only an insertion.

    python tools/alignment_cells_fasta.py -a NAME_align.txt -q NAME_query.fasta \
        -g NAME.FA -o NAME.cells.fa
"""
import argparse
import re
import sys

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def records(path):
    name, parts = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-a", "--align", required=True, help="_align.txt (10 columns)")
    parser.add_argument("-q", "--query", required=True, help="FASTA of the aligned query records")
    parser.add_argument("-g", "--graph", help="graph .FA whose records are appended")
    parser.add_argument("-o", "--output", required=True)
    parser.add_argument("--aligned-only", action="store_true",
                        help="trim cells to their block-aligned bases; inserted bases go to "
                             "OUTPUT.insertions.tsv")
    parser.add_argument("--genome-order", action="store_true",
                        help="write the steps of '-' rows in reverse (forward genome order)")
    args = parser.parse_args(argv)

    query = dict(records(args.query))
    steps = 0
    inserted = []
    with open(args.output, "w") as out:
        for line in open(args.align):
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "hotspot_index" or len(fields) < 10 or fields[6] in ("", "*"):
                continue
            name, strand = fields[5], fields[4]
            if name not in query:
                raise ValueError(f"{name} is not in {args.query}")
            sequence = query[name]
            if strand == "-":
                sequence = sequence.translate(COMPLEMENT)[::-1]
            path = re.findall(r"[<>][^<>]+", fields[6])
            spans = fields[9].split(";")
            if len(path) != len(spans):
                raise ValueError(f"{name}: {len(path)} path steps but {len(spans)} query spans")
            cigars = re.findall(r"[<>][^<>:]+:([^<>]*)", fields[7])
            if args.aligned_only and len(cigars) != len(path):
                raise ValueError(f"{name}: {len(path)} path steps but {len(cigars)} step CIGARs")
            pairs = list(zip(path, spans, cigars if args.aligned_only else [""] * len(path)))
            if args.genome_order and strand == "-":
                pairs.reverse()
            for step, span, cigar in pairs:
                start, end = map(int, span.split("_"))
                if args.aligned_only:
                    ops = [(int(n), op) for n, op in re.findall(r"(\d+)([A-Z=])", cigar)]
                    if sum(n for n, op in ops if op in "MIX=S") != end - start:
                        raise ValueError(f"{name}: step {step} CIGAR does not match span {span}")
                    aligned = [k for k, (_, op) in enumerate(ops) if op in "MX="]
                    if not aligned:
                        inserted.append((name, start, end, step, "whole"))
                        continue
                    lead = sum(n for n, op in ops[:aligned[0]] if op in "IS")
                    trail = sum(n for n, op in ops[aligned[-1] + 1:] if op in "IS")
                    if lead:
                        inserted.append((name, start, start + lead, step, "before"))
                    if trail:
                        inserted.append((name, end - trail, end, step, "after"))
                    start, end = start + lead, end - trail
                out.write(f">{name}:{start}-{end}|{step}\n{sequence[start:end]}\n")
                steps += 1
        blocks = 0
        if args.graph:
            for name, sequence in records(args.graph):
                out.write(f">graph|{name}\n{sequence}\n")
                blocks += 1
    if args.aligned_only:
        with open(args.output + ".insertions.tsv", "w") as out:
            out.write("query\tstart\tend\tstep\tside\n")
            for row in inserted:
                out.write("\t".join(map(str, row)) + "\n")
    print(f"[cells] {steps} path-step segments + {blocks} graph blocks -> {args.output}"
          + (f"; {len(inserted)} inserted stretches, {sum(e - s for _, s, e, _, _ in inserted)} bp"
             if args.aligned_only else ""), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
