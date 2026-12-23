#!/usr/bin/env python3
"""Reconstruct sequences from localgraphtolinear's custom S/L output.

M and = are exact matches in this format; X/I require query base payloads.
Traverse L's path column in query order, not its linear-display CIGAR order.
QS:Z:- restores forward/original query orientation. Without QS, the stored
orientation is returned (older files do not encode the original strand).
Missing bases raise an error; they are never silently filled with reference
bases or Ns. Case in M/= comes from the graph, not the original query mask.
"""
import argparse
from pathlib import Path
import re
import sys
import tempfile
import os

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from localgraphtolinear import cigar_operations, reverse_complement


def reconstruct_cigar(reference, cigar):
    result = []
    cursor = 0
    for size, op, payload in cigar_operations(cigar):
        if op in "M=XS":
            if cursor + size > len(reference):
                raise ValueError("CIGAR exceeds segment sequence")
            if op in "M=":
                result.append(reference[cursor:cursor + size])
            else:
                if len(payload) != size:
                    raise ValueError(f"missing query payload for {size}{op}")
                result.append(payload)
            cursor += size
        elif op == "I":
            if len(payload) != size:
                raise ValueError(f"missing query payload for {size}I")
            result.append(payload)
        elif op in "DHN":
            cursor += size
        if cursor > len(reference):
            raise ValueError("CIGAR exceeds segment sequence")
    if cursor != len(reference):
        raise ValueError("CIGAR does not consume the complete segment")
    return "".join(result)


def reconstruct_row(segments, fields, stored_orientation=False):
    name, path, cigar = fields[1], fields[3], fields[5]
    tags = dict(tag.split(":", 2)[::2] for tag in fields[6:] if tag.count(":") >= 2)
    encoded = {}
    parts = re.findall(r"([<>])([^:<>]+):([^<>]+)", cigar)
    if parts and "".join(f"{d}{t}:{c}" for d, t, c in parts) != cigar:
        raise ValueError(f"{name}: invalid segmented CIGAR")
    for direction, token, body in parts:
        if token in encoded:
            raise ValueError(f"{name}: repeated occurrence token {token}")
        encoded[token] = (direction, body)
    result = []
    traversal = re.findall(r"([<>])([^<>]+)", path)
    if "".join(d + t for d, t in traversal) != path:
        raise ValueError(f"{name}: invalid query path")
    for direction, token in traversal:
        if token not in encoded or encoded[token][0] != direction:
            raise ValueError(f"{name}: missing/misoriented CIGAR for {token}")
        ref = segments["s_" + token.split("_", 1)[0]]
        if direction == "<":
            ref = reverse_complement(ref)
        result.append(reconstruct_cigar(ref, encoded[token][1]))
    sequence = "".join(result)
    if not traversal and "UC" in tags:
        sequence = reconstruct_cigar("", tags["UC"])
    expected = sum(int(tags.get(key, "0")) for key in ("SR", "L1", "L2"))
    if len(sequence) != expected:
        raise ValueError(f"{name}: reconstructed {len(sequence)} bases, expected {expected}")
    if tags.get("QS", "+") not in ("+", "-"):
        raise ValueError(f"{name}: invalid QS strand")
    if tags.get("QS") == "-" and not stored_orientation:
        sequence = reverse_complement(sequence)
    return sequence


def records(path, stored_orientation=False):
    segments = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "S":
                segments[fields[1]] = fields[2]
            elif fields[0] == "L":
                try:
                    yield fields[1], reconstruct_row(segments, fields, stored_orientation)
                except (KeyError, ValueError) as error:
                    raise ValueError(f"{fields[1]}: {error}") from error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="localgraphtolinear S/L file")
    parser.add_argument("output", help="reconstructed FASTA")
    parser.add_argument("--stored-orientation", action="store_true")
    args = parser.parse_args()
    destination = Path(args.output).resolve()
    descriptor, temporary = tempfile.mkstemp(dir=destination.parent, prefix=".reconstruct.")
    count = 0
    try:
        with os.fdopen(descriptor, "w") as output:
            for name, sequence in records(args.input, args.stored_orientation):
                output.write(f">{name}\n")
                for start in range(0, len(sequence), 80):
                    output.write(sequence[start:start + 80] + "\n")
                count += 1
        os.replace(temporary, destination)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    print(f"Reconstructed {count} sequences into {destination}")


if __name__ == "__main__":
    main()
