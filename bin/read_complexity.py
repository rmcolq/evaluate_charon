#!/usr/bin/env python3
"""Sequence complexity and GC of every read in a FASTQ (the reads a method kept): read_id<TAB>compression<TAB>gc, gzipped.

compression is the size of the read's sequence compressed with gzip (default level) over its length, the measure Charon
uses (its `compression` column), so the reads every method keeps can be compared on it: low values are low-complexity
sequence (repeats, homopolymers). gc is (G+C)/(A+C+G+T), case-insensitive, ignoring N and any other symbol; NaN for a
read with no A, C, G or T. A pair (two files, mates in the same order) is one row under the shared id, over both
mates' sequence. A /1 or /2 suffix is dropped from ids.

  read_complexity.py -o kept.complexity.tsv.gz kept.fq.gz [kept_2.fq.gz]
"""
import argparse
import gzip
import itertools
import re
import sys
import zlib

SUFFIX = re.compile(r"/[12]$")


def compression(sequence):
    """gzip-compressed size over length, as Charon computes it (zlib level 6 with a gzip header)."""
    if not sequence:
        return float("nan")
    packer = zlib.compressobj(6, zlib.DEFLATED, 31)
    return len(packer.compress(sequence) + packer.flush()) / len(sequence)


def gc(sequence):
    """(G+C)/(A+C+G+T), case-insensitive; other symbols (N, IUPAC codes) are ignored. NaN without any ACGT."""
    sequence = sequence.upper()
    strong = sequence.count(b"G") + sequence.count(b"C")
    total = strong + sequence.count(b"A") + sequence.count(b"T")
    return strong / total if total else float("nan")


def records(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline().rstrip(b"\r\n")
            handle.readline()
            handle.readline()
            yield SUFFIX.sub("", header[1:].split()[0].decode()), sequence


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fastq", nargs="+", help="one FASTQ, or the two files of a pair")
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()
    if len(args.fastq) > 2:
        parser.error("give one FASTQ, or the two files of a pair")

    n = 0
    with gzip.open(args.output, "wt", compresslevel=3) as out:
        out.write("read_id\tcompression\tgc\n")
        for mates in itertools.zip_longest(*(records(p) for p in args.fastq)):
            if None in mates:
                sys.exit("The two files of the pair have different numbers of reads")
            if len(mates) == 2 and mates[0][0] != mates[1][0]:
                sys.exit(f"The two files are not in step: {mates[0][0]} and {mates[1][0]}")
            sequence = b"".join(seq for _, seq in mates)
            out.write(f"{mates[0][0]}\t{compression(sequence):.4f}\t{gc(sequence):.4f}\n")
            n += 1
    sys.stderr.write(f"{n} reads\n")


if __name__ == "__main__":
    main()
