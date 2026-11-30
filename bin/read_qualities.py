#!/usr/bin/env python3
"""Length and mean quality of every read in a sample: read_id<TAB>length<TAB>mean_q, gzipped, for evaluate.py's
leak rates on reads passing a quality filter (--min_eval_qual). The mean quality is the Phred score of the mean
error probability, as for the other quality columns. A pair (two files, mates in the same order) is one row under the
shared id: its length is both mates' and its quality is over both mates' bases. A /1 or /2 suffix is dropped from ids.

  read_qualities.py -o sample.read_quals.tsv.gz reads.fq.gz [reads_2.fq.gz]
"""
import argparse
import gzip
import itertools
import re
import shutil
import subprocess
import sys

import numpy as np

# error probability of each quality character (Phred+33)
ERROR = np.power(10.0, -(np.arange(256, dtype=float) - 33) / 10)
ERROR[:33] = 1.0
SUFFIX = re.compile(r"/[12]$")


def open_fastq(path):
    if path.endswith(".gz"):
        if shutil.which("gzip"):
            # much faster than the gzip module for large files
            proc = subprocess.Popen(["gzip", "-dc", path], stdout=subprocess.PIPE, bufsize=1 << 20)
            return proc.stdout, proc
        return gzip.open(path, "rb"), None
    return open(path, "rb"), None


def records(handle):
    while True:
        header = handle.readline()
        if not header:
            return
        handle.readline()
        handle.readline()
        qual = handle.readline().rstrip(b"\r\n")
        read_id = SUFFIX.sub("", header[1:].split()[0].decode())
        yield read_id, qual


def error_sum(qual):
    return float(ERROR[np.frombuffer(qual, dtype=np.uint8)].sum())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fastq", nargs="+", help="one FASTQ, or the two files of a pair")
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()
    if len(args.fastq) > 2:
        parser.error("give one FASTQ, or the two files of a pair")

    opened = [open_fastq(p) for p in args.fastq]
    streams = [records(h) for h, _ in opened]
    n = 0
    with gzip.open(args.output, "wt", compresslevel=3) as out:
        out.write("read_id\tlength\tmean_q\n")
        for mates in itertools.zip_longest(*streams):
            if None in mates:
                sys.exit("The two files of the pair have different numbers of reads")
            read_id = mates[0][0]
            if len(mates) == 2 and mates[1][0] != read_id:
                sys.exit(f"The two files are not in step: {read_id} and {mates[1][0]}")
            length = sum(len(q) for _, q in mates)
            if length == 0:
                out.write(f"{read_id}\t0\t\n")
            else:
                mean_q = -10 * np.log10(sum(error_sum(q) for _, q in mates) / length)
                out.write(f"{read_id}\t{length}\t{mean_q:.2f}\n")
            n += 1
    for handle, proc in opened:
        handle.close()
        if proc is not None and proc.wait() != 0:
            sys.exit(f"gzip failed with exit code {proc.returncode}")
    sys.stderr.write(f"{n} reads\n")


if __name__ == "__main__":
    main()
