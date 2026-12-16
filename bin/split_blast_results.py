#!/usr/bin/env python3
"""Give each sample and method its BLAST results from the pooled search (see pool_blast_queries.py).

Each result line is "<search>\t<BLAST line>", <search> being "all", "nonhuman" or "human"; the query id (q<N>) is replaced by
the read id. Every read whose search finished (now or in the cache) also gets a "searched\t<read id>" line, so a read
searched without hits can be told from one that was never searched (e.g. left out by --blast_max_reads or
--blast_skip_methods). A read in the stratified sample of filtered reads (selected.tsv's fourth column,
"sampled:<stratum>"; see pool_blast_queries.py) also gets a "sampled\t<read id>\t<stratum>" line first, searched or not.
A read whose search failed, or whose chunk has no result file (its task failed), is written as
"failed\t<read id>". New results are added to the cache, if there is one; reads which were not searched this time
take their results from it.

Output: out/<sample>/blast/<sample>.<method>.results_blastn.txt for every sample and method in groups.tsv.

Memory does not grow with the number of hits: map.tsv is read one chunk at a time (it lists the chunks one after the
other), each chunk's result file is read once, and the hits of each read are written straight to the cache (or, with no
cache, to a temporary "spool" directory of the same layout, for the reads in selected.tsv only). The output files are
then written by reading selected.tsv once, taking each read's hits from that directory. Only the set of selected reads,
the set of failed selected reads and one chunk's kept lines are held in memory.

Hits from the human genome database ("human" lines) are reduced: BLAST has no -max_hsps here, so a repetitive read can
have thousands of hits on each chromosome (27 GB for 22,000 reads on HPRC nanopore). For each read and subject only the
first line with the highest bitscore and the first line with the highest identity are kept, in their original order.
evaluate.py takes from the human lines only the best bitscore (with its coverage and identity), the highest identity and
the hit locations (human_accs), so everything but human_accs is unchanged; human_accs lists those kept hits. Other lines
are kept as they are. Results from an older cache are reduced the same way when written out.
"""
import argparse
import os
import re
import shutil
from contextlib import ExitStack
from itertools import groupby


def safe(read_id):
    return re.sub(r"[^A-Za-z0-9._-]", "_", read_id)


# "human", then the 13 BLAST columns (BLAST_FIELDS in evaluate.py), or the 11 of results and cached results from before
# qstart and qend were added to the -outfmt; the columns used here (subject, identity, bitscore) are in both
HUMAN_FIELDS = (12, 14)


class ReadHits:
    """The result lines of one read, with the human lines reduced (see the module docstring)."""

    def __init__(self):
        self.lines = []  # (order, line) of the lines kept as they are
        self.human = {}  # subject -> [(bitscore, order, line), (pident, order, line)]
        self.count = 0

    def add(self, fields):
        order, self.count = self.count, self.count + 1
        line = "\t".join(fields)
        if fields[0] != "human":
            self.lines.append((order, line))
            return
        if len(fields) not in HUMAN_FIELDS:
            raise SystemExit(f"Unexpected number of columns ({len(fields)}) in a human BLAST line: {line}")
        bitscore, pident = float(fields[10]), float(fields[8])
        best = self.human.get(fields[2])
        if best is None:
            self.human[fields[2]] = [(bitscore, order, line), (pident, order, line)]
            return
        if bitscore > best[0][0]:
            best[0] = (bitscore, order, line)
        if pident > best[1][0]:
            best[1] = (pident, order, line)

    def text(self):
        kept = dict(self.lines)
        for best in self.human.values():
            for _, order, line in best:
                kept[order] = line
        return "".join(kept[order] + "\n" for order in sorted(kept))


def reduce_text(handle):
    """The lines of a cached results file, reduced."""
    hits = ReadHits()
    for line in handle:
        if line.strip():
            hits.add(line.rstrip("\n").split("\t"))
    return hits.text()


def chunk_runs(map_path):
    """(chunk, [(q<N>, sample, read id)]) for each chunk of map.tsv; a chunk's lines must be together."""
    seen = set()
    with open(map_path) as handle:
        rows = (line.rstrip("\n").split("\t") for line in handle if line.strip())
        for chunk, run in groupby(rows, key=lambda fields: fields[0]):
            if chunk in seen:
                raise SystemExit(f"map.tsv: the lines of chunk {chunk} are not together")
            seen.add(chunk)
            yield chunk, [(qid, sample, read_id) for _, qid, sample, read_id in run]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--map", required=True)
    parser.add_argument("--selected", required=True)
    parser.add_argument("--groups", required=True)
    parser.add_argument("--results_dir", required=True, help="directory of results_<chunk>.txt files")
    parser.add_argument("--cache", default="", help="cache directory; empty for none")
    args = parser.parse_args()

    wanted = set()  # (sample, read id) of selected.tsv
    with open(args.selected) as handle:
        for line in handle:
            sample, _, read_id = line.rstrip("\n").split("\t")[:3]
            wanted.add((sample, read_id))

    # Results of this run go to the cache, or to a spool directory with the same layout (<dir>/<sample>/<read>.txt/.done).
    store = args.cache or "spool"
    spool = not args.cache
    failed = set()  # selected (sample, read id) whose search failed
    for chunk, queries in chunk_runs(args.map):
        path = os.path.join(args.results_dir, f"results_{chunk}.txt")
        if not os.path.exists(path):
            failed.update((sample, read_id) for _, sample, read_id in queries if (sample, read_id) in wanted)
            continue
        query = {qid: (sample, read_id) for qid, sample, read_id in queries}
        chunk_failed = set()
        hits = {}  # (sample, read id) -> ReadHits of this chunk
        with open(path) as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if fields[0] == "failed":
                    chunk_failed.add(fields[1])
                    continue
                key = query[fields[1]]
                fields[1] = key[1]
                if spool and key not in wanted:
                    continue
                if key not in hits:
                    hits[key] = ReadHits()
                hits[key].add(fields)
        for qid, key in query.items():
            if qid in chunk_failed:
                if key in wanted:
                    failed.add(key)
                continue
            if spool and key not in wanted:
                continue
            sample, read_id = key
            base = os.path.join(store, sample, safe(read_id))
            os.makedirs(os.path.dirname(base), exist_ok=True)
            if key in hits:
                with open(base + ".txt", "w") as out:
                    out.write(hits.pop(key).text())
            elif os.path.exists(base + ".txt"):
                os.remove(base + ".txt")
            open(base + ".done", "w").close()

    with open(args.groups) as handle:
        groups = [tuple(line.rstrip("\n").split("\t")) for line in handle if line.strip()]
    with ExitStack() as stack:
        outputs = {}
        for sample, method in groups:
            os.makedirs(f"out/{sample}/blast", exist_ok=True)
            outputs[(sample, method)] = stack.enter_context(open(f"out/{sample}/blast/{sample}.{method}.results_blastn.txt", "w"))
        with open(args.selected) as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                sample, method, read_id = fields[:3]
                out = outputs.get((sample, method))
                if out is None:
                    continue
                if len(fields) > 3 and fields[3].startswith("sampled:"):
                    out.write(f"sampled\t{read_id}\t{fields[3][len('sampled:'):]}\n")
                base = os.path.join(store, sample, safe(read_id))
                if (sample, read_id) not in failed and os.path.exists(base + ".done"):
                    out.write(f"searched\t{read_id}\n")
                    if os.path.exists(base + ".txt"):
                        with open(base + ".txt") as cached:
                            out.write(reduce_text(cached))
                else:
                    out.write(f"failed\t{read_id}\n")
    if spool:
        shutil.rmtree(store, ignore_errors=True)


if __name__ == "__main__":
    main()
