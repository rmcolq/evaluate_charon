#!/usr/bin/env python3
"""Pool the BLAST queries of every sample and method into one set of chunks.

Each search reads the whole BLAST database, so the time is set by the number of searches, not the number of reads.
The reads of all samples and methods are therefore searched together: a read is searched once per sample, however
many methods let it through, and reads already in the cache are not searched again.

Input: a manifest (sample, label) with one line per query file, in the order of the files in --queries (named query,
or query1, query2, ... as Nextflow stages them); a sample and label may have several files. Files may be gzipped.
The label is, for example, the method whose reads these are.
Output:
- chunk_NNNN.fasta: the reads to search, named q<N> (read ids of different samples may be the same);
- map.tsv: chunk, q<N>, sample, read id;
- selected.tsv: sample, method, read id, reason, for every read whose result the sample and method need; reason is
  "pass" (the read passes the evaluation filter) or "sampled:<stratum>" (a filtered read in the stratified sample);
- strata.tsv: sample, method, stratum, reads in the stratum, reads sampled from it (the sizes needed to extrapolate);
- groups.tsv: sample, method, for every sample and method, including those with no reads;
- published/<sample>/<sample>_<method>_blast_queries.fasta.gz: the reads of each sample and method, before any selection.

Which reads are searched, per sample and method (see blast_scope.py): every read that passes the evaluation filter
(mean quality >= --min_qual and length >= --min_length, from the sample's --read_quals table), plus --per_stratum reads
of each stratum of the filtered reads, a seeded sample (--seed). With --max_reads, the passing reads are capped at a
seeded sample of that many (by read, as the strata, so methods share it). A sample with no --read_quals table has no filter: all its reads are searched. A
method in --skip_methods searches nothing new: it keeps only the reads of that selection whose result is already in
the cache.

A sample and label with a preset strata table (--preset_strata: <sample>.<label>.strata.tsv, read_id<TAB>stratum, e.g.
Charon's uncalled reads from uncalled.py strata) is sampled differently: only the reads in its table can be searched,
--preset_per_stratum of each of its strata (the same seeded hash sample), and none of its reads is searched for
passing the filter alone. Its strata are written to strata.tsv under their own names.
"""
import argparse
import gzip
import os
import re

import blast_scope


def safe(read_id):
    """The cache file name of a read (the same rule as before pooling, so existing caches still match)."""
    return re.sub(r"[^A-Za-z0-9._-]", "_", read_id)


def open_text(path):
    with open(path, "rb") as handle:
        gzipped = handle.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gzipped else open(path)


def staged_files(directory):
    """The staged query files in their original order: query, or query1, query2, ..."""
    names = os.listdir(directory)
    return [os.path.join(directory, name) for name in sorted(names, key=lambda n: int(n[len("query"):] or 0))]


def read_fasta(path):
    """(id, sequence) for each record; the id is the header up to the first space or tab; wrapped FASTA is fine."""
    read_id, seq = None, []
    with open_text(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if read_id is not None:
                    yield read_id, "".join(seq)
                read_id, seq = re.split(r"[ \t]", line[1:], maxsplit=1)[0], []
            elif line:
                seq.append(line)
    if read_id is not None:
        yield read_id, "".join(seq)


def load_read_quals(directory, wanted):
    """sample -> {read id (without /1 /2): (length, mean quality or None)} for the read ids in wanted[sample], for
    each sample with a table (only the reads that are queries are kept in memory)."""
    out = {}
    if not directory or not os.path.isdir(directory):
        return out
    for name in os.listdir(directory):
        if not name.endswith(".read_quals.tsv.gz"):
            continue
        sample = name[: -len(".read_quals.tsv.gz")]
        ids = wanted.get(sample, set())
        quals = {}
        with gzip.open(os.path.join(directory, name), "rt") as handle:
            next(handle, None)
            for line in handle:
                read_id, length, mean_q = line.rstrip("\n").split("\t")
                read_id = re.sub(r"/[12]$", "", read_id)
                if read_id in ids:
                    quals[read_id] = (int(length), float(mean_q) if mean_q else None)
        out[sample] = quals
    return out


def pair_id(read_id):
    return re.sub(r"/[12]$", "", read_id)


def load_preset_strata(directory):
    """(sample, label) -> {pair id: stratum} from <sample>.<label>.strata.tsv files."""
    out = {}
    if not directory or not os.path.isdir(directory):
        return out
    for name in os.listdir(directory):
        if not name.endswith(".strata.tsv"):
            continue
        sample, _, label = name[: -len(".strata.tsv")].rpartition(".")
        table = {}
        with open(os.path.join(directory, name)) as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 2 and fields[1]:
                    table[pair_id(fields[0])] = fields[1]
        out[(sample, label)] = table
    return out


def select(sample, method, ids, quals, args, preset=None):
    """(selected ids, {pair id: reason}, {stratum: (population, sampled)}) of one sample and method. With preset
    ({pair id: stratum}), only a sample of --preset_per_stratum per preset stratum."""
    pairs = list(dict.fromkeys(pair_id(read_id) for read_id in ids))
    if preset is not None:
        by_stratum = {}
        for p in pairs:
            if p in preset:
                by_stratum.setdefault(preset[p], set()).add(p)
        sampled = blast_scope.stratified_sample(by_stratum, args.preset_per_stratum, args.seed, sample)
        reason = {p: f"sampled:{name}" for name, chosen in sampled.items() for p in chosen}
        sizes = {name: (len(by_stratum[name]), len(sampled[name])) for name in by_stratum}
        return [read_id for read_id in ids if pair_id(read_id) in reason], reason, sizes
    if quals is None:
        # no table: no filter, every read searched
        passing, by_stratum = pairs, {}
    else:
        passing, by_stratum = [], {}
        for p in pairs:
            length, mean_q = quals.get(p, (0, None))
            name = blast_scope.stratum(mean_q, length, args.min_qual, args.min_length)
            if name is None:
                passing.append(p)
            else:
                by_stratum.setdefault(name, set()).add(p)
    if args.max_reads and len(passing) > args.max_reads:
        # a seeded sample by read (the same hash as the strata): the same reads every run, so cached results are reused,
        # and a read capped in for one method is in for every method that kept it
        capped = blast_scope.stratified_sample({"pass": set(passing)}, args.max_reads, args.seed, sample)["pass"]
        passing = [p for p in passing if p in capped]
    reason = {p: "pass" for p in passing}
    sampled = blast_scope.stratified_sample(by_stratum, args.per_stratum, args.seed, sample)
    for name, chosen in sampled.items():
        for p in chosen:
            reason[p] = f"sampled:{name}"
    sizes = {name: (len(by_stratum[name]), len(sampled[name])) for name in by_stratum}
    return [read_id for read_id in ids if pair_id(read_id) in reason], reason, sizes


def cached(cache, sample, read_id):
    return bool(cache) and os.path.exists(os.path.join(cache, sample, safe(read_id) + ".done"))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", required=True, help="TSV: sample, label; one line per file in --queries")
    parser.add_argument("--queries", required=True, help="directory of the staged query files")
    parser.add_argument("--cache", default="", help="cache directory (<cache>/<sample>/<read>.done); empty for none")
    parser.add_argument("--max_reads", type=int, default=0, help="search at most this many of the reads passing the "
                        "filter per sample and method, a seeded sample by read (0: all)")
    parser.add_argument("--chunk_reads", type=int, required=True, help="reads per chunk")
    parser.add_argument("--read_quals", default="", help="directory of <sample>.read_quals.tsv.gz (read_qualities.py), "
                        "for the evaluation filter; a sample without one has no filter")
    parser.add_argument("--min_qual", type=float, default=7, help="mean quality a read needs to pass the filter")
    parser.add_argument("--min_length", type=int, default=140, help="length a read needs to pass the filter")
    parser.add_argument("--per_stratum", type=int, default=0, help="filtered reads to search per stratum, sample and "
                        "method (0: none)")
    parser.add_argument("--seed", default="11", help="seed of the stratified sample")
    parser.add_argument("--preset_strata", default="", help="directory of <sample>.<label>.strata.tsv (read id, "
                        "stratum): those samples and labels are only sampled, --preset_per_stratum per stratum")
    parser.add_argument("--preset_per_stratum", type=int, default=0, help="reads to search per preset stratum (0: none)")
    parser.add_argument("--skip_methods", default="", help="comma-separated methods to search nothing new for "
                        "(their cached results are still used)")
    args = parser.parse_args()
    skip = {m for m in args.skip_methods.split(",") if m}

    # unique reads of each sample and method, in the order first seen
    reads = {}  # (sample, method) -> {read id: sequence}
    with open(args.manifest) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle if line.strip()]
    files = staged_files(args.queries)
    if len(files) != len(rows):
        raise SystemExit(f"{len(rows)} manifest lines but {len(files)} query files")
    for (sample, method), fasta in zip(rows, files):
        group = reads.setdefault((sample, method), {})
        for read_id, seq in read_fasta(fasta):
            group.setdefault(read_id, seq)

    wanted = {}
    for (sample, method), group in reads.items():
        wanted.setdefault(sample, set()).update(pair_id(read_id) for read_id in group)
    quals_by_sample = load_read_quals(args.read_quals, wanted)
    presets = load_preset_strata(args.preset_strata)

    os.makedirs("published", exist_ok=True)
    selected = {}  # (sample, method) -> [read id]
    reasons = {}  # (sample, method) -> {pair id: reason}
    sizes = {}  # (sample, method) -> {stratum: (population, sampled)}
    for (sample, method), group in reads.items():
        os.makedirs(f"published/{sample}", exist_ok=True)
        with gzip.open(f"published/{sample}/{sample}_{method}_blast_queries.fasta.gz", "wt") as out:
            for read_id, seq in group.items():
                out.write(f">{read_id}\n{seq}\n")
        ids, reasons[(sample, method)], sizes[(sample, method)] = select(sample, method, list(group),
                                                                         quals_by_sample.get(sample), args,
                                                                         presets.get((sample, method)))
        if method in skip:
            ids = [read_id for read_id in ids if cached(args.cache, sample, read_id)]
        selected[(sample, method)] = ids

    with open("groups.tsv", "w") as out:
        for sample, method in reads:
            out.write(f"{sample}\t{method}\n")
    with open("selected.tsv", "w") as out:
        for (sample, method), ids in selected.items():
            for read_id in ids:
                out.write(f"{sample}\t{method}\t{read_id}\t{reasons[(sample, method)][pair_id(read_id)]}\n")
    with open("strata.tsv", "w") as out:
        out.write("sample\tmethod\tstratum\tn_reads\tn_sampled\n")
        for (sample, method), by_stratum in sizes.items():
            names = sorted(by_stratum) if (sample, method) in presets else \
                blast_scope.strata(args.min_qual, args.min_length)
            for name in names:
                n, k = by_stratum.get(name, (0, 0))
                out.write(f"{sample}\t{method}\t{name}\t{n}\t{k}\n")

    # each read of a sample once, unless the cache already has its result
    todo = {}  # (sample, read id) -> sequence
    for (sample, method), ids in selected.items():
        for read_id in ids:
            key = (sample, read_id)
            if key in todo:
                continue
            if cached(args.cache, sample, read_id):
                continue
            todo[key] = reads[(sample, method)][read_id]

    chunk_reads = max(1, args.chunk_reads)
    with open("map.tsv", "w") as mapping:
        chunk = None
        for n, ((sample, read_id), seq) in enumerate(todo.items()):
            if n % chunk_reads == 0:
                if chunk:
                    chunk.close()
                name = f"chunk_{n // chunk_reads:04d}"
                chunk = open(f"{name}.fasta", "w")
            chunk.write(f">q{n}\n{seq}\n")
            mapping.write(f"{name}\tq{n}\t{sample}\t{read_id}\n")
        if chunk:
            chunk.close()
    for (sample, method), ids in selected.items():
        n_sampled = sum(k for _, k in sizes[(sample, method)].values())
        print(f"{sample}\t{method}: {len(reads[(sample, method)])} candidates, {len(ids)} selected "
              f"({n_sampled} pairs or reads in the stratified sample of filtered reads)"
              f"{' [skipped: cached results only]' if method in skip else ''}")
    print(f"{len(todo)} reads to search in {-(-len(todo) // chunk_reads)} chunks "
          f"({sum(len(ids) for ids in selected.values())} reads needed by {len(selected)} samples and methods)")


if __name__ == "__main__":
    main()
