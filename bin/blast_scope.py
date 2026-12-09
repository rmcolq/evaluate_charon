#!/usr/bin/env python3
"""Which reads are BLAST searched: the evaluation filter, its strata and the stratified sample of filtered reads.

Shared by pool_blast_queries.py (which picks the reads) and evaluate.py (which reports them), so both use one rule.

- A read passes the filter if its own mean quality (Phred of the mean error probability, read_qualities.py) is at least
  --min_eval_qual and its length at least --min_eval_length. The same reads pass for every method.
- A read that fails is in one stratum of a cross of quality and length bands: quality q0-4, q4-<Q>, q<Q>+ and length
  len0-70, len70-<L>, len<L>+, with Q and L the filter's cutoffs (7 and 140: q0-4, q4-7, q7+ and len0-70, len70-140,
  len140+). The q<Q>+ and len<L>+ cell is the passing reads, so it is not a stratum: 8 strata with the defaults. A band
  edge at or below 0, or not above the edge before it, is left out (e.g. with --min_eval_length 50, the length bands are
  len0-50 and len50+). A read with no quality (length 0) is in the lowest quality band.
- The sample of a stratum is the reads with the lowest seeded hash of their (pair) id, so it is a uniform random sample
  that does not depend on the order of the reads, and a read picked for one method is picked for every other method
  whose stratum population contains it (fewer searches, as the cache holds one result per sample and read).
"""
import hashlib
import math

QUAL_EDGE = 4
LENGTH_EDGE = 70


def _edges(fixed, cutoff):
    return [e for e in sorted({fixed, cutoff}) if e > 0 and e <= cutoff]


def _fmt(x):
    return f"{x:g}"


def band(value, edges, prefix):
    """The band of a value: <prefix><lo>-<hi> or <prefix><last>+."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        value = 0
    lo = 0
    for edge in edges:
        if value < edge:
            return f"{prefix}{_fmt(lo)}-{_fmt(edge)}"
        lo = edge
    return f"{prefix}{_fmt(lo)}+"


def passes(mean_q, length, min_qual, min_length):
    if mean_q is None or (isinstance(mean_q, float) and math.isnan(mean_q)):
        return False
    return mean_q >= min_qual and length >= min_length


def stratum(mean_q, length, min_qual, min_length):
    """The stratum of a read failing the filter (None for a passing read)."""
    if passes(mean_q, length, min_qual, min_length):
        return None
    return band(mean_q, _edges(QUAL_EDGE, min_qual), "q") + "_" + band(length, _edges(LENGTH_EDGE, min_length), "len")


def strata(min_qual, min_length):
    """Every stratum name, in order (quality band, then length band)."""
    q_edges, l_edges = _edges(QUAL_EDGE, min_qual), _edges(LENGTH_EDGE, min_length)
    q_bands = [band(v, q_edges, "q") for v in [0] + q_edges]
    l_bands = [band(v, l_edges, "len") for v in [0] + l_edges]
    passing = (q_bands[-1], l_bands[-1])
    return [f"{q}_{l}" for q in q_bands for l in l_bands if (q, l) != passing]


def sample_key(seed, sample, read_id):
    return hashlib.sha1(f"{seed}\t{sample}\t{read_id}".encode()).hexdigest()


def stratified_sample(ids_by_stratum, n, seed, sample):
    """{stratum: set of ids}: the n ids of each stratum with the lowest seeded hash (all of them if there are fewer)."""
    out = {}
    for name, ids in ids_by_stratum.items():
        out[name] = set(sorted(ids, key=lambda i: sample_key(seed, sample, i))[:n]) if n > 0 else set()
    return out
