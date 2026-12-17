#!/usr/bin/env python3
"""Score each method on the Hall ONT datasets against truth, unfiltered and at the paper's filter.

Result 5's numbers. Truth is read2truth for the artificial (real sequencing) set and the Badread
headers for the simulated one, so nothing here depends on BLAST: these are the scores the
`blast_complete` flags do not touch.

Reported at Q7/140 and Q10/140 as well as unfiltered, because the filter is what the rest of the
paper compares at, and it changes the conclusion: Charon's unfiltered human leaks on the artificial
set are all below Q10, so at the paper's filter it leaks none.

Leak counts at a filter are absolute, not percentages. The percentage needs the quality of every
*non-released* human read too, which the run directory does not keep (no per-read .out), and a
denominator quietly taken from the unfiltered set would understate every rate.
"""
import argparse, os
import pandas as pd, numpy as np

METHODS = ["charon", "charon_host_only", "deacon", "deacon_sensitive", "nohuman"]
N = lambda d, c: pd.to_numeric(d[c], errors="coerce")


def truth_read2truth(path, human_label="human"):
    t = pd.read_csv(path, sep="\t", header=None, names=["read_id", "label"], dtype=str)
    return set(t[t.label == human_label].read_id), set(t.read_id)


def truth_badread(path, human_prefixes):
    """Badread headers: each read carries the accession it was simulated from."""
    human, allr = set(), set()
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 2:
                continue
            rid = p[0][1:] if p[0].startswith("@") else p[0]
            allr.add(rid)
            if p[1].split(",")[0].startswith(human_prefixes):
                human.add(rid)
    return human, allr


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--rundir", required=True, help="e.g. evaluation/hall_v120")
    p.add_argument("--artificial_truth", help="read2truth tsv (curated, if there is one)")
    p.add_argument("--simulated_truth", help="metagenome.headers")
    p.add_argument("--methods", nargs="+", default=METHODS)
    p.add_argument("--filters", nargs="+", type=float, default=[7.0, 10.0],
                   help="minimum mean quality values to report alongside the unfiltered score")
    p.add_argument("--min_length", type=int, default=140)
    p.add_argument("--human_prefixes", nargs="+", default=["CM", "JAHRJT"])
    p.add_argument("--table")
    a = p.parse_args()

    jobs = []
    if a.artificial_truth:
        jobs.append(("artificial_ont", truth_read2truth(a.artificial_truth), "read2truth"))
    if a.simulated_truth:
        jobs.append(("simulated_ont", truth_badread(a.simulated_truth, tuple(a.human_prefixes)),
                     "Badread headers"))

    rows = []
    for ds, (human, allr), label in jobs:
        nh, nm = len(human), len(allr) - len(human)
        print(f"\n=== {ds} ({label}): {nh:,} human, {nm:,} non-human ===")
        head = f"  {'method':<20}{'released':>11}{'human':>8}{'% human':>10}{'microbial':>12}{'% micro':>10}"
        print(head)
        for m in a.methods:
            f = os.path.join(a.rundir, ds, f"{ds}_{m}_leaks.csv.gz")
            if not os.path.exists(f):
                print(f"  {m:<20} (no output)")
                continue
            k = pd.read_csv(f, compression="gzip", low_memory=False)
            k["read_id"] = k.read_id.astype(str)
            q, ln = N(k, "read_mean_q"), N(k, "read_length")
            for minq in [None] + list(a.filters):
                sub = k if minq is None else k[(q >= minq) & (ln >= a.min_length)]
                hl = int(sub.read_id.isin(human).sum())
                mk = len(sub) - hl
                tag = "unfiltered" if minq is None else f"Q{minq:g}/{a.min_length}"
                rows.append(dict(dataset=ds, method=m, filter=tag, released=len(sub),
                                 human_leaked=hl, microbial_kept=mk,
                                 human_leaked_pct=hl / nh * 100 if minq is None else np.nan,
                                 microbial_kept_pct=mk / nm * 100 if minq is None else np.nan))
                if minq is None:
                    print(f"  {m:<20}{len(sub):>11,}{hl:>8,}{hl/nh*100:>9.3f}%{mk:>12,}{mk/nm*100:>9.3f}%")
                else:
                    print(f"  {'   ' + tag:<20}{len(sub):>11,}{hl:>8,}{'':>10}{mk:>12,}")
    T = pd.DataFrame(rows)
    if a.table:
        T.to_csv(a.table, sep="\t", index=False)
        print(f"\nwrote {a.table}  ({len(T)} rows)")


if __name__ == "__main__":
    main()
