#!/usr/bin/env python3
"""Which microbial reference a released human read hit (paper Fig. 3d).

For every read a method kept (released as microbial) that passes the filter and is confirmed human (strong human; or
any possible-human category with --categories), take its best non-human BLAST hit: nonhuman_acc, nonhuman_name,
nonhuman_taxid. For a read with both a human and a non-human alignment (map_state "both") this is also the BLAST hit,
not the minimap2 contig: BLAST is the source for this panel (Charon does not report which reference is behind a
call; user, 2026-12-10). A read with no non-human hit is counted as "no_nonhuman_hit". This tests how much of the
residue is explained by human sequence left in microbial reference assemblies.

Outputs, in --results:
  leak_microbial_refs.tsv         per sample group (all, and --sample_groups / --first_group_size), method (each, and
                                  "any" = one row per read whichever methods kept it), category set and level
                                  (accession, name, taxid): reads per reference, samples it occurs in, its share of the
                                  category's reads, and how many of those reads every method leaked
  leak_microbial_refs_reads.tsv.gz  the reads: sample, read_id, the methods that leaked it, category, map_state, the best
                                  human and non-human hits and their bitscores

  analysis/leak_references.py --outdir out_hprc --first_group_size 10 --results results/leak_references
"""
import argparse
import os

import numpy as np
import pandas as pd

import five_categories as fc
import paper_common as pc

CATEGORY_SETS = {"confirmed_human": ["strong_human"], "possible_human": fc.LEAK_CATEGORIES}
LEVELS = {"accession": "nonhuman_acc", "name": "nonhuman_name", "taxid": "nonhuman_taxid"}
NO_HIT = "no_nonhuman_hit"


def leaked_with_refs(sample, tables, category_sets=CATEGORY_SETS):
    """One row per (read, method) for kept, passing reads in any of the category sets, with the BLAST hits."""
    wanted = set().union(*category_sets.values())
    frames = []
    for method, df in tables.items():
        if df is None:
            continue
        d = df[df["passes_filter"] & df["category"].isin(wanted)]
        if d.empty:
            continue
        f = pd.DataFrame({"sample": sample, "method": method, "read_id": d[fc.COLUMNS["read_id"]].values,
                          "category": d["category"].values, "map_state": d["map_state"].values,
                          "human_bitscore": fc.num(d, "human_bitscore").values, "human_hit": fc.text(d, "human_hit").values,
                          "nonhuman_bitscore": fc.num(d, "nonhuman_bitscore").values})
        nohit = np.isnan(f["nonhuman_bitscore"].to_numpy(dtype=float))
        for level, name in LEVELS.items():
            v = fc.text(d, name).replace({"nan": "", "None": ""}).values
            v = np.where(nohit, NO_HIT, np.where(v == "", "unknown", v))
            f[name] = v
        frames.append(f)
    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames, ignore_index=True)
    methods = [m for m, t in tables.items() if t is not None]
    by_read = out.groupby(["sample", "read_id"])["method"].agg(lambda s: "+".join(sorted(set(s))))
    out["leaked_by"] = [by_read[(s, r)] for s, r in zip(out["sample"], out["read_id"])]
    out["n_methods_leaked"] = out["leaked_by"].str.count(r"\+") + 1
    out["leaked_by_all"] = out["n_methods_leaked"] == len(methods)
    return out


def reference_counts(reads, groups, category_sets=CATEGORY_SETS):
    rows = []
    if reads.empty:
        return pd.DataFrame(rows)
    for gname, g in pc.group_views(reads, groups):
        methods = [(m, h) for m, h in g.groupby("method", sort=False)]
        methods.append(("any", g.drop_duplicates(["sample", "read_id"])))
        for method, h in methods:
            for set_name, cats in category_sets.items():
                c = h[h["category"].isin(cats)]
                total = len(c)
                if not total:
                    continue
                for level, col in LEVELS.items():
                    for ref, r in c.groupby(col, sort=False):
                        rows.append({"group": gname, "method": method, "category_set": set_name, "level": level,
                                     "reference": ref, "n_reads": len(r), "n_samples": r["sample"].nunique(),
                                     "fraction": len(r) / total, "n_category_reads": total,
                                     "n_leaked_by_all_methods": int(r["leaked_by_all"].sum())})
    out = pd.DataFrame(rows)
    return out.sort_values(["group", "method", "category_set", "level", "n_reads"],
                           ascending=[True, True, True, True, False], kind="stable")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--samples", nargs="+")
    ap.add_argument("--methods", nargs="+", default=fc.METHODS)
    ap.add_argument("--results", default="results/leak_references")
    pc.add_group_args(ap)
    pc.add_category_args(ap)
    args = ap.parse_args(argv)
    results = pc.ensure_dir(args.results)
    params = pc.category_params(args)
    samples = args.samples or pc.discover_samples(args.outdir)
    groups = pc.load_groups(args, samples)
    frames = []
    for sample in samples:
        tables = {m: pc.categorised_kept(args.outdir, sample, m, params) for m in args.methods}
        f = leaked_with_refs(sample, tables)
        if len(f):
            frames.append(f)
    reads = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    reference_counts(reads, groups).to_csv(os.path.join(results, "leak_microbial_refs.tsv"), sep="\t", index=False)
    reads.to_csv(os.path.join(results, "leak_microbial_refs_reads.tsv.gz"), sep="\t", index=False)
    print(f"wrote {results}")


if __name__ == "__main__":
    main()
