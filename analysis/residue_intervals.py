#!/usr/bin/env python3
"""Regions the released residue covers, for the variant fetch behind Figure 4's counted-sites axis.

Writes intervals.tsv (one row per released read, with sample and method) and regions.bed (those
intervals merged, for one bcftools query per contig). The mitochondrion is left out: panel a
carries it, and it is one non-recombining haplotype rather than independent sites.
"""
import argparse, os, sys
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_common as pc, pandas as pd, numpy as np
from chemistry_groups import chemistry_groups, ordered
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--outdir', required=True); ap.add_argument('--out', required=True)
ap.add_argument('--manifest', default=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','manifests','human_nanopore.csv'))
ap.add_argument('--min_q', type=float, default=10.0); ap.add_argument('--min_length', type=int, default=140)
ap.add_argument('--methods', nargs='+', default=['charon','deacon','nohuman'])
ap.add_argument('--shrink_to_aligned', action='store_true',
                help="shrink each interval to its aligned length, centred. Off by default: the "
                     "reference span is the looser of the two, and for a privacy claim the loose "
                     "direction is the safe one. Measured on this run the two differ by at most "
                     "2%% of loci (charon 0.0%%, deacon -1.0%%, nohuman -1.8%%), because these "
                     "alignments carry no large deletions: span/aligned bases is 1.01 at the "
                     "median and 1.29 at the worst of 10,799 reads, with none above 2x.")
A=ap.parse_args(); B=A.outdir; OUT=A.out
os.makedirs(OUT, exist_ok=True)
PH=['strong_human','weak_human','cannot_exclude']
N=lambda d,c: pd.to_numeric(d[c],errors='coerce')
g=chemistry_groups(A.manifest)
ss=[s for s in pc.discover_samples(B) if s!='ont' and s in g]
rows=[]
for s in ss:
    for m in A.methods:
        k=pc.categorised_kept(B,s,m)
        if k is None: continue
        k=k[(pc.snum(k,'read_mean_q')>=A.min_q)&(pc.snum(k,'read_length')>=A.min_length)]
        k=k[k.category.isin(PH)]
        k=k[~k.ref_name.astype(str).str.contains('chrM|MT',na=False,regex=True)]
        k=k.dropna(subset=['ref_name','ref_start','ref_end'])
        ab_col = N(k,'human_aligned_bases') if 'human_aligned_bases' in k.columns else None
        for i,(c,a,b) in enumerate(zip(k.ref_name.astype(str), N(k,'ref_start'), N(k,'ref_end'))):
            if np.isnan(a) or np.isnan(b) or b<=a: continue
            if A.shrink_to_aligned and ab_col is not None:
                ab = ab_col.iloc[i]
                if not np.isnan(ab) and 0 < ab < (b-a):
                    mid = (a+b)/2; a, b = mid-ab/2, mid+ab/2
            rows.append((c,int(a),int(b),s,m,g[s]))
d=pd.DataFrame(rows, columns=['chrom','start','end','sample','method','group'])
d.to_csv(os.path.join(OUT,'intervals.tsv'), sep='\t', index=False)
# merged regions for querying
merged=[]
for c,sub in d.groupby('chrom'):
    iv=sorted(zip(sub.start,sub.end))
    cs,ce=iv[0]
    for a,b in iv[1:]:
        if a<=ce: ce=max(ce,b)
        else: merged.append((c,cs,ce)); cs,ce=a,b
    merged.append((c,cs,ce))
M=pd.DataFrame(merged, columns=['chrom','start','end'])
M.to_csv(os.path.join(OUT,'regions.bed'), sep='\t', index=False, header=False)
bp=int((M.end-M.start).sum())
print(f'{len(d):,} intervals from {d["sample"].nunique()} samples x {d.method.nunique()} methods')
print(f'{len(M):,} merged regions, {bp:,} bp, {M.chrom.nunique()} contigs')
print(M.chrom.value_counts().head(8).to_string())
