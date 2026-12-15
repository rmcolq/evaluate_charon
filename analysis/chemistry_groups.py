"""Chemistry group of each HPRC nanopore sample, from the manifest's filename field.

R10.4.1 runs (all basecalled with dorado 0.6.0) are "R10"; R9.4.1 runs (guppy 6) are "R9 <year>", the year
taken from the run date that starts the filename (mm_dd_yy). The R9 years matter: the 2021 libraries keep
reads under 300 bp, the 2022 ones do not, and the R9 data were deposited filtered at Q10 while R10 was not.
Never infer the group from observed read quality: that is circular.
"""
import csv
import re


def chemistry_groups(manifest):
    """{sample_id: group} for every sample whose filename names its chemistry."""
    groups = {}
    with open(manifest, newline="") as f:
        for row in csv.DictReader(f):
            name = row["filename"].rsplit("/", 1)[-1]
            if "R104" in name:
                groups[row["sample_id"]] = "R10"
            elif "R941" in name:
                m = re.match(r"(\d{1,2})_(\d{1,2})_(\d{2})_", name)
                groups[row["sample_id"]] = f"R9 20{m.group(3)}" if m else "R9"
    return groups


def ordered(groups, samples):
    """{group: [samples]} for the given samples, R10 first, then R9 by year."""
    out = {}
    for s in samples:
        if s in groups:
            out.setdefault(groups[s], []).append(s)
    return dict(sorted(out.items(), key=lambda kv: (kv[0] != "R10", kv[0])))
