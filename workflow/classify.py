#!/usr/bin/env python3
"""Classify NB-ARC proteins of one species. Priority: TIR > RPW8 > Rx_N > Other.
Usage: classify.py species   (prints one TSV row of counts)"""
import sys
sp = sys.argv[1]
base = f"results/nbarc/{sp}"

def ids(path):
    s = set()
    for line in open(path):
        if not line.startswith("#"):
            s.add(line.split()[0])
    return s

nb = ids(f"{base}.nbarc.domtbl")
tir = ids(f"{base}.TIR.domtbl")
rpw8 = ids(f"{base}.RPW8.domtbl")
rxn = ids(f"{base}.RxN.domtbl")

counts = {"TNL": 0, "CNL": 0, "RNL": 0, "Other": 0}
with open(f"results/classes/{sp}.classes.tsv", "w") as out:
    for p in sorted(nb):
        if p in tir:
            c = "TNL"
        elif p in rpw8:
            c = "RNL"
        elif p in rxn:
            c = "CNL"
        else:
            c = "Other"
        counts[c] += 1
        out.write(f"{p}\t{c}\n")

total = sum(counts.values())
print(f"{sp}\t{counts['TNL']}\t{counts['CNL']}\t{counts['RNL']}\t{counts['Other']}\t{total}")
