#!/usr/bin/env python3
"""Count NLRs per orthogroup per species from an OrthoFinder Orthogroups folder.
Usage: count_nlr_orthogroups.py results/orthofinder/Results_Nov30/Orthogroups"""
import csv, sys, collections

species = ["tomato", "potato", "pepper", "pennellii", "attenuata"]
folder = sys.argv[1].rstrip("/")
files = [f"{folder}/MCL_Orthogroups.tsv", f"{folder}/MCL_Orthogroups_UnassignedGenes.tsv"]

cls = {}
for sp in species:
    for line in open(f"results/classes/{sp}.classes.tsv"):
        p, c = line.split()
        cls[(sp, p)] = c

rows = []
for tsv in files:
    with open(tsv) as f:
        rd = csv.reader(f, delimiter="\t")
        header = next(rd)
        col = {h.split(".")[0]: i for i, h in enumerate(header) if i > 0}
        for r in rd:
            counts, classes = {}, collections.Counter()
            for sp in species:
                cell = r[col[sp]] if col[sp] < len(r) else ""
                prots = [x.strip() for x in cell.split(",") if x.strip()]
                nlr = [p for p in prots if (sp, p) in cls]
                counts[sp] = len(nlr)
                classes.update(cls[(sp, p)] for p in nlr)
            total = sum(counts.values())
            if total:
                rows.append((r[0], counts, total, classes))

rows.sort(key=lambda x: -x[2])
with open("results/nlr_orthogroups.tsv", "w") as o:
    o.write("orthogroup\t" + "\t".join(species) + "\ttotal\tclasses\n")
    for og, c, t, cl in rows:
        o.write(og + "\t" + "\t".join(str(c[s]) for s in species) + f"\t{t}\t"
                + ",".join(f"{k}:{v}" for k, v in cl.most_common()) + "\n")

print("folder:", folder)
print(f"{len(rows)} orthogroups/singletons contain at least one NLR")
print("total NLRs placed:", sum(r[2] for r in rows), "(expected about 1180)")
print("top 15 by NLR count:")
for og, c, t, cl in rows[:15]:
    print(og, dict(c), t, dict(cl))
