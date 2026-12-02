#!/usr/bin/env python3
"""Count NLRs per orthogroup per species from OrthoFinder results."""
import csv, glob, collections

species = ["tomato", "potato", "pepper", "pennellii", "attenuata"]
tsv = sorted(glob.glob("results/orthofinder_og2/Results_*/Orthogroups/Orthogroups.tsv"))[-1]
print("using", tsv)

cls = {}
for sp in species:
    for line in open(f"results/classes/{sp}.classes.tsv"):
        p, c = line.split()
        cls[(sp, p)] = c

rows = []
with open(tsv) as f:
    rd = csv.reader(f, delimiter="\t")
    header = next(rd)
    col = {h.split(".")[0]: i for i, h in enumerate(header) if i > 0}
    for r in rd:
        counts = {}
        classes = collections.Counter()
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

print(f"{len(rows)} orthogroups contain at least one NLR")
print("total NLRs placed in orthogroups:", sum(r[2] for r in rows))
print("top 15 by NLR count:")
for og, c, t, cl in rows[:15]:
    print(og, dict(c), t, dict(cl))
