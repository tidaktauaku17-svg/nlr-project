#!/usr/bin/env python3
"""Cut the best NB-ARC domain out of each hit and write one combined FASTA.
Names: species_proteinID_class. Domains shorter than MIN_LEN are dropped."""
import sys
MIN_LEN = 120
species = ["tomato", "potato", "pepper", "pennellii", "attenuata"]

out = open("results/nbarc_all.fa", "w")
kept = dropped = 0
for sp in species:
    classes = dict(l.split() for l in open(f"results/classes/{sp}.classes.tsv"))
    best = {}  # protein -> (ievalue, start, end)
    for line in open(f"results/nbarc/{sp}.nbarc.domtbl"):
        if line.startswith("#"):
            continue
        f = line.split()
        p, ie, s, e = f[0], float(f[12]), int(f[17]), int(f[18])  # ali from/to
        if p not in best:
            best[p] = (ie, s, e)
        else:
            ie0, s0, e0 = best[p]
            if max(e, e0) - min(s, s0) + 1 <= 400:  # merge fragments of one NB-ARC
                best[p] = (min(ie, ie0), min(s, s0), max(e, e0))
            elif ie < ie0:
                best[p] = (ie, s, e)
    seqs, name = {}, None
    for line in open(f"results/nbarc/{sp}.nbarc.faa"):
        line = line.rstrip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line)
    for p, (ie, s, e) in best.items():
        if e - s + 1 < MIN_LEN:
            dropped += 1
            continue
        seq = "".join(seqs[p])[s-1:e]
        out.write(f">{sp}_{p}_{classes[p]}\n{seq}\n")
        kept += 1
out.close()
print(f"kept {kept}, dropped {dropped} (shorter than {MIN_LEN} aa)")
