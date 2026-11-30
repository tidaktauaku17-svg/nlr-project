#!/usr/bin/env python3
"""Find NLR clusters: NLR genes on the same sequence, neighbours <= GAP bp apart.
Uses the NCBI GFF of each species. Same rule for all species."""
import glob, collections
from urllib.parse import unquote

GAP = 200_000
species = ["tomato", "potato", "pepper", "pennellii", "attenuata"]

import os
os.makedirs("results/clusters", exist_ok=True)
summary = ["species\tNLRs_mapped\tNLRs_unmapped\tclusters\tNLRs_in_clusters\tsingletons\tlargest_cluster\tpct_clustered"]

for sp in species:
    classes = dict(l.split() for l in open(f"results/classes/{sp}.classes.tsv"))
    gff = glob.glob(f"data/raw/{sp}/ncbi_dataset/data/*/genomic.gff")[0]

    loc = {}  # protein -> [seqid, start, end]
    for line in open(gff):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        attrs = dict(a.split("=", 1) for a in f[8].split(";") if "=" in a)
        pid = unquote(attrs.get("protein_id", ""))
        if pid in classes:
            s, e = int(f[3]), int(f[4])
            if pid in loc:
                loc[pid][1] = min(loc[pid][1], s)
                loc[pid][2] = max(loc[pid][2], e)
            else:
                loc[pid] = [f[0], s, e]

    by_seq = collections.defaultdict(list)
    for pid, (seq, s, e) in loc.items():
        by_seq[seq].append((s, e, pid))

    clusters = []  # list of lists of proteins
    for seq, genes in by_seq.items():
        genes.sort()
        cur, cur_end = [genes[0][2]], genes[0][1]
        for s, e, pid in genes[1:]:
            if s - cur_end <= GAP:
                cur.append(pid)
                cur_end = max(cur_end, e)
            else:
                clusters.append(cur)
                cur, cur_end = [pid], e
        clusters.append(cur)

    member = {}
    n_clusters = 0
    for c in clusters:
        if len(c) >= 2:
            n_clusters += 1
            for pid in c:
                member[pid] = f"{sp}_C{n_clusters}"
    in_cl = len(member)
    mapped = len(loc)
    largest = max((len(c) for c in clusters), default=0)

    with open(f"results/clusters/{sp}.tsv", "w") as o:
        o.write("protein\tclass\tseqid\tstart\tend\tcluster\n")
        for pid, (seq, s, e) in sorted(loc.items(), key=lambda x: (x[1][0], x[1][1])):
            o.write(f"{pid}\t{classes[pid]}\t{seq}\t{s}\t{e}\t{member.get(pid, '-')}\n")

    pct = 100 * in_cl / mapped if mapped else 0
    summary.append(f"{sp}\t{mapped}\t{len(classes)-mapped}\t{n_clusters}\t{in_cl}\t{mapped-in_cl}\t{largest}\t{pct:.1f}")

open("results/nlr_clusters.tsv", "w").write("\n".join(summary) + "\n")
print("\n".join(summary))
