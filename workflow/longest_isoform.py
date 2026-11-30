#!/usr/bin/env python3
"""Keep the longest protein per gene, using an NCBI GFF3 to map protein -> gene.
Usage: longest_isoform.py proteins.faa annotation.gff out.faa
"""
import sys, re
from urllib.parse import unquote

faa, gff, out = sys.argv[1:4]

prot2gene = {}
for line in open(gff):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "CDS":
        continue
    attrs = dict(a.split("=", 1) for a in f[8].split(";") if "=" in a)
    pid = attrs.get("protein_id")
    if not pid:
        continue
    m = re.search(r"GeneID:(\d+)", unquote(attrs.get("Dbxref", "")))
    gene = m.group(1) if m else attrs.get("gene") or attrs.get("Parent")
    prot2gene[pid] = gene

seqs = {}
header = None
for line in open(faa):
    line = line.rstrip("\n")
    if line.startswith(">"):
        header = line
        seqs[header] = []
    else:
        seqs[header].append(line)

best = {}
no_gene = 0
for h, parts in seqs.items():
    pid = h[1:].split()[0]
    gene = prot2gene.get(pid)
    if gene is None:
        no_gene += 1
        gene = pid
    length = sum(len(p) for p in parts)
    if gene not in best or length > best[gene][0]:
        best[gene] = (length, h)

with open(out, "w") as o:
    for length, h in best.values():
        o.write(h + "\n")
        s = "".join(seqs[h])
        for i in range(0, len(s), 60):
            o.write(s[i:i+60] + "\n")

print(f"proteins in: {len(seqs)}", file=sys.stderr)
print(f"genes out:   {len(best)}", file=sys.stderr)
print(f"unmapped proteins kept as-is: {no_gene}", file=sys.stderr)
