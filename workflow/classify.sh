#!/usr/bin/env bash
set -euo pipefail
mkdir -p results/classes
printf "species\tTNL\tCNL\tRNL\tOther\tTotal\n" > results/nlr_counts.tsv
for sp in tomato potato pepper pennellii attenuata; do
  seqkit grep -f results/nbarc/$sp.nbarc.ids data/proteomes/$sp.longest.faa > results/nbarc/$sp.nbarc.faa
  # name:Pfam:E-value (RPW8 is stricter because its short model gave many weak hits)
  for d in TIR:PF01582:1e-3 RPW8:PF05659:1e-5 RxN:PF18052:1e-3; do
    IFS=: read name pf ev <<< "$d"
    hmmsearch --cpu 4 -E $ev --domtblout results/nbarc/$sp.$name.domtbl \
      data/hmm/$pf.hmm results/nbarc/$sp.nbarc.faa > /dev/null
  done
  python3 workflow/classify.py $sp >> results/nlr_counts.tsv
done
column -t -s $'\t' results/nlr_counts.tsv
