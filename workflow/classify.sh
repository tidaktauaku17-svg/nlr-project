#!/usr/bin/env bash
set -euo pipefail
mkdir -p results/classes
printf "species\tTNL\tCNL\tRNL\tOther\tTotal\n" > results/nlr_counts.tsv
for sp in tomato potato pepper pennellii attenuata; do
  seqkit grep -f results/nbarc/$sp.nbarc.ids data/proteomes/$sp.longest.faa > results/nbarc/$sp.nbarc.faa
  for d in TIR:PF01582 RPW8:PF05659 RxN:PF18052; do
    name=${d%%:*}; pf=${d##*:}
    hmmsearch --cpu 4 -E 1e-3 --domtblout results/nbarc/$sp.$name.domtbl \
      data/hmm/$pf.hmm results/nbarc/$sp.nbarc.faa > /dev/null
  done
  python3 workflow/classify.py $sp >> results/nlr_counts.tsv
done
column -t -s $'\t' results/nlr_counts.tsv
