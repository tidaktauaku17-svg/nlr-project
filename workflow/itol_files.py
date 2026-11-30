#!/usr/bin/env python3
"""Make iTOL colour-strip files from tip names like tomato_XP_123.1_CNL."""
import re
tree = open("results/nbarc_fast.nwk").read()
tips = sorted(set(re.findall(r"[(,]([^(),:;]+)(?=[:),])", tree)))
tips = [t for t in tips if re.match(r"(tomato|potato|pepper|pennellii|attenuata)_", t)]

def strip(path, label, color_of, legend):
    with open(path, "w") as o:
        o.write("DATASET_COLORSTRIP\nSEPARATOR TAB\n")
        o.write(f"DATASET_LABEL\t{label}\nCOLOR\t#000000\n")
        o.write("LEGEND_TITLE\t%s\n" % label)
        o.write("LEGEND_SHAPES\t" + "\t".join("1" for _ in legend) + "\n")
        o.write("LEGEND_COLORS\t" + "\t".join(legend.values()) + "\n")
        o.write("LEGEND_LABELS\t" + "\t".join(legend.keys()) + "\n")
        o.write("DATA\n")
        for t in tips:
            k = color_of(t)
            o.write(f"{t}\t{legend[k]}\t{k}\n")

cls = {"TNL": "#e41a1c", "CNL": "#377eb8", "RNL": "#4daf4a", "Other": "#999999"}
spc = {"tomato": "#e6ab02", "potato": "#a6761d", "pepper": "#d95f02",
       "pennellii": "#7570b3", "attenuata": "#1b9e77"}
strip("results/itol_class.txt", "NLR class", lambda t: t.rsplit("_", 1)[1], cls)
strip("results/itol_species.txt", "Species", lambda t: t.split("_", 1)[0], spc)
print(len(tips), "tips written")
