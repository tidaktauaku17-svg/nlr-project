# Evolution of the NLR disease-resistance gene family in Solanaceae

A computational comparison of NLR (NB-ARC-containing) genes across five Solanaceae species, using only public data (NCBI RefSeq). No wet lab work.

**Question:** How has the NLR gene family expanded or contracted across tomato, potato, pepper, a wild tomato relative and a wild tobacco, and which subfamilies drive the differences?

## Species and data

| Species | Common name | Assembly | Level |
|---|---|---|---|
| *Solanum lycopersicum* | tomato | GCF_036512215.1 | Chromosome |
| *Solanum tuberosum* | potato | GCF_000226075.1 (SolTub_3.0) | Scaffold |
| *Capsicum annuum* | pepper | GCF_002878395.1 (UCD10Xv1.1) | Chromosome |
| *Solanum pennellii* | wild tomato | GCF_001406875.1 (SPENNV200) | Chromosome |
| *Nicotiana attenuata* | wild tobacco | GCF_001879085.1 (NIATTr2) | Chromosome |

Full details and download dates are in `species_table.tsv`. *N. benthamiana* was replaced by *N. attenuata* because the available *N. benthamiana* assembly has no NCBI protein annotation.

## Methods

1. **Retrieval:** proteomes and GFF3 annotations from NCBI Datasets; one protein per gene (longest isoform), `workflow/longest_isoform.py`.
2. **Identification:** HMMER `hmmsearch` with the Pfam NB-ARC model (PF00931), E-value 1e-5, same cutoff for all species.
3. **Classification:** TIR (PF01582) and Rx_N (PF18052) models at E-value 1e-3, and RPW8 (PF05659) at 1e-5 (a looser 1e-3 cutoff gave 5 to 17 RNL calls per species, mostly weak hits). Priority: TNL (TIR) > RNL (RPW8) > CNL (Rx_N) > Other (NB-ARC only).
4. **Phylogeny:** NB-ARC regions extracted, aligned with MAFFT, trimmed with trimAl, tree built with FastTree (LG, gamma), displayed in iTOL.
5. **Orthogroups:** OrthoFinder on the whole proteomes; NLRs counted per orthogroup (`workflow/count_nlr_orthogroups.py`).
6. **Clusters:** NLRs on the same sequence with neighbours at most 200 kb apart form a cluster; one rule for all species (`workflow/clusters.py`).

## Results

NB-ARC proteins per species and class:

| Species | TNL | CNL | RNL | Other | Total | Clusters | % in clusters |
|---|---|---|---|---|---|---|---|
| Tomato | 25 | 90 | 3 | 59 | 177 | 33 | 62.1 |
| Potato | 58 | 149 | 5 | 118 | 330 | 69 | 72.4 |
| Pepper | 38 | 171 | 3 | 185 | 397 | 56 | 49.4 |
| *S. pennellii* | 21 | 68 | 2 | 49 | 140 | 25 | 53.6 |
| *N. attenuata* | 24 | 51 | 3 | 58 | 136 | 18 | 32.4 |

![NLR counts](figures/nlr_counts_by_class.png)

- CNLs outnumber TNLs in every species.
- A few large orthogroups carry much of the variation. For example, two pepper-biased orthogroups contain 54 and 48 pepper NLRs against 2 to 9 in the other species, and a TNL orthogroup is largest in potato.
- Potato has the highest clustering (72%) and the largest cluster (15 NLRs).

![Top orthogroups](figures/orthogroup_heatmap.png)

![NB-ARC tree](figures/nbarc_tree.png)

## Limitations

- **Annotation quality.** NLRs are often poorly annotated. Counts depend on each genome's annotation, and fragmented or split gene models can inflate counts. These results are first-pass candidates, not final NLR catalogues, and have not yet been compared with NLR-Annotator or published surveys.
- **Genome quality differs.** Potato is a scaffold-level, older assembly (SolTub_3.0), so its cluster numbers may be underestimated and its gene counts affected by fragmentation.
- **RNL calls rest on a short domain model.** RPW8 hits are called at E-value 1e-5; a looser 1e-3 cutoff gave 5 to 17 RNLs per species, many in CNL-dominated orthogroups, so it was tightened. Two to five RNLs per species is in line with the small RNL families reported for Solanaceae, but the calls were not independently validated.
- **"Other" is large (33 to 47%).** It contains NB-ARC proteins without a detected N-terminal domain: missed CNLs, fragments or pseudogenes. It is not a distinct biological class.
- **Pseudogenes and tandem duplicates** are not filtered and may inflate counts.
- **Orthogroups are coarse.** Divergent NLRs are merged into large groups.
- **The tree is a fast approximation.** FastTree support values are SH-like, not bootstraps.
- **The 200 kb cluster rule is a convention.** Sensitivity to other values was not tested.

## Reproduce

```bash
git clone https://github.com/tidaktauaku17-svg/nlr-project.git
cd nlr-project
conda env create -f environment.yml   # or recreate the environment from the commands in PROJECT_NOTES.md
conda activate nlr
workflow/fetch_species.sh "Solanum lycopersicum" tomato   # repeat for each species
workflow/classify.sh
python3 workflow/extract_nbarc.py
python3 workflow/clusters.py
python3 workflow/count_nlr_orthogroups.py results/orthofinder/Results_Nov30/Orthogroups
python3 workflow/make_figures.py
```

Large data files are not in the repository; they are regenerated from the accessions in `species_table.tsv`.

## Tools

HMMER, MAFFT, trimAl, FastTree, OrthoFinder (Emms et al. 2026, Nature Methods 23:1327-1333), NCBI Datasets, seqkit, iTOL.

## Comparison with published surveys

Published Solanaceae NLR counts vary with genome version and method. Seo et al. (2016, Front. Plant Sci. 7:1205, doi:10.3389/fpls.2016.01205) reported 267 (tomato), 443 (potato) and 755 (pepper) intact NLR-encoding genes; Qian et al. (2017, G3) reported 255, 447 and 306 NBS-encoding genes for the same species; a tomato-specific study (PMC9760929) reported 321 tomato NLRs. This pipeline found 177, 330 and 397 NB-ARC proteins. Pepper falls within the published range, while tomato and potato are below all published values. The species ranking differs between studies, so it is not used as a check.

Qualitative patterns agree with the literature: CNLs outnumber TNLs in all three species, RNLs are few, and NLRs are frequently found in clusters. The undercount in tomato and potato is probably due in part to the method: this pipeline screens only proteins annotated in NCBI RefSeq, whereas published studies also searched genome sequence for NB-encoding regions, and the studies apply different filters for intact versus partial genes. Counts here should be read as lower-bound estimates of the annotated repertoire and compared across species only because one method was applied to all.
