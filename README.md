# Bristol Bacteria Meat Mystery

A reproducible bioinformatics pipeline that analyses 100 bacterial DNA sequences isolated from meat at eight Bristol fast-food outlets during a simulated food-poisoning outbreak. It identifies the sequence groups present, the protein they encode, the bacterial taxa they represent, and which outlets are implicated.

**Main finding:** the sequences form five groups, all encoding RNA polymerase subunit β (RpoB). Only one group, *Staphylococcus aureus*, is a recognised food-poisoning agent, and it was found only at **outlets 1 and 2**.

| Group | Isolates | Identity (closest species) | Tree support | Outlets |
|---|---|---|---|---|
| 1 | 22 | *Micrococcus luteus* | 100% | 1–6, 8 |
| 2 | 22 | *Lactiplantibacillus plantarum* group (not resolved from *L. argentoratensis*) | 65% (100% for genus) | 1–8 |
| 3 | 22 | *Brachybacterium alimentarium* | 100% | 1–8 |
| 4 | 17 | *Bifidobacterium longum* | 100% | 2, 4–8 |
| 5 | 17 | *Staphylococcus aureus* | 96% (100% with *S. argenteus*) | **1–2 only** |

---

## Contents

1. [Repository structure](#repository-structure)
2. [Software and dependencies](#software-and-dependencies)
3. [How to reproduce the analysis](#how-to-reproduce-the-analysis)
4. [Manual steps (summary)](#manual-steps-summary)
5. [Key parameters](#key-parameters)
6. [Checking your results](#checking-your-results)
7. [Reflection on tools and approach](#reflection-on-tools-and-approach)
8. [Limitations and what I would do next](#limitations-and-what-i-would-do-next)

---

## Repository structure

```
data/
  sequences_by_outlet/outlet_01 … outlet_08/   raw input FASTA files (one per isolate, provided by the course)
  sequences_by_outlet/all_sequences.fasta      combined sequences with outlet in each header (Step 1)
  all_sequences_aligned.fasta                  DNA alignment (Clustal Omega, manual, Step 2)
  sequence_groups.csv                          outlet and group for each sequence (Step 3)
  representatives.fasta                        one representative DNA sequence per group (Step 4)
  proteins.fasta                               predicted proteins, longest ORFs (Step 5)
  tree_input.fasta                             5 proteins + 20 references + outgroup (Step 7)
  tree_input_aligned.fasta                     protein alignment (Clustal Omega, manual, Step 8)
scripts/
  01_combine_sequences.sh                      combine FASTA files, add outlet to headers
  02_clustering.Rmd                            JC69/TN93 distances, PCoA, k-means, silhouette, Figures 1–3
  03_representatives.Rmd                       select the medoid of each group
  04_orfs.py                                   six-frame ORF prediction and translation
  05_combine_for_alignment.sh                  combine proteins, references and outgroup; tidy headers
  06_tree.Rmd                                  model comparison, ML tree, bootstrap, Figure 4
  *.html                                       knitted output of each R Markdown file
results/
  groupN_blastp_nr.csv                         BLASTp hit tables, 5,000 hits per group
  groupN_refs.fasta                            the four selected references per group
  outgroup.fasta                               E. coli K-12 RpoB (NP_418414.1)
  blastp_reference_table.xlsx                  every reference with accession, identity, rank and reason
figures/
  fig1_pcoa_by_outlet.png                      Figure 1: PCoA axes 1–2 by outlet
  fig2_pcoa_by_group.png                       Figure 2: PCoA axes 1–2 by group
  figS1_pcoa_axes3_4_by_group.png              Figure 3: PCoA axes 3–4 by group
  fig3_rpoB_tree.png                           Figure 4: rooted ML tree
manual_steps.md                                full record of every manual (web-based) step
```

---

## Software and dependencies

| Software | Version | Used for |
|---|---|---|
| Bash (Git Bash on Windows): `cat`, `sed`, `grep` | – | Steps 1 and 7 |
| R (RStudio) | 4.6.1 | Steps 3, 4 and 9 |
| ape | 5.8.1 | distances, NJ tree, plotting |
| phangorn | 2.12.1 | ML tree, model comparison, bootstrap |
| cluster | 2.1.8.2 | silhouette widths