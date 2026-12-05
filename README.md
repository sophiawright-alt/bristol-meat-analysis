# Bristol Bacteria Meat Mystery

A reproducible bioinformatics pipeline that analyses 100 bacterial DNA sequences isolated from meat at eight Bristol fast-food outlets during a simulated food-poisoning outbreak. It identifies the sequence groups present, the protein they encode, the bacterial taxa they represent, and which outlets are implicated.

**Main finding:** the sequences form five groups, all encoding RNA polymerase subunit β (RpoB). Only one group, *Staphylococcus aureus*, is a recognised food-poisoning agent. It was found only at **outlets 1 and 2**, where it made up 17 of the 30 isolates.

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
  sequences_by_outlet/working/                 one file per outlet with outlet-prefixed headers (intermediate, Step 1)
  all_sequences_aligned.fasta                  DNA alignment (Clustal Omega, manual, Step 2)
  sequence_groups.csv                          outlet and group for each sequence (Step 3)
  representatives.fasta                        one representative DNA sequence per group (Step 4)
  proteins.fasta                               predicted proteins, longest ORFs (Step 5)
  tree_input_raw.fasta                         proteins + references + outgroup, original headers (Step 7)
  tree_input.fasta                             the same 26 sequences with tidied Genus_species_accession headers (Step 7)
  tree_input_aligned.fasta                     protein alignment (Clustal Omega, manual, Step 8)
scripts/
  01_combine_sequences.sh                      combine FASTA files, add outlet to headers
  02_clustering.Rmd                            JC69/TN93 distances, PCoA, k-means, silhouette, Figures 1–4
  03_representatives.Rmd                       select the medoid of each group
  04_orfs.py                                   six-frame ORF prediction and translation
  05_combine_for_alignment.sh                  combine proteins, references and outgroup; tidy headers
  06_tree.Rmd                                  model comparison, ML tree, bootstrap, Figure 5
results/
  groupN_blastp_nr.csv                         BLASTp hit tables, 5,000 hits per group
  groupN_refs.fasta                            the four selected references per group
  outgroup.fasta                               E. coli K-12 RpoB (NP_418414.1)
  blastp_reference_table.xlsx                  every reference with accession, identity, rank and reason
figures/
  fig1_pcoa_by_outlet.png                      Report Figure 1: PCoA axes 1–2 by outlet
  silhouette_by_k.png                          Report Figure 2: mean silhouette width for k = 2–10 (JC69 and TN93)
  fig2_pcoa_by_group.png                       Report Figure 3: PCoA axes 1–2 by group
  fig3_pcoa_axes3_4_by_group.png               Report Figure 4: PCoA axes 3–4 by group
  fig4_rpoB_tree.png                           Report Figure 5: rooted ML tree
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
| cluster | 2.1.8.2 | silhouette widths |
| ggplot2 | 4.0.3 | PCoA figures |
| treesurgeon | 0.1.0 | rooting (`root_node`) and bootstrap support (`clade_support`); loads ape, phangorn and phytools |
| Python | 3.14.6 | Step 5 |
| Biopython | 1.88 | translation (`Seq.translate`, table 11) and FASTA input/output |
| Clustal Omega (EBI web server) | 1.2.4 | DNA and protein alignments |
| NCBI BLASTp and NCBI Protein (web) | – | protein identification; reference and outgroup sequences |

Install the R packages:

```r
install.packages(c("remotes", "cluster", "ggplot2"))
remotes::install_github("evo-palaeo/treesurgeon")   # also installs ape, phangorn and phytools
```

Install Biopython:

```bash
pip install biopython
```

---

## How to reproduce the analysis

```bash
git clone https://github.com/sophiawright-alt/bristol-meat-analysis.git
cd bristol-meat-analysis
```

Bash and Python scripts are run from the repository root. R Markdown files are run from the `scripts/` folder, because they use `../` paths: open each one in RStudio and click **Knit**, or run the chunks in order. Steps marked **Manual** are web-based; their outputs are already in the repository, so any manual step can be skipped and the pipeline continued from the saved file.

| Order | Step | How | Output |
|---|---|---|---|
| 1 | Combine sequences | `bash scripts/01_combine_sequences.sh` | `data/sequences_by_outlet/all_sequences.fasta` (100 sequences) |
| 2 | DNA alignment | **Manual:** Clustal Omega, DNA | `data/all_sequences_aligned.fasta` |
| 3 | Sequence groups | Knit `scripts/02_clustering.Rmd` | Figures 1–4; `data/sequence_groups.csv` |
| 4 | Representatives | Knit `scripts/03_representatives.Rmd` | `data/representatives.fasta` |
| 5 | ORFs and translation | `python scripts/04_orfs.py` | `data/proteins.fasta` |
| 6 | Identify proteins; choose references and outgroup | **Manual:** NCBI BLASTp and NCBI Protein | `results/` |
| 7 | Combine for alignment | `bash scripts/05_combine_for_alignment.sh` | `data/tree_input.fasta` (26 sequences) |
| 8 | Protein alignment | **Manual:** Clustal Omega, protein | `data/tree_input_aligned.fasta` |
| 9 | Phylogeny | Knit `scripts/06_tree.Rmd` (about 5–10 minutes, mostly the bootstrap) | Figure 5 |

---

## Manual steps (summary)

Full instructions are in [`manual_steps.md`](manual_steps.md), which uses the same step numbers. The essentials:

| Step | Tool | Settings | Date and job ID |
|---|---|---|---|
| 2. DNA alignment | Clustal Omega 1.2.4, EBI web server | DNA; output Pearson/FASTA; all other settings default | 23/11/2026; `clustalo-I20261123-183034-0485-84768750-p1m` |
| 6a. Identify proteins | NCBI BLASTp | database nr; max target sequences 5,000; other settings default; hit tables downloaded as CSV | 28–29/11/2026 |
| 6b. Choose references | BLAST hit lists and NCBI Protein | selection rule in [Key parameters](#key-parameters); every choice and reason in `blastp_reference_table.xlsx` | 28–29/11/2026; group 5 corrected 02/12/2026 |
| 6c. Outgroup | NCBI Protein | *E. coli* K-12 RpoB, NP_418414.1, downloaded as FASTA | 29/11/2026 |
| 8. Protein alignment | Clustal Omega 1.2.4, EBI web server | Protein; output Pearson/FASTA; all other settings default | 02/12/2026; `clustalo-I20261202-192426-0432-87645923-p1m` |

---

## Key parameters

| Step | Parameter | Value |
|---|---|---|
| Distances | model | Jukes–Cantor (JC69), `ape::dist.dna`; gap-containing sites removed (2,848 of 3,897 used) |
| Robustness check | model | TN93 (allows unequal base frequencies) |
| PCoA | method, axes | `cmdscale`, 10 axes retained |
| k-means | input, starts, k range, seed | all 10 PCoA axes, `nstart = 25`, k = 2–10, `set.seed(123)` |
| Choice of k | criterion | highest mean silhouette width (Euclidean distances between PCoA coordinates), for both JC69 and TN93 |
| Representatives | rule | medoid: smallest mean JC69 distance to the other members of its group |
| ORFs | frames, code, rule | all 6 frames, NCBI table 11 (bacterial), longest stop-to-stop stretch; start codon checked (ATG/GTG/TTG) |
| BLASTp | database, hits | nr, 5,000 targets |
| References | rule (4 per group) | highest-scoring complete, single-species RefSeq hit from (1) the same species, (2) another species in the same genus, (3–4) two further genera; partial, MULTISPECIES, unclassified and apparently misannotated entries excluded |
| Outgroup | sequence | *E. coli* K-12 RpoB (NP_418414.1), phylum Pseudomonadota |
| Alignments | tool | Clustal Omega 1.2.4, default settings |
| Tree | method | NJ starting tree (WAG distances), ML optimisation with NNI (`optim.pml`) |
| Models | compared by AIC | WAG, LG, WAG+G, LG+G (+G = 4 gamma rate categories, `optGamma = TRUE`); LG+G selected |
| Support | bootstrap | 100 replicates, `set.seed(123)` |
| Rooting | function | `root_node()` on the *E. coli* outgroup |
| Figure 5 | layout | phylogram with scale bar; representatives in bold and labelled with their outlets; tips coloured by the group whose BLAST search supplied them |

---

## Checking your results

If the pipeline has been reproduced correctly, these values should match:

| Step | Expected result |
|---|---|
| 1 | 100 sequences in `all_sequences.fasta`; 8–15 per outlet |
| 3 | PCoA axes 1–4 explain 68.6%, 12.4%, 8.3% and 5.5%; best k = 5 (silhouette 0.806 with JC69, 0.787 with TN93; next best k = 3, 0.725 and 0.722); group sizes 22, 22, 22, 17, 17; JC69 and TN93 groups identical |
| 3 | *S. aureus* group: 9 of 15 isolates at outlet 1, 8 of 15 at outlet 2, none elsewhere |
| 4 | representatives: `Group1_outlet_05_seq033`, `Group2_outlet_08_seq092`, `Group3_outlet_05_seq074`, `Group4_outlet_02_seq053`, `Group5_outlet_02_seq077` |
| 5 | one ORF per representative in forward frame 0, spanning the whole sequence;
