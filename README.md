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
  fig1_silhouette_by_k.png                     Report Figure 1: mean silhouette width for k = 2–10 (JC69 and TN93)
  fig2_pcoa_by_group.png                       Report Figure 2: PCoA axes 1–2 by group
  fig3_pcoa_axes3_4_by_group.png               Report Figure 3: PCoA axes 3–4 by group
  fig4_pcoa_by_outlet.png                      Report Figure 4: PCoA axes 1–2 by outlet
  fig5_rpoB_tree.png                           Report Figure 5: rooted ML tree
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

Bash and Python scripts are run from the repository root. R Markdown files are run from the `scripts/` folder, because they use `../` paths: open each one in RStudio and run the chunks in order. Steps marked **Manual** are web-based; their outputs are already in the repository, so any manual step can be skipped and the pipeline continued from the saved file.

| Order | Step | How | Output |
|---|---|---|---|
| 1 | Combine sequences | `bash scripts/01_combine_sequences.sh` | `data/sequences_by_outlet/all_sequences.fasta` (100 sequences) |
| 2 | DNA alignment | **Manual:** Clustal Omega, DNA | `data/all_sequences_aligned.fasta` |
| 3 | Sequence groups | `scripts/02_clustering.Rmd` | Figures 1–4; `data/sequence_groups.csv` |
| 4 | Representatives | `scripts/03_representatives.Rmd` | `data/representatives.fasta` |
| 5 | ORFs and translation | `python scripts/04_orfs.py` | `data/proteins.fasta` |
| 6 | Identify proteins; choose references and outgroup | **Manual:** NCBI BLASTp and NCBI Protein | `results/` |
| 7 | Combine for alignment | `bash scripts/05_combine_for_alignment.sh` | `data/tree_input.fasta` (26 sequences) |
| 8 | Protein alignment | **Manual:** Clustal Omega, protein | `data/tree_input_aligned.fasta` |
| 9 | Phylogeny | `scripts/06_tree.Rmd` (about 5–10 minutes, mostly the bootstrap) | Figure 5 |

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
| 5 | one ORF per representative in forward frame 0, spanning the whole sequence; 1,168, 1,204, 1,162, 1,187 and 1,183 amino acids (groups 1–5); first codon GTG (groups 1–2) or TTG (groups 3–5) |
| 6 | all top hits are DNA-directed RNA polymerase subunit β, 99.8–99.9% identity, E = 0.0 |
| 8 | 26 sequences, 1,560 aligned positions |
| 9 | AIC: LG+G 37201.42, WAG+G 37396.88, WAG 39025.82, LG 39079.91; bootstrap values as in Figure 5 |

BLAST hit ranks may differ slightly if the search is repeated later, because the NCBI database is updated continuously. The hit tables used here are saved in `results/`.

---

## Reflection on tools and approach

**Preparing the data (Bash).** The raw data recorded each sequence's outlet only through the folder it was in, and that information would be lost as soon as the sequences were combined. A short Bash loop with `sed` wrote the outlet into every header, so it stayed with each sequence through every later step, including the outlet colours in Figure 4 and the outlet labels on the tree. The original files are never edited.

**Distances and clustering (R).** I used Jukes–Cantor (JC69) distances rather than raw p-distances, because a site can change more than once and raw distances underestimate divergence. JC69 assumes equal base frequencies, but the alignment is 55.8% GC, so I repeated the clustering with TN93, which allows unequal frequencies; it gave exactly the same five groups. PCoA turned the distance matrix into coordinates that could be plotted and clustered. I chose the number of groups by mean silhouette width rather than by eye, and plotted it for both distance models (Figure 1): both peaked at k = 5 (0.806 and 0.787). The next best, k = 3, merged groups 1, 3 and 4, but those are three different genera and are clearly separate on PCoA axes 3–4 (Figure 3), which confirmed that five groups was the right choice.

**Representatives.** I used the medoid of each group, the sequence with the smallest mean distance to the rest of its group. Unlike an average or consensus sequence, a medoid is always a real, observed sequence, and it is the most typical member of the group.

**ORF prediction (Python).** I adapted the practical's longest-ORF method in two ways. It searches all six reading frames, because a gene's orientation is not known in advance. It also uses the bacterial genetic code (table 11) instead of the standard and mitochondrial codes used in the practical. I also added a check that records each ORF's first codon: each began with GTG or TTG, which are valid bacterial start codons. Together with each protein's length exactly matching full-length RpoB in RefSeq, this confirmed that the ORFs were complete. The next-longest ORF in any other frame was at most 712 amino acids, so the choice of frame was clear.

**Identification (BLASTp).** Protein searches are more sensitive than DNA searches for finding homologues, because many DNA changes are synonymous. All five proteins were RpoB, which is a useful marker because it separates closely related species better than 16S rRNA. I chose references for taxonomic breadth, as the brief asks, rather than simply taking the top hits. The top hits were dominated by near-identical sequences from the same species, so a tree built from them would only have repeated the BLAST result. With references from the same species, the same genus and other genera, the tree could test each group's placement at each level.

Choosing references needed judgement. An entry labelled *Gordonia amicalis* (WP_268898087.1) was 99.6% identical to *M. luteus* RpoB, even though *Gordonia* is in a different order, which suggests a misannotation, so I excluded it. For group 5, I first chose *S. simiae* (98.2%) as the other *Staphylococcus* species. Checking more carefully showed that *S. argenteus* (99.6%) and *S. schweitzeri* (99.5%), species only recently separated from *S. aureus*, were further down the list, hidden among thousands of *S. aureus* hits. I replaced *S. simiae* with *S. argenteus* and rebuilt the alignment and tree, and group 5 still grouped with *S. aureus* (96%). In future I would use BLAST's Taxonomy report, or exclude the dominant species from the search, to find close relatives more reliably.

**Alignment.** Both alignments were made with Clustal Omega 1.2.4 on the EBI web server with default settings, following the web-based workflow of the Week 3 practical. The same software is available on the Blue Pebble HPC, but the web server needs no university login, so anyone can repeat the step using the job details above.

**Phylogeny (R).** My first tree, from phylogeny.fr (BioNJ after Gblocks trimming), placed groups 1 and 3 wrongly, because trimming removed the variable sites that separate close relatives. I therefore built the tree in R, following the practical (`pml`, `optim.pml` with NNI, `bootstrap.pml`, AIC). I made two changes. First, I used protein models (WAG and LG), because the practical's JC and HKY models only apply to DNA. Second, I extended the practical's AIC comparison to include gamma-distributed rate variation across sites (+G), because the conserved core and the more variable regions of RpoB are unlikely to evolve at the same rate. Adding +G improved the fit greatly (ΔAIC ≈ 1,600–1,900), and LG+G was clearly the best model (ΔAIC = 195.5 over WAG+G). Without +G, WAG would have been chosen, so testing rate variation changed the choice of model. I used `set.seed(123)` so that the bootstrap values are the same each time the script is run. I plotted the tree as a phylogram with a scale bar, so that the maximum-likelihood branch lengths are visible, and labelled each representative with the outlets its group came from, so that the tree directly answers the outbreak question.

---

## Limitations and what I would do next

- **One gene.** *rpoB* identifies species but not virulence. It cannot show whether the *S. aureus* isolates carry enterotoxin genes, or whether the isolates from outlets 1 and 2 are the same strain. The next steps would be enterotoxin-gene PCR and whole-genome sequencing compared with patient isolates.
- **Unresolved species.** Group 2 cannot be separated from *L. argentoratensis* with RpoB alone (about one amino-acid difference; 65% bootstrap). This is expected: *L. argentoratensis* was a subspecies of *L. plantarum* until 2020, and the two share 95.6% average nucleotide identity, on the species boundary. They are best separated by *pheS* or *recA* sequencing (Li et al., 2020). This does not affect the conclusions, because neither species causes food poisoning.
- **Group 5 and *S. argenteus*.** Group 5 is only narrowly separated from *S. argenteus* (99.6% identity; 96% bootstrap). *S. argenteus* has also caused staphylococcal food poisoning (Wakabayashi et al., 2018), so outlets 1 and 2 remain the priority either way.
- **Sampling.** With only 8–15 isolates per outlet, low-level *S. aureus* contamination at other outlets could have been missed. More isolates per outlet would reduce this.
- **Clustering and support.** k-means assumes compact clusters, which held for these well-separated groups but may not for less distinct data. The +I (invariant sites) model was not tested, and 100 bootstrap replicates were used to keep run times manageable; 1,000 would give more stable support values.
- **Manual steps.** BLAST, reference selection and alignment were done on websites, so they are documented rather than scripted. With more time I would script them, for example by running BLAST and Clustal Omega on the Blue Pebble HPC and fetching sequences with NCBI E-utilities, so that the whole pipeline runs end to end.

---

## Author

Sophia Wright, MSc Bioinformatics, University of Bristol
