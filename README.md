# Bristol Bacteria Meat Mystery

Analysis of 100 bacterial DNA sequences isolated from meat samples at eight Bristol food outlets, to identify the sequence groups present, the protein they encode, the bacterial taxa they represent, and which outlets are implicated in a food-poisoning outbreak. (Simulated exercise; outlets are fictional.)

## Summary of results

- **5 sequence groups** were identified (k-means on PCoA of JC69 distances; mean silhouette width 0.806 at k = 5). Repeating the clustering with TN93 distances gave identical groups (silhouette 0.787 at k = 5).
- All sequences encode **RpoB** (DNA-directed RNA polymerase subunit beta).
- Group identities (BLASTp + maximum-likelihood phylogeny, bootstrap support for sister relationship):

| Group | Closest species | Support | Outlets |
|---|---|---|---|
| 1 | *Micrococcus luteus* | 100% | 1–6, 8 |
| 2 | *Lactiplantibacillus plantarum* group | 65% (100% for genus) | 1–8 |
| 3 | *Brachybacterium alimentarium* | 100% | 1–8 |
| 4 | *Bifidobacterium longum* | 100% | 2, 4–8 |
| 5 | *Staphylococcus aureus* | 100% | 1–2 only |

## Repository structure

```
data/
  sequences_by_outlet/outlet_01 … outlet_08/   raw input FASTA files (one per sequence)
  sequences_by_outlet/all_sequences.fasta      combined sequences (output of script 01)
  all_sequences_aligned.fasta                  DNA alignment (Clustal Omega, manual)
  sequence_groups.csv                          group assignment for each sequence
  representatives.fasta                        one representative DNA sequence per group
  proteins.fasta                               predicted proteins (longest ORFs)
  tree_input.fasta                             proteins + references + outgroup
  tree_input_aligned.fasta                     protein alignment (Clustal Omega, manual)
scripts/
  01_combine_sequences.sh                      Step 1: combine FASTA files, add outlet to headers
  02_clustering.Rmd                            Step 2: distances, PCoA, k-means, silhouette
  03_representatives.Rmd                       Step 3: select representative per group
  04_orfs.py                                   Step 4: ORF prediction and translation
  05_combine_for_alignment.sh                  Step 5: combine proteins, references, outgroup
  06_tree.Rmd                                  Step 7: maximum-likelihood tree
results/
  groupN_blastp_nr.csv                         BLASTp hit tables (groups 1–5)
  groupN_refs.fasta                            selected reference sequences
  outgroup.fasta                               E. coli RpoB outgroup
  blastp_reference_table.xlsx                  accessions and reasons for each reference
figures/
  fig1_pcoa_by_outlet.png                      Figure 1
  fig2_pcoa_by_group.png                       Figure 2
  figS1_pcoa_axes3_4_by_group.png              Supplementary Figure S1
  fig3_rpoB_tree.png                           Figure 3
manual_steps.md                                record of all manual (web-based) steps
```

## Software and dependencies

| Software | Used for |
|---|---|
| Bash (Git Bash on Windows): `cat`, `sed`, `grep` | Steps 1 and 5 |
| R with RStudio | Steps 2, 3 and 7 |
| R packages: `treesurgeon` (loads `ape`, `phangorn`, `phytools`), `cluster`, `ggplot2`, `remotes` | distances, PCoA, clustering, phylogenetics |
| Python 3 with Biopython | Step 4 |
| Clustal Omega 1.2.4 (EBI web server) | DNA and protein alignments |
| NCBI BLASTp (web) and NCBI Protein | protein identification, reference and outgroup sequences |

Versions used: R [add version], Python [add version], Biopython [add version]. Run `sessionInfo()` in R and `pip show biopython` to check.

Install the R packages:

```r
install.packages(c("remotes", "cluster", "ggplot2"))
remotes::install_github("evo-palaeo/treesurgeon")
```

Install Biopython:

```bash
pip install biopython
```

## How to run the analysis

Bash and Python scripts are run from the **repository root**. R Markdown files are run from the **`scripts/` folder** (they use `../` paths), e.g. by opening them in RStudio and clicking **Knit** or running each chunk. Manual steps are described in full in [`manual_steps.md`](manual_steps.md).

| Order | Step | How | Output |
|---|---|---|---|
| 1 | Combine sequences | `bash scripts/01_combine_sequences.sh` | `data/sequences_by_outlet/all_sequences.fasta` |
| 2 | DNA alignment | **Manual**: Clustal Omega, EBI web server (see `manual_steps.md`, Step 2a) | `data/all_sequences_aligned.fasta` |
| 3 | Clustering (JC69, plus TN93 check) | Knit `scripts/02_clustering.Rmd` | Figures 1, 2, S1; `data/sequence_groups.csv` |
| 4 | Representatives | Knit `scripts/03_representatives.Rmd` | `data/representatives.fasta` |
| 5 | ORFs and translation | `python scripts/04_orfs.py` | `data/proteins.fasta` |
| 6 | BLASTp, references, outgroup | **Manual**: NCBI BLASTp (Steps 5a–5d) | `results/` |
| 7 | Combine for alignment | `bash scripts/05_combine_for_alignment.sh` | `data/tree_input.fasta` |
| 8 | Protein alignment | **Manual**: Clustal Omega, EBI web server (Step 6) | `data/tree_input_aligned.fasta` |
| 9 | Phylogeny (model comparison, LG+G tree, bootstrap) | Knit `scripts/06_tree.Rmd` | Figure 3 |

## Key parameters

| Step | Parameter |
|---|---|
| Pairwise distances | Jukes–Cantor (JC69), `ape::dist.dna`; TN93 as a robustness check |
| PCoA | `cmdscale`, 10 axes retained |
| k-means | all 10 PCoA axes, `nstart = 25`, k = 2–10 tested, `set.seed(123)` |
| Number of groups | k = 5 (highest mean silhouette width, 0.806) |
| Representatives | medoid: sequence with smallest mean JC69 distance to the rest of its group |
| ORF prediction | all 6 reading frames, bacterial genetic code (table 11), longest stop-to-stop ORF |
| BLASTp | nr database, max target sequences 5000, other settings default |
| References | 4 per group: highest-scoring complete, single-species RefSeq hit from the same species, same genus, and two other genera |
| Outgroup | *E. coli* K-12 RpoB, NP_418414.1 |
| Alignments | Clustal Omega 1.2.4 (EBI web server), default settings |
| Tree | NJ starting tree (WAG distances), ML optimisation with NNI; WAG, LG, WAG+G and LG+G (+G = 4 gamma rate categories) compared by AIC; LG+G preferred (ΔAIC = 196.1 over WAG+G) |
| Support | 100 bootstrap replicates, `set.seed(123)` |
| Rooting | `root_node()` on the *E. coli* outgroup |

## Reproducibility notes

- Random steps (k-means, bootstrap) use `set.seed(123)`, so re-running gives the same results.
- BLAST results depend on the state of the NCBI nr database on the day of the search (28–29/11/2026); re-running later may change hit ranks slightly. The hit tables used are saved in `results/`.
- Web-based steps cannot be scripted; their settings and job IDs are recorded in `manual_steps.md`.

## Reflection on tools and approach

**Preparing the data (Bash).** The 100 sequences were in separate files, one folder per outlet. A short Bash loop with `sed` added the outlet name to each header and `cat` combined them, so the outlet of every sequence was kept through the rest of the analysis.

**Distances and clustering (R).** JC69 distances were used instead of raw p-distances because they correct for multiple substitutions at the same site. JC69 assumes equal base frequencies, but the alignment is 55.8% GC, so I repeated the clustering with TN93, which allows unequal base frequencies; it gave exactly the same five groups. PCoA turned the distance matrix into coordinates that could be plotted and clustered. I chose the number of groups by mean silhouette width rather than by eye: k = 5 was best (0.806). k = 3 was second best, but it merged groups 1, 3 and 4, which are clearly separate on PCoA axes 3–4 (Figure S1).

**Representatives.** I used the medoid of each group (the sequence with the smallest mean JC69 distance to the rest of its group) because it is the most typical member and is always a real sequence, unlike an average or consensus sequence.

**ORF prediction (Python).** I adapted the practical's code in two ways: it checks all six reading frames (both strands), and it uses the bacterial genetic code (table 11) instead of the mitochondrial code used in the practical. In every representative the longest ORF covered the whole sequence, from a GTG or TTG start codon to one stop codon, and its length matched full-length RpoB in RefSeq.

**Identification (BLASTp).** Searching with protein rather than DNA is more sensitive for finding homologues. All five proteins were RpoB, which is a useful marker because it separates closely related species better than 16S rRNA. Choosing references needed judgement: I used only complete, single-species RefSeq entries and excluded partial, MULTISPECIES and unclassified hits. One entry labelled *Gordonia amicalis* (WP_268898087.1) was 99.6% identical to *M. luteus* RpoB, which suggests a misannotation, so I excluded it. This showed me that database labels can't always be trusted.

**Alignment.** Both alignments were made with Clustal Omega 1.2.4 on the EBI web server with default settings, as in the Week 3 practical's web-based workflow. The same version is available on Blue Pebble, but the web server needs no university login, so anyone can repeat the step from the job details in `manual_steps.md`.

**Phylogeny (R).** My first tree, from phylogeny.fr (BioNJ after Gblocks trimming), placed groups 1 and 3 wrongly, because trimming removed the variable sites that separate close relatives. I therefore built the tree in R as in the practical (`pml`, `optim.pml`, `bootstrap.pml`, AIC), but with protein models (WAG and LG) because the practical's JC and HKY models only apply to DNA. I extended the practical's AIC comparison to include gamma-distributed rate variation across sites (+G), because the conserved core and more variable regions of RpoB are unlikely to evolve at the same rate. +G improved the fit greatly (ΔAIC ≈ 1,600–1,900), and LG+G was the best model (ΔAIC = 196.1 over WAG+G); without +G, WAG had been preferred, so testing rate variation changed the choice of model. The groups' placements were the same under both trees. Tips in Figure 3 are coloured by sequence group to match Figures 2 and S1, with the outgroup in red.

**Limitations.** This analysis uses a single gene. *rpoB* identifies the species but cannot show whether an *S. aureus* strain produces enterotoxin, or whether isolates from different outlets are the same strain; that would need toxin-gene screening and whole-genome sequencing. The BLAST, reference and alignment steps were done on websites, so they are recorded in `manual_steps.md` rather than scripted.

## Author

Sophia Wright, MSc Bioinformatics, University of Bristol
