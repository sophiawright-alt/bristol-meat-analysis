# Manual steps



## Step 2a: DNA alignment

- Date: 23/11/2026

- Tool: Clustal Omega 1.2.4, EBI Job Dispatcher web server

- Settings: sequence type DNA, output format Pearson/FASTA, all other settings default

- Job ID: clustalo-I20261123-183034-0485-84768750-p1m

- Input: data/sequences_by_outlet/all_sequences.fasta

- Output: data/all_sequences_aligned.fasta



## Step 5a: BLASTp of predicted proteins

- Date: 28–29/11/2026

- Tool: NCBI BLASTp (web)

- Settings: database Non-redundant protein sequences (nr); max target sequences 5000; all other settings default

- Input: each protein in data/proteins.fasta, searched separately

- Output: results/group1_blastp_nr.csv to results/group5_blastp_nr.csv (Download → Hit Table (CSV))



## Step 5b: Reference sequence selection

- Date: 28–29/11/2026

- Rule: for each group, four references were chosen: the highest-scoring complete, single-species RefSeq (WP_) hit from (1) the same species, (2) another species of the same genus, (3) a different genus and (4) a third genus

- Excluded: entries marked "partial", MULTISPECIES entries, and entries not classified to genus (e.g. "Micrococcales bacterium")

- Selected sequences downloaded with Download → FASTA (complete sequence)

- Output: results/group1_refs.fasta to results/group5_refs.fasta

- Accessions and reasons for each choice: results/blastp_reference_table.xlsx



## Step 5c: Outgroup

- Date: 29/11/2026

- Sequence: NP_418414.1, RNA polymerase subunit beta, Escherichia coli K-12 MG1655 (Pseudomonadota), chosen as outside both Actinomycetota and Bacillota (Hug et al., 2016)

- Downloaded from NCBI Protein 

- Homology check: NCBI BLASTp "Align two or more sequences", default settings, Group 5 protein vs NP_418414.1: 88% query cover, 60.15% identity, E-value 0.0

- Output: results/outgroup.fasta



## Step 5d: File preparation

- Downloaded reference files renamed from .fasta.txt to .fasta, and NP_418414.1.faa renamed to outgroup.fasta

- Files then combined and headers tidied with scripts/05_combine_for_alignment.sh → data/tree_input.fasta



## Step 6: Protein alignment

- Date: 29/11/2026

- Tool: Clustal Omega 1.2.4, EBI Job Dispatcher web server

- Settings: sequence type Protein, output format Pearson/FASTA, all other settings default

- Job ID: clustalo-I20261129-183640-0292-11865898-p1m

- Input: data/tree_input.fasta (5 representative proteins, 20 reference sequences, 1 outgroup)

- Output: data/tree_input_aligned.fasta



## Step 7: Phylogenetic tree

- Date: 29/11/2026

- Tool: R (treesurgeon / phangorn), script: scripts/06_tree.Rmd 

- Input: data/tree_input_aligned.fasta

- Method: neighbour-joining starting tree (WAG distances), then maximum-likelihood optimisation (NNI) under WAG and LG models

- Model selection: WAG preferred over LG by AIC (AIC(WAG) − AIC(LG) = -54.88481)

- Support: 100 bootstrap replicates (set.seed(123))

- Rooting: rooted on Escherichia coli RpoB (NP_418414.1) with root_node()

- Output: figures/fig3_rpoB_tree.png



