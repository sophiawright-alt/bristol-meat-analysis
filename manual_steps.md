\# Manual steps



\## Step 2a: DNA alignment

\- Date: 23/11/2026

\- Tool: Clustal Omega 1.2.4, EBI Job Dispatcher web server

\- Settings: sequence type DNA, output format Pearson/FASTA, all other settings default

\- Job ID: clustalo-I20261123-183034-0485-84768750-p1m

\- Input: data/sequences\_by\_outlet/all\_sequences.fasta

\- Output: data/all\_sequences\_aligned.fasta



\## Step 5a: BLASTp of predicted proteins

\- Date: 28–29/11/2026

\- Tool: NCBI BLASTp (web)

\- Settings: database Non-redundant protein sequences (nr); max target sequences 5000; all other settings default

\- Input: each protein in data/proteins.fasta, searched separately

\- Output: results/group1\_blastp\_nr.csv to results/group5\_blastp\_nr.csv (Download → Hit Table (CSV))



\## Step 5b: Reference sequence selection

\- Date: 28–29/11/2026

\- Rule: for each group, four references were chosen: the highest-scoring complete, single-species RefSeq (WP\_) hit from (1) the same species, (2) another species of the same genus, (3) a different genus and (4) a third genus

\- Excluded: entries marked "partial", MULTISPECIES entries, and entries not classified to genus (e.g. "Micrococcales bacterium")

\- Selected sequences downloaded with Download → FASTA (complete sequence)

\- Output: results/group1\_refs.fasta to results/group5\_refs.fasta

\- Accessions and reasons for each choice: results/blastp\_reference\_table.xlsx



\## Step 5c: Outgroup

\- Date: 29/11/2026

\- Sequence: NP\_418414.1, RNA polymerase subunit beta, Escherichia coli K-12 MG1655 (Pseudomonadota), chosen as outside both Actinomycetota and Bacillota (Hug et al., 2016)

\- Downloaded from NCBI Protein (Send to → File → FASTA)

\- Homology check: NCBI BLASTp "Align two or more sequences", default settings, Group 5 protein vs NP\_418414.1: 88% query cover, 60.15% identity, E-value 0.0

\- Output: results/outgroup.fasta



\## Step 5d: File preparation

\- Downloaded reference files renamed from .fasta.txt to .fasta, and NP\_418414.1.faa renamed to outgroup.fasta

\- Files then combined and headers tidied with scripts/05\_combine\_for\_alignment.sh → data/tree\_input.fasta



\## Step 6: Protein alignment

\- Date: 29/11/2026

\- Tool: Clustal Omega 1.2.4, EBI Job Dispatcher web server

\- Settings: sequence type Protein, output format Pearson/FASTA, all other settings default

\- Job ID: clustalo-I20261129-183640-0292-11865898-p1m

\- Input: data/tree\_input.fasta (5 representative proteins, 20 reference sequences, 1 outgroup)

\- Output: data/tree\_input\_aligned.fasta



\## Step 7: Phylogenetic tree

\- Date: 29/11/2026

\- Tool: R (treesurgeon / phangorn), script: scripts/06\_tree.Rmd (no manual steps)

\- Input: data/tree\_input\_aligned.fasta

\- Method: neighbour-joining starting tree (WAG distances), then maximum-likelihood optimisation (NNI) under WAG and LG models

\- Model selection: WAG preferred over LG by AIC (AIC(WAG) − AIC(LG) = XXX)

\- Support: 100 bootstrap replicates (set.seed(123))

\- Rooting: rooted on Escherichia coli RpoB (NP\_418414.1) with root\_node()

\- Output: figures/fig3\_rpoB\_tree.png

\- Note: a BioNJ tree was first built on phylogeny.fr (MUSCLE + Gblocks, default settings), but Gblocks trimming removed too much variation to separate closely related sequences, so the final tree was built in R from the untrimmed Clustal Omega alignment.

