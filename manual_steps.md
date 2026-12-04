# Manual steps

These steps were done on websites, so they are recorded here in enough detail for someone else to repeat them. All other steps are scripted (see `README.md`).

## Step 2: DNA alignment

- Date: 23/11/2026
- Tool: Clustal Omega 1.2.4, EBI Job Dispatcher web server (https://www.ebi.ac.uk/jdispatcher/msa/clustalo)
- Settings: sequence type DNA; output format Pearson/FASTA; all other settings default
- Job ID: clustalo-I20261123-183034-0485-84768750-p1m
- Input: `data/sequences_by_outlet/all_sequences.fasta`
- Output: `data/all_sequences_aligned.fasta`

## Step 5a: BLASTp of predicted proteins

- Date: 28–29/11/2026
- Tool: NCBI BLASTp (https://blast.ncbi.nlm.nih.gov), web version
- Settings: database Non-redundant protein sequences (nr); max target sequences 5000; all other settings default
- Input: each protein in `data/proteins.fasta`, searched separately
- Output: `results/group1_blastp_nr.csv` to `results/group5_blastp_nr.csv` (Download → Hit Table (CSV))
- Protein length check: each predicted protein's length was compared with the same-species RefSeq RpoB from the hit list; all matched exactly

## Step 5b: Reference sequence selection

- Date: 28–29/11/2026; group 5 corrected 02/12/2026
- Rule: for each group, four references were chosen: the highest-scoring complete, single-species RefSeq (WP_) hit from (1) the same species, (2) another species of the same genus, (3) a different genus and (4) a third genus
- Excluded: entries marked "partial", MULTISPECIES entries, entries not classified to genus (e.g. "Micrococcales bacterium"), and entries that appeared misannotated (WP_268898087.1, labelled *Gordonia amicalis* but 99.6% identical to *M. luteus*)
- Selected sequences downloaded from NCBI Protein with Download → FASTA (complete sequence)
- Output: `results/group1_refs.fasta` to `results/group5_refs.fasta`
- Accessions, identities, ranks and reasons for each choice: `results/blastp_reference_table.xlsx`

## Step 5c: Outgroup

- Date: 29/11/2026
- Sequence: NP_418414.1, DNA-directed RNA polymerase subunit beta, *Escherichia coli* K-12 MG1655 (phylum Pseudomonadota), chosen because it lies outside both phyla of the study sequences, Actinomycetota and Bacillota (Hug et al., 2016)
- Downloaded from NCBI Protein (Download → FASTA)
- Homology check: NCBI BLASTp "Align two or more sequences", default settings, group 5 protein vs NP_418414.1: 88% query cover, 60.15% identity, E-value 0.0
- Output: `results/outgroup.fasta`

## Step 5d: File preparation

- Downloaded reference files renamed from `.fasta.txt` to `.fasta`, and `NP_418414.1.faa` renamed to `outgroup.fasta`
- Files then combined and headers tidied by running `bash scripts/05_combine_for_alignment.sh` from the repository root → `data/tree_input_raw.fasta` and `data/tree_input.fasta` (26 sequences)

## Step 6: Protein alignment

- Date: 02/12/2026 (re-run after the group 5 correction)
- Tool: Clustal Omega 1.2.4, EBI Job Dispatcher web server
- Settings: sequence type Protein; output format Pearson/FASTA (must be set before submitting; the default Clustal format cannot be read by `read.phyDat(format = "fasta")`); all other settings default
- Job ID: clustalo-I20261202-192426-0432-87645923-p1m
- Input: `data/tree_input.fasta` (5 representative proteins, 20 reference sequences, 1 outgroup)
- Output: `data/tree_input_aligned.fasta` (26 sequences, 1,560 positions)

## Step 7: Phylogenetic tree (scripted, recorded here for completeness)

- Date: 02/12/2026
- Script: `scripts/06_tree.Rmd` (R; treesurgeon, phangorn)
- Input: `data/tree_input_aligned.fasta`
- Method: neighbour-joining starting tree (WAG distances), then maximum-likelihood optimisation with NNI under WAG, LG, WAG+G and LG+G (+G = 4 gamma rate categories)
- Model selection by AIC: LG+G 37201.42, WAG+G 37396.88, WAG 39025.82, LG 39079.91; LG+G selected
- Support: 100 bootstrap replicates, `set.seed(123)`
- Rooting: on *Escherichia coli* RpoB (NP_418414.1) with `root_node()`
- Output: `figures/fig4_rpoB_tree.png`
- Note: a BioNJ tree was first built on phylogeny.fr (MUSCLE + Gblocks, default settings), but Gblocks trimming removed too much variation to separate closely related sequences, so the final tree was built in R from the untrimmed Clustal Omega alignment.
