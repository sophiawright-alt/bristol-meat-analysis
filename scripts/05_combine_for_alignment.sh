cat > scripts/05_combine_for_alignment.sh << 'EOF'
#!/bin/bash
# Combine representative proteins, reference sequences and outgroup
cat data/proteins.fasta results/group*_refs.fasta results/outgroup.fasta > data/tree_input_raw.fasta
grep -c ">" data/tree_input_raw.fasta

# Tidy headers:  rename to Genus_species_accession, no spaces
sed -E 's/\r$//; /^>/ s/^>([^ ]+) .*\[([A-Za-z]+ [a-z]+).*\]$/>\2_\1/; /^>/ s/ /_/g' data/tree_input_raw.fasta > data/tree_input.fasta
grep ">" data/tree_input.fasta
EOF