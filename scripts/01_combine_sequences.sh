#!/bin/bash
cd data/sequences_by_outlet

mkdir -p working

for outlet in outlet_*
do
  sed "s/^>/>${outlet}_/" ${outlet}/*.fasta > working/${outlet}.fasta
done

cat working/*.fasta > all_sequences.fasta

grep -c ">" all_sequences.fasta