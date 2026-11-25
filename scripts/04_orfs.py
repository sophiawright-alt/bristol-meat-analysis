from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Load sequences from a FASTA file
sequences = list(SeqIO.parse("data/representatives.fasta", "fasta"))

# Print number of sequences
print("Number of sequences:", len(sequences))

aa_sequences = []   # List to store output amino-acid SeqRecord objects

for record in sequences:
    dna_seq = record.seq   # Nucleotide sequence from the FASTA record

    best_orf = ""          # Will store the longest ORF found across all frames
    # Will store which frame (0,1,2) contains the longest ORF
    best_frame = None
    best_strand = None

    print(f"\n=== {record.id} ===")

    for strand, strand_seq in [("+", dna_seq), ("-", dna_seq.reverse_complement())]:

        # Translate sequence in all three forward reading frames
        for frame in range(3):
            frame_seq = strand_seq[frame:]
            frame_seq = frame_seq[:len(frame_seq) - len(frame_seq) % 3]

            # Translate starting at this frame; keep stop codons (to_stop=False)
            protein = frame_seq.translate(table=11, to_stop=False)

            # Split translation into fragments separated by stop codons ("*")
            # Each fragment is a potential ORF (no internal stops)
            fragments = str(protein).split("*")

            # Find the longest continuous amino-acid stretch (longest ORF) in this frame
            longest_in_frame = max(fragments, key=len)
            print(
                f"Strand {strand}, frame {frame}: longest ORF = {len(longest_in_frame)} aa")

            # If this ORF is longer than the best one we've seen so far, store it
            if len(longest_in_frame) > len(best_orf):
                best_orf = longest_in_frame
                best_frame = frame
                best_strand = strand

    print(
        f"Selected: strand {best_strand}, frame {best_frame}, {len(best_orf)} aa")

    # Convert the longest ORF string back into a Seq object
    best_protein = Seq(best_orf)

    # Create a new SeqRecord containing the longest ORF for this sequence
    aa_record = SeqRecord(
        best_protein,
        id=record.id,                      # Keep the same FASTA ID
        name=record.id,
        description=record.description,    # Preserve full original header
        annotations={
            "type": "longest ORF",
            "frame": best_frame,           # Which reading frame the ORF came from
            "strand": best_strand
        }
    )

    aa_sequences.append(aa_record)         # Add to output list

# Write all translated longest-ORF sequences to a FASTA file
SeqIO.write(aa_sequences, "data/proteins.fasta", "fasta")
