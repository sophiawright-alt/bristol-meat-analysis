from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Load sequences from a FASTA file
sequences = list(SeqIO.parse("data/representatives.fasta", "fasta"))

# Print number of sequences
print("Number of sequences:", len(sequences))

aa_sequences = []

for record in sequences:
    dna_seq = record.seq

    best_orf = ""
    best_frame = None
    best_strand = None
    best_start = None

    print(f"\n=== {record.id} ===")

    for strand, strand_seq in [("+", dna_seq), ("-", dna_seq.reverse_complement())]:

        # Translate sequence in all three reading frames on this strand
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
                # Record the first codon of the ORF to check it is a table 11 start codon
                start_nt = frame + 3 * str(protein).find(longest_in_frame)
                best_start = str(strand_seq[start_nt:start_nt + 3])

    print(
        f"Selected: strand {best_strand}, frame {best_frame}, {len(best_orf)} aa, first codon {best_start}")

    # Convert the longest ORF string back into a Seq object
    best_protein = Seq(best_orf)

    # Create a new SeqRecord containing the longest ORF for this sequence
    aa_record = SeqRecord(
        best_protein,
        id=record.id,
        name=record.id,
        description=record.description,
        annotations={
            "type": "longest ORF",
            "frame": best_frame,
            "strand": best_strand
        }
    )

    aa_sequences.append(aa_record)

# Write all translated longest-ORF sequences to a FASTA file
SeqIO.write(aa_sequences, "data/proteins.fasta", "fasta")
