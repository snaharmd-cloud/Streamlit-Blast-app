from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML
from Bio import SeqIO
import sys # Import sys to exit if validation fails
import ssl # Import ssl for the workaround

# Temporarily disable SSL verification for NCBIWWW.qblast calls
# WARNING: This is NOT recommended for production environments due to security risks.
# Use only if you understand the risks or for temporary debugging in your specific environment.
_old_context = ssl._create_default_https_context
ssl._create_default_https_context = ssl._create_unverified_context

def validate_nucleotide_sequence(sequence, min_len=15):
    """
    Validates a nucleotide sequence for expected characters and minimum length.
    """
    if not sequence:
        return False, "Sequence cannot be empty."
    if len(sequence) < min_len:
        return False, f"Sequence is too short. Minimum length is {min_len}."

    # Define valid nucleotide characters (including N for ambiguous)
    valid_chars = set("ATCGN")
    # Convert sequence to uppercase for case-insensitive check
    seq_upper = sequence.upper()

    for char in seq_upper:
        if char not in valid_chars:
            return False, f"Invalid character '{char}' found in sequence. Only A, T, C, G, N are allowed."
    return True, "Sequence is valid."

# Example DNA sequence to query
# You would replace this with your actual sequence
query_sequence = "GGCATAAAGTCCTTGGAAGGCAGCGGGTAACTGGGCGGGTTACCCGGCCGGGGCGAAGG"

# Validate the query sequence
is_valid, message = validate_nucleotide_sequence(query_sequence)
if not is_valid:
    print(f"Error: {message}")
    sys.exit(1) # Exit if validation fails

databases = ["nt", "refseq_rna", "refseq_genomes"]

for db in databases:
    print(f"\n--- Performing remote BLAST search against {db} database ---")
    print(f"Query sequence: {query_sequence}")

    result_handle = NCBIWWW.qblast("blastn", db, query_sequence, expect=1e-3, hitlist_size=20)

    print(f"BLAST search against {db} complete. Parsing results...")
    blast_records = NCBIXML.parse(result_handle)

    for blast_record in blast_records:
        print(f"\nQuery: {blast_record.query[:80]}...")
        print(f"Database: {blast_record.database}")
        print(f"E-value cutoff: {blast_record.expect}")

        if len(blast_record.alignments) > 0:
            print(f"\nFound {len(blast_record.alignments)} alignments for {db}.")
            for i, alignment in enumerate(blast_record.alignments):
                if i >= 5:
                    break
                print(f"  Alignment {i+1}:")
                print(f"    Title: {alignment.title}")
                print(f"    Length: {alignment.length}")
                for hsp in alignment.hsps:
                    print(f"      E-value: {hsp.expect}")
                    print(f"      Score: {hsp.score}")
                    print(f"      Identity: {hsp.identities}/{hsp.align_length} ({hsp.positives * 100 / hsp.align_length:.2f}%)")
                    print(f"      Query: {hsp.query[0:75]}...")
                    print(f"      Match: {hsp.match[0:75]}...")
                    print(f"      Subject: {hsp.sbjct[0:75]}...")
                    print("-" * 70)
        else:
            print(f"No alignments found for {db}.")
        break # Process only the first blast record for this example
    result_handle.close()
