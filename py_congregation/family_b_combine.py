#!/usr/bin/env python3
"""
INPUT:
    - data/raw_sequences/{organism}/{organism}_dna_polB.faa/.fna

OUTPUT:
    - data/combined_sequences/family_b_polymerase.faa (proteins)
    - data/combined_sequences/family_b_polymerase.fna (CDS)
"""

import os

# Family B organisms: (name, file_suffix)
FAMILY_B = [
    ('Ecoli', '_dna_polB'),
    ('KOD1', '_dna_pol'),
    ('Pfu', '_dna_pol'),
]


def combine_sequences(base_dir, organisms, family_name, extension):
    """Combine sequences from multiple organisms into single FASTA."""
    seqs_dir = os.path.join(base_dir, 'data', 'raw_sequences')
    output_dir = os.path.join(base_dir, 'data', 'combined_sequences')

    os.makedirs(output_dir, exist_ok=True)

    output_file = os.path.join(output_dir, f'{family_name}.{extension}')

    with open(output_file, 'w') as outf:
        for org, suffix in organisms:
            input_file = os.path.join(seqs_dir, org, f'{org}{suffix}.{extension}')
            if os.path.exists(input_file):
                with open(input_file, 'r') as inf:
                    outf.write(inf.read())
                print(f"  Added: {org}")
            else:
                print(f"  WARNING: File not found: {input_file}")

    print(f"  -> {output_file}")
    return output_file


# =============================================================================
# MAIN FUNCTION
# =============================================================================

def main():
    """
    Main entry point: combine all Family B sequences.

    Pipeline role: Creates combined FASTA files for MAFFT alignment.
    """
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    print("=" * 60)
    print("Family B (polB) Sequence Combination")
    print("Organisms: Ecoli, KOD1, Pfu")
    print("=" * 60)

    print("\nCombining CDS sequences (.fna)...")
    combine_sequences(base_dir, FAMILY_B, 'family_b_polymerase', 'fna')

    print("\nCombining protein sequences (.faa)...")
    combine_sequences(base_dir, FAMILY_B, 'family_b_polymerase', 'faa')

    print("\n" + "=" * 60)
    print("Family B combination complete!")
    print("=" * 60)


if __name__ == '__main__':
    main()

