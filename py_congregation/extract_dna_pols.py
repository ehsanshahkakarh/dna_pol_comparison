#!/usr/bin/env python3
"""
INPUT:
    - NCBI cds_from_genomic.fna files from {organism}/ncbi_dataset/

OUTPUT:
    - data/raw_sequences/{organism}/{organism}_dna_pol.fna (CDS sequences)
"""

import os
import re
from pathlib import Path

# Organism configuration: path, polymerase type, gene pattern

ORGANISMS = {
    'Ecoli': {
        'path': 'Ecoli/ncbi_dataset/data/GCF_000005845.2/cds_from_genomic.fna',
        'pol_type': 'polA',
        'pattern': r'\[gene=polA\]'
    },
    'Taq': {
        'path': 'Taq/ncbi_dataset/data/GCF_001399775.1/cds_from_genomic.fna',
        'pol_type': 'polA',
        'pattern': r'\[gene=polA\]'
    },
    'Tth': {
        'path': 'Tth/ncbi_dataset/data/GCF_000008125.1/cds_from_genomic.fna',
        'pol_type': 'polA',
        'pattern': r'\[gene=polA\]'
    },
    'KOD1': {
        'path': 'KOD1/ncbi_dataset/data/GCF_000009965.1/cds_from_genomic.fna',
        'pol_type': 'polB',
        # KOD1 has [gene=pol] for the main DNA polymerase (archaeal B-family)
        'pattern': r'\[gene=pol\]|\[protein=DNA polymerase\].*\[location=1\.\.'
    },
    'Pfu': {
        'path': 'Pfu/ncbi_dataset/data/GCF_000007305.1/cds_from_genomic.fna',
        'pol_type': 'polB',
        # Pfu: WP_011011325.1 DNA polymerase [Pyrococcus]
        'pattern': r'\[protein_id=WP_011011325\.1\]'
    }
}


# =============================================================================
# FASTA PARSING
# =============================================================================

def parse_fasta(filepath):
    """
    Parse a FASTA file and yield (header, sequence) tuples.

    Pipeline role: Generic FASTA parser used to read CDS files.
    Handles multi-line sequences correctly.

    Args:
        filepath: Path to FASTA file

    Yields:
        tuple: (header_string, sequence_string)
    """
    with open(filepath, 'r') as f:
        header = None
        sequence_parts = []
        for line in f:
            line = line.rstrip()
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(sequence_parts)
                header = line
                sequence_parts = []
            else:
                sequence_parts.append(line)
        if header is not None:
            yield header, ''.join(sequence_parts)

# =============================================================================
# EXTRACTION FUNCTIONS
# =============================================================================

def extract_polymerase(organism_name, config, base_dir):
    """
    Extract the DNA polymerase CDS for a given organism.

    Pipeline role: Searches through the full CDS file for the polymerase
    gene using the configured regex pattern, then writes it to a separate
    file for downstream analysis.

    Args:
        organism_name: Name of organism (e.g., 'Taq')
        config: Dict with 'path', 'pol_type', 'pattern' keys
        base_dir: Base directory for input/output files

    Returns:
        bool: True if extraction successful
    """
    input_path = os.path.join(base_dir, config['path'])
    output_path = os.path.join(base_dir, organism_name, f"{organism_name}_dna_pol.fna")

    if not os.path.exists(input_path):
        print(f"ERROR: Input file not found: {input_path}")
        return False

    pattern = re.compile(config['pattern'], re.IGNORECASE)
    found_sequences = []

    for header, sequence in parse_fasta(input_path):
        if pattern.search(header):
            found_sequences.append((header, sequence))

    if not found_sequences:
        print(f"WARNING: No {config['pol_type']} sequence found for {organism_name}")
        return False

    # Write to output file (70 chars per line, standard FASTA format)
    with open(output_path, 'w') as f:
        for header, sequence in found_sequences:
            f.write(f"{header}\n")
            for i in range(0, len(sequence), 70):
                f.write(f"{sequence[i:i+70]}\n")

    print(f"SUCCESS: Extracted {len(found_sequences)} {config['pol_type']} sequence(s) for {organism_name}")
    print(f"  -> {output_path}")
    for header, seq in found_sequences:
        print(f"     Header: {header[:80]}...")
        print(f"     Length: {len(seq)} bp")

    return True


# =============================================================================
# MAIN FUNCTION
# =============================================================================

def main():
    """
    Main entry point: extract CDS for all configured organisms.

    Pipeline role: Batch processes all organisms to extract their
    DNA polymerase coding sequences from NCBI genome downloads.
    """
    base_dir = os.path.dirname(os.path.abspath(__file__))

    print("=" * 60)
    print("DNA Polymerase CDS Extraction Script")
    print("=" * 60)

    success_count = 0
    for organism_name, config in ORGANISMS.items():
        print(f"\nProcessing {organism_name} ({config['pol_type']})...")
        if extract_polymerase(organism_name, config, base_dir):
            success_count += 1

    print("\n" + "=" * 60)
    print(f"Completed: {success_count}/{len(ORGANISMS)} organisms processed successfully")
    print("=" * 60)


if __name__ == '__main__':
    main()

