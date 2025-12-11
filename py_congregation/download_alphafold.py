#!/usr/bin/env python3
"""
INPUT:
    - UniProt IDs for DNA polymerases (defined in POLYMERASES dict)

OUTPUT:
    - PDB files to motif_structure_analysis/structures/pdb_files/{name}_AF.pdb
"""

import urllib.request
import os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
STRUCTURE_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "motif_structure_analysis", "structures")
PDB_DIR = os.path.join(STRUCTURE_DIR, "pdb_files")
os.makedirs(PDB_DIR, exist_ok=True)

# UniProt IDs for AlphaFold database queries
POLYMERASES = {
    "Ecoli_polA": "P00582",
    "Taq": "P19821",
    "Tth": "P52028",
    "Ecoli_polB": "P21189",
    "Pfu": "O59610",
    "KOD1": "Q52500",
}


def download_alphafold_pdb(uniprot_id, name):
    """Download AlphaFold PDB file. Tries API versions v6, v5, v4."""
    urls = [
        f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v6.pdb",
        f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v5.pdb",
        f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb",
    ]
    output_path = os.path.join(PDB_DIR, f"{name}_AF.pdb")

    print(f"Downloading {name} ({uniprot_id})...")
    for url in urls:
        try:
            urllib.request.urlretrieve(url, output_path)
            print(f"  ✓ Saved to {output_path}")
            return True
        except Exception:
            continue

    print(f"  ✗ Not found in AlphaFold DB")
    return False


def main():
    """Download all polymerase structures."""
    print("=" * 60)
    print("Downloading AlphaFold Structures")
    print("=" * 60 + "\n")

    success = 0
    for name, uniprot_id in POLYMERASES.items():
        if download_alphafold_pdb(uniprot_id, name):
            success += 1

    print(f"\nDownloaded {success}/{len(POLYMERASES)} structures to {PDB_DIR}/")


if __name__ == "__main__":
    main()

