#!/usr/bin/env python3
"""
AI-GENERATED SCRIPT

Compositional Analysis of DNA Polymerases
==========================================

PIPELINE ROLE:
    This script is part of the Compositional Analysis pipeline. It analyzes
    amino acid and nucleotide composition of DNA polymerase sequences to
    identify signatures that correlate with thermostability.

PIPELINE POSITION:
    1. preprocessing/ scripts extract and combine sequences
    2. --> THIS SCRIPT analyzes composition of those sequences <--
    3. Results are used to compare thermophile vs mesophile adaptations

INPUT:
    - Raw sequences from data/raw_sequences/{organism}/*.faa (protein)
    - Raw sequences from data/raw_sequences/{organism}/*.fna (CDS)

OUTPUT (to compositional_analysis/results/):
    - polymerase_composition_full.csv: General amino acid properties
    - thermostability_residues.csv: Thermostability-specific residue analysis
    - thermostability_summary.csv: Summary statistics

KEY BIOLOGICAL CONTEXT:
    Thermophilic organisms (Taq, Tth, KOD1, Pfu) have adapted their proteins
    for stability at high temperatures through:
    - Increased charged residues (salt bridges)
    - Higher Arg/Lys ratio (Arg forms more stable bridges)
    - Reduced Cys content (oxidation-sensitive)
    - Increased aliphatic index (hydrophobic packing)
"""

from collections import Counter
from pathlib import Path
import csv


# =============================================================================
# SEQUENCE I/O FUNCTIONS
# =============================================================================

def read_seq(path):
    """
    Read a FASTA file and return the sequence as a single string.

    Pipeline role: Used to load individual polymerase sequences for analysis.
    Handles both protein (.faa) and nucleotide (.fna) FASTA files.

    Args:
        path: Path to FASTA file

    Returns:
        str: Concatenated sequence (header lines excluded)
    """
    seq = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                continue
            seq.append(line.strip())
    return "".join(seq)


# =============================================================================
# NUCLEOTIDE ANALYSIS FUNCTIONS
# =============================================================================

def gc_content(seq):
    """
    Calculate GC content percentage of a nucleotide sequence.

    Pipeline role: GC content correlates with thermostability at DNA level.
    Thermophiles often have higher GC content for more stable base pairing.

    Args:
        seq: Nucleotide sequence string

    Returns:
        float: GC percentage (0-100)
    """
    s = seq.upper()
    gc = s.count("G") + s.count("C")
    atgc = sum(s.count(b) for b in "ATGC")
    return 100 * gc / atgc if atgc else 0.0


# =============================================================================
# AMINO ACID COMPOSITION FUNCTIONS
# =============================================================================

def aa_fractions(seq):
    """
    Calculate amino acid composition fractions by chemical property.

    Pipeline role: Provides general compositional profile for comparing
    thermophile vs mesophile polymerases. Higher charged fractions often
    correlate with thermostability (salt bridge networks).

    Residue groupings:
        - Charged (D,E,K,R,H): Can form ionic interactions
        - Positive (K,R,H): Cationic residues
        - Negative (D,E): Anionic residues
        - Polar (S,T,N,Q,Y,W): H-bonding capable
        - Hydrophobic (A,V,L,I,M,F,W,P): Core packing
        - Aromatic (F,Y,W): π-stacking interactions
        - Small (A,G,S,T,P): Conformational flexibility

    Args:
        seq: Protein sequence string

    Returns:
        dict: Fraction (0-1) for each residue category
    """
    s = seq.upper()
    counts = Counter(s)
    total = sum(counts.values()) or 1

    charged = sum(counts[a] for a in "DEKRH")
    pos_charged = sum(counts[a] for a in "KRH")
    neg_charged = sum(counts[a] for a in "DE")
    polar = sum(counts[a] for a in "STNQYW")
    hydroph = sum(counts[a] for a in "AVLIMFWP")
    aromatic = sum(counts[a] for a in "FYW")
    small = sum(counts[a] for a in "AGSTP")

    return {
        "charged_frac": charged / total,
        "pos_charged_frac": pos_charged / total,
        "neg_charged_frac": neg_charged / total,
        "polar_frac": polar / total,
        "hydrophobic_frac": hydroph / total,
        "aromatic_frac": aromatic / total,
        "small_frac": small / total,
    }

# =============================================================================
# THERMOSTABILITY ANALYSIS FUNCTIONS
# =============================================================================

def thermostability_residues(seq):
    """
    Analyze residues specifically associated with protein thermostability.

    Pipeline role: This is the CORE FUNCTION for thermostability analysis.
    It quantifies residue types known to contribute to thermal stability,
    enabling comparison between thermophilic and mesophilic polymerases.

    Biological basis for each category:

    HYDROPHOBIC CORE (V, I, L, A):
        - Form the protein's hydrophobic core through aliphatic side chains
        - Tighter packing increases van der Waals contacts
        - Higher VILA content = higher aliphatic index = more thermostable

    CHARGED NETWORKS (K, R, E, D):
        - Form salt bridges (ionic interactions) that stabilize structure
        - Salt bridges become MORE stabilizing at high temperatures
        - Hallmark of hyperthermophilic proteins

    AROMATICS (F, Y, W):
        - π-stacking interactions between aromatic rings
        - Contribute to core packing and structural rigidity

    RIGIDITY (P - Proline):
        - Restricts backbone conformational flexibility
        - Stabilizes loops and turns
        - Often increased in thermophiles

    FLEXIBILITY (G - Glycine):
        - Most flexible amino acid (no side chain)
        - Too much glycine destabilizes proteins at high temps
        - Often REDUCED in thermophiles

    SENSITIVE (C - Cysteine):
        - Prone to oxidation at high temperatures
        - Typically LOW in thermophilic proteins

    Arg/(Arg+Lys) RATIO:
        - Arginine forms more stable salt bridges than lysine
        - Higher ratio correlates with thermostability
        - Arg's guanidinium group has better H-bonding geometry

    Args:
        seq: Protein sequence string

    Returns:
        dict: Percentage and ratio values for thermostability indicators
    """
    s = seq.upper()
    counts = Counter(s)
    total = sum(counts.values()) or 1

    # Category totals
    hydrophobic_core = sum(counts[a] for a in "VILA")
    charged_network = sum(counts[a] for a in "KRED")
    aromatics = sum(counts[a] for a in "FYW")

    return {
        # Hydrophobic core residues (V, I, L, A)
        "V_pct": 100 * counts["V"] / total,
        "I_pct": 100 * counts["I"] / total,
        "L_pct": 100 * counts["L"] / total,
        "A_pct": 100 * counts["A"] / total,
        "VILA_total_pct": 100 * hydrophobic_core / total,

        # Charged network residues (K, R, E, D)
        "K_pct": 100 * counts["K"] / total,
        "R_pct": 100 * counts["R"] / total,
        "E_pct": 100 * counts["E"] / total,
        "D_pct": 100 * counts["D"] / total,
        "KRED_total_pct": 100 * charged_network / total,

        # Aromatic residues (F, Y, W)
        "F_pct": 100 * counts["F"] / total,
        "Y_pct": 100 * counts["Y"] / total,
        "W_pct": 100 * counts["W"] / total,
        "FYW_total_pct": 100 * aromatics / total,

        # Rigidity (P)
        "P_pct": 100 * counts["P"] / total,

        # Flexibility (G) - too much is bad for thermostability
        "G_pct": 100 * counts["G"] / total,

        # Sensitive residues (C) - low in thermophiles
        "C_pct": 100 * counts["C"] / total,

        # Arg/(Arg+Lys) ratio - higher in thermophiles
        "Arg_Lys_ratio": counts["R"] / (counts["R"] + counts["K"]) if (counts["R"] + counts["K"]) > 0 else 0,
    }


def aliphatic_index(seq):
    """
    Calculate the aliphatic index of a protein sequence.

    Pipeline role: Aliphatic index is a well-established metric for
    predicting thermostability. Higher values indicate proteins that
    are more likely to be stable at high temperatures.

    Formula: AI = 100 * (Ala + 2.9*Val + 3.9*(Ile + Leu))

    The coefficients (2.9, 3.9) reflect the relative volume of
    aliphatic side chains compared to alanine.

    Reference values:
        - Mesophilic proteins: typically 65-85
        - Thermophilic proteins: typically 85-110+

    Args:
        seq: Protein sequence string

    Returns:
        float: Aliphatic index value
    """
    s = seq.upper()
    L = len(s) or 1
    ala = s.count("A") / L
    val = s.count("V") / L
    ile = s.count("I") / L
    leu = s.count("L") / L
    return 100 * (ala + 2.9 * val + 3.9 * (ile + leu))


# =============================================================================
# UTILITY FUNCTIONS
# =============================================================================

def protein_length(seq):
    """Return protein length excluding stop codon marker (*)."""
    return len(seq.upper().replace("*", ""))


def cds_length(seq):
    """Return CDS (coding sequence) length in nucleotides."""
    return len(seq.upper())


def remove_intein(seq, intein_start, intein_end):
    """
    Remove intein region from sequence.

    Pipeline role: KOD1 DNA polymerase contains a 896 aa intein insertion
    that must be excluded from analysis to get the mature enzyme composition.

    Args:
        seq: Full sequence string
        intein_start: Start position (1-based, inclusive)
        intein_end: End position (1-based, inclusive)

    Returns:
        str: Sequence with intein removed (extein-1 + extein-2)
    """
    # Convert to 0-based indexing
    return seq[:intein_start-1] + seq[intein_end:]


# =============================================================================
# POLYMERASE DEFINITIONS
# =============================================================================
# Each entry: (organism_dir, protein_file, cds_file, family)
#
# Family A (DNA Pol I type): Single-subunit, 5'-3' and sometimes 3'-5' exonuclease
#   - Ecoli PolA: Mesophile reference
#   - Taq: Thermophile, lacks 3'-5' exonuclease (no proofreading)
#   - Tth: Thermophile, lacks 3'-5' exonuclease
#
# Family B (DNA Pol II/B type): Replicative polymerase, 3'-5' exonuclease
#   - Ecoli PolB: Mesophile reference
#   - KOD1: Hyperthermophile (Thermococcus kodakarensis), has intein
#   - Pfu: Hyperthermophile (Pyrococcus furiosus), high-fidelity

POLYMERASES = {
    "Ecoli_PolA": ("Ecoli", "Ecoli_dna_polA.faa", "Ecoli_dna_polA.fna", "A"),
    "Ecoli_PolB": ("Ecoli", "Ecoli_dna_polB.faa", "Ecoli_dna_polB.fna", "B"),
    "Taq": ("Taq", "Taq_dna_pol.faa", "Taq_dna_pol.fna", "A"),
    "Tth": ("Tth", "Tth_dna_pol.faa", "Tth_dna_pol.fna", "A"),
    "KOD1": ("KOD1", "KOD1_dna_pol.faa", "KOD1_dna_pol.fna", "B"),
    "Pfu": ("Pfu", "Pfu_dna_pol.faa", "Pfu_dna_pol.fna", "B"),
}

# Intein regions to exclude (1-based positions, inclusive)
# KOD1 has a self-splicing intein that must be removed to analyze the mature enzyme
INTEIN_REGIONS = {
    "KOD1": {
        "protein": (493, 1388),  # 896 aa intein insertion
        "cds": (1477, 4164),     # Corresponding nucleotide positions
    }
}


# =============================================================================
# OUTPUT FUNCTIONS
# =============================================================================

def write_csv(filepath, rows, fieldnames):
    """
    Write analysis results to CSV file.

    Pipeline role: Saves compositional data for downstream analysis,
    visualization, or import into statistical software.
    """
    with open(filepath, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def print_table(rows, fieldnames):
    """
    Print a formatted table to console.

    Pipeline role: Provides immediate visual feedback during analysis,
    allowing quick comparison of polymerase properties.
    """
    widths = {f: max(len(f), max(len(str(r.get(f, ""))) for r in rows)) for f in fieldnames}
    header = " | ".join(f.ljust(widths[f]) for f in fieldnames)
    print(header)
    print("-" * len(header))
    for row in rows:
        print(" | ".join(str(row.get(f, "")).ljust(widths[f]) for f in fieldnames))


# =============================================================================
# MAIN PIPELINE FUNCTION
# =============================================================================

def main():
    """
    Main entry point for compositional analysis pipeline.

    Pipeline workflow:
        1. Load protein and CDS sequences for each polymerase
        2. Handle intein removal where necessary (KOD1)
        3. Calculate amino acid fractions and thermostability metrics
        4. Generate output CSV files and console summary

    Outputs generated:
        - polymerase_composition_full.csv: General properties
        - thermostability_residues.csv: Detailed thermostability metrics
    """
    base_dir = Path(__file__).parent.parent.parent  # DNA_POL root
    seqs_dir = base_dir / "data" / "raw_sequences"
    output_dir = Path(__file__).parent.parent / "results"
    output_dir.mkdir(exist_ok=True)

    print("=" * 70)
    print("Compositional Analysis of DNA Polymerases")
    print("=" * 70)

    rows = []
    thermo_rows = []
    fieldnames = ["Polymerase", "Family", "Protein_Length_aa", "CDS_Length_bp",
                  "GC_percent", "Aliphatic_Index", "charged_frac", "pos_charged_frac",
                  "neg_charged_frac", "polar_frac", "hydrophobic_frac", "aromatic_frac", "small_frac"]

    for name, (org_dir, prot_file, cds_file, family) in POLYMERASES.items():
        prot_path = seqs_dir / org_dir / prot_file
        cds_path = seqs_dir / org_dir / cds_file

        if not prot_path.exists() or not cds_path.exists():
            print(f"  WARNING: Files not found for {name}")
            continue

        prot = read_seq(prot_path)
        cds = read_seq(cds_path)

        # Check if this sequence has an intein to exclude
        intein_excluded = False
        if name in INTEIN_REGIONS:
            intein = INTEIN_REGIONS[name]
            prot_start, prot_end = intein["protein"]
            cds_start, cds_end = intein["cds"]
            prot = remove_intein(prot, prot_start, prot_end)
            cds = remove_intein(cds, cds_start, cds_end)
            intein_excluded = True
            print(f"  Analyzing: {name} (Family {family}) [intein excluded: {prot_end - prot_start + 1} aa]")
        else:
            print(f"  Analyzing: {name} (Family {family})")

        aa = aa_fractions(prot)
        thermo = thermostability_residues(prot)

        row = {
            "Polymerase": name,
            "Family": family,
            "Protein_Length_aa": protein_length(prot),
            "CDS_Length_bp": cds_length(cds),
            "GC_percent": round(gc_content(cds), 2),
            "Aliphatic_Index": round(aliphatic_index(prot), 2),
            **{k: round(v, 4) for k, v in aa.items()}
        }
        rows.append(row)

        # Thermostability row
        thermo_row = {
            "Polymerase": name,
            "Family": family,
            "Length_aa": protein_length(prot),
            **{k: round(v, 2) for k, v in thermo.items()}
        }
        thermo_rows.append(thermo_row)

    # Save full results
    full_csv = output_dir / "polymerase_composition_full.csv"
    write_csv(full_csv, rows, fieldnames)
    print(f"\n  -> Saved: {full_csv}")

    # Save thermostability analysis
    thermo_fieldnames = ["Polymerase", "Family", "Length_aa",
                         "V_pct", "I_pct", "L_pct", "A_pct", "VILA_total_pct",
                         "K_pct", "R_pct", "E_pct", "D_pct", "KRED_total_pct",
                         "F_pct", "Y_pct", "W_pct", "FYW_total_pct",
                         "P_pct", "G_pct", "C_pct", "Arg_Lys_ratio"]
    thermo_csv = output_dir / "thermostability_residues.csv"
    write_csv(thermo_csv, thermo_rows, thermo_fieldnames)
    print(f"  -> Saved: {thermo_csv}")

    # Print results
    print("\n" + "=" * 70)
    print("Results Summary")
    print("=" * 70)
    print_table(rows, fieldnames)

    # Print thermostability analysis
    print("\n" + "=" * 70)
    print("Thermostability Residue Analysis (%)")
    print("=" * 70)
    print_table(thermo_rows, thermo_fieldnames)

    print("\n" + "=" * 70)
    print("Compositional analysis complete!")
    print("=" * 70)

if __name__ == "__main__":
    main()

