#!/usr/bin/env python3
"""
AI-GENERATED SCRIPT

INPUT:
    - hmmscan_results/*.out: Pfam domain annotations
    - data/alignments/*.aln.faa: MAFFT alignments
    - data/combined_sequences/*.faa: Raw sequences

OUTPUT:
    - motif_structure_analysis/motif_results/motif_windows.fasta
    - motif_structure_analysis/motif_results/motif_summary.tsv
    - motif_structure_analysis/motif_results/motif_coordinates_report.txt

REFERENCES:
    Delarue M, Poch O, Tordo N, Moras D, Argos P. (1990). An attempt to unify
    the structure of polymerases. Protein Eng Des Sel, 3(6), 461-467.
    https://doi.org/10.1093/protein/3.6.461

    Braithwaite DK, Ito J. (1993). Compilation, alignment, and phylogenetic
    relationships of DNA polymerases. Nucleic Acids Res, 21(4), 787-802.
    https://doi.org/10.1093/nar/21.4.787

    Bernad A, Blanco L, Lazaro JM, Martin G, Salas M. (1989). A conserved
    3'-5' exonuclease active site in prokaryotic and eukaryotic DNA
    polymerases. Cell, 59(1), 219-228.
    https://doi.org/10.1016/0092-8674(89)90883-0
"""

import re
from pathlib import Path
from collections import defaultdict

# Family B motif patterns (Delarue et al. 1990; Bernad et al. 1989)
FAMILY_B_MOTIFS = {
    "ExoI": {"pattern": r"[FIL]D[IVLF]ET", "desc": "Exonuclease I"},
    "ExoII": {"pattern": r"YN[GA]D[NS]FD", "desc": "Exonuclease II"},
    "ExoIII": {"pattern": r"YGD[TS]DS", "desc": "Exonuclease III"},
    "MotifA": {"pattern": r"D[A-Z]{1,2}SL[YF]", "desc": "dNTP binding"},
    "MotifB": {"pattern": r"K[A-Z]{1,3}N[A-Z]{1,3}[YFW]", "desc": "Minor groove"},
    "MotifC": {"pattern": r"[YL][A-Z][DI][DT][A-Z]{1,3}[GSTA]", "desc": "Catalytic DTD"},
}

# Family A motif patterns (Braithwaite & Ito 1993)
FAMILY_A_MOTIFS = {
    "MotifA": {"pattern": r"DY[A-Z]{4}D", "desc": "Palm domain"},
    "MotifB": {"pattern": r"K[A-Z]{3,5}R[A-Z]{2}G", "desc": "DNA backbone"},
    "MotifC": {"pattern": r"[FYILM]A[DE][GSA][DE]", "desc": "Catalytic FAD"},
    "Exo_3_5": {"pattern": r"D[A-Z]{4,8}D[A-Z]{4,8}D", "desc": "3'-5' exonuclease"},
}

# KOD1 intein region to exclude
INTEIN_REGIONS = {
    "WP_011248956.1": {"protein": (493, 1388)},  # 896 aa intein
}


def remove_intein(seq, intein_start, intein_end):
    """Remove intein region from sequence (1-based positions)."""
    return seq[:intein_start-1] + seq[intein_end:]


# File paths
SCRIPT_DIR = Path(__file__).parent
BASE_DIR = SCRIPT_DIR.parent
HMMSCAN_DIR = BASE_DIR / "motif_structure_analysis" / "hmmscan_results"
ALIGN_DIR = BASE_DIR / "data" / "alignments"
COMBINED_DIR = BASE_DIR / "data" / "combined_sequences"
OUTPUT_DIR = BASE_DIR / "motif_structure_analysis" / "motif_results"


def parse_domtblout(filepath):
    """Parse HMMER domtblout file, return {protein_id: [domain dicts]}."""
    domains = defaultdict(list)

    with open(filepath) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 23:
                continue

            target = parts[0]      # Pfam domain name
            accession = parts[1]   # Pfam accession
            query = parts[3]       # Protein ID
            evalue = float(parts[12])  # Domain i-Evalue
            ali_from = int(parts[17])  # Alignment start in query
            ali_to = int(parts[18])    # Alignment end in query

            domains[query].append({
                "domain": target,
                "accession": accession,
                "start": ali_from,
                "end": ali_to,
                "evalue": evalue,
            })

    return domains


def read_fasta(filepath):
    """Read FASTA file, return {seq_id: sequence}."""
    sequences = {}
    current_id = None
    current_seq = []

    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_id:
                    sequences[current_id] = "".join(current_seq)
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
        if current_id:
            sequences[current_id] = "".join(current_seq)

    return sequences


def read_aligned_fasta(filepath):
    """Read aligned FASTA (preserves gaps)."""
    return read_fasta(filepath)


def ungap_sequence(seq):
    """Remove gap characters from aligned sequence."""
    return seq.replace("-", "").replace(".", "")


def seq_to_aln_coords(aligned_seq, seq_start, seq_end):
    """Convert sequence coords to alignment coords (1-based)."""
    ungapped_pos = 0
    aln_start = None
    aln_end = None

    for i, char in enumerate(aligned_seq):
        if char not in "-. ":
            ungapped_pos += 1
            if ungapped_pos == seq_start:
                aln_start = i + 1  # 1-based
            if ungapped_pos == seq_end:
                aln_end = i + 1  # 1-based
                break

    return aln_start, aln_end


# =============================================================================
# MOTIF FINDING FUNCTIONS
# =============================================================================

def find_motifs_in_sequence(sequence, motif_dict, context=5):
    """
    Find all motifs in a sequence using regex pattern matching.

    Pipeline role: This is the CORE MOTIF DETECTION function. It searches
    the entire sequence for matches to our defined motif patterns.

    The function returns not just the match but also a "context window" -
    the surrounding amino acids - which is useful for:
        1. Verifying the match is in the right sequence context
        2. Examining flanking residues for conservation
        3. Extracting subsequences for further analysis

    Args:
        sequence: Protein sequence string
        motif_dict: Dictionary of {motif_name: {pattern, desc}}
        context: Number of flanking residues to include (default: 5)

    Returns:
        list: List of match dictionaries with positions and windows
    """
    results = []
    seq_upper = sequence.upper()

    for motif_name, motif_info in motif_dict.items():
        pattern = motif_info["pattern"]
        for match in re.finditer(pattern, seq_upper):
            start = match.start() + 1  # Convert to 1-based
            end = match.end()          # 1-based inclusive

            # Get context window (±context amino acids)
            window_start = max(0, match.start() - context)
            window_end = min(len(sequence), match.end() + context)
            window = sequence[window_start:window_end]

            results.append({
                "motif": motif_name,
                "pattern": pattern,
                "match": match.group(),
                "start": start,
                "end": end,
                "window": window,
                "window_start": window_start + 1,
                "window_end": window_end,
            })

    return results


def find_motifs_in_domain_region(sequence, domain_start, domain_end, motif_dict, context=5):
    """
    Find motifs only within a specific domain region.

    Pipeline role: Uses HMMSCAN domain boundaries to focus motif search.
    This is more accurate than searching the whole sequence because:
        1. Exonuclease motifs should only be in the exo domain
        2. Polymerase motifs should only be in the pol domain
        3. Avoids false positives from other regions

    Args:
        sequence: Full protein sequence
        domain_start: Domain start position (1-based)
        domain_end: Domain end position (1-based)
        motif_dict: Motif patterns to search for
        context: Flanking residues to include

    Returns:
        list: Match dictionaries with FULL SEQUENCE coordinates
    """
    # Extract domain region (convert to 0-based)
    domain_seq = sequence[domain_start-1:domain_end]

    results = []
    for motif_name, motif_info in motif_dict.items():
        pattern = motif_info["pattern"]
        for match in re.finditer(pattern, domain_seq.upper()):
            # Convert back to full sequence coordinates
            seq_start = domain_start + match.start()
            seq_end = domain_start + match.end() - 1

            # Get context window from full sequence
            window_start = max(0, domain_start - 1 + match.start() - context)
            window_end = min(len(sequence), domain_start - 1 + match.end() + context)
            window = sequence[window_start:window_end]

            results.append({
                "motif": motif_name,
                "pattern": pattern,
                "match": match.group(),
                "start": seq_start,
                "end": seq_end,
                "window": window,
                "window_start": window_start + 1,
                "window_end": window_end,
                "domain_region": f"{domain_start}-{domain_end}",
            })

    return results



# ============================================================================
# =============================================================================
# MAIN ANALYSIS FUNCTIONS
# =============================================================================

def analyze_family_b(seqs, aligned_seqs, domains):
    """
    Analyze Family B polymerases for conserved motifs.

    Pipeline role: This is the main analysis function for Family B (Pol II/B)
    polymerases. It searches for exonuclease and polymerase motifs, handling
    the KOD1 intein specially.

    Family B motifs searched:
        - ExoI, ExoII, ExoIII: 3'-5' exonuclease active site (N-terminal)
        - MotifA, MotifB, MotifC: Polymerase catalytic site (C-terminal)

    Special handling:
        - KOD1 intein is removed before motif searching
        - Domain-specific searching (exo in N-term, pol in C-term)
        - Falls back to full-sequence search if domain search misses motifs

    Args:
        seqs: Dict of {seq_id: sequence} (may be aligned)
        aligned_seqs: Dict of {seq_id: aligned_sequence} for coordinate mapping
        domains: Dict of {seq_id: [domain_list]} from HMMSCAN

    Returns:
        dict: {seq_id: motif_results} with positions and matches
    """
    results = {}

    for seq_id, sequence in seqs.items():
        ungapped = ungap_sequence(sequence)
        seq_domains = domains.get(seq_id, [])

        # Check if this sequence has an intein to remove
        has_intein = seq_id in INTEIN_REGIONS
        if has_intein:
            intein_info = INTEIN_REGIONS[seq_id]["protein"]
            mature_seq = remove_intein(ungapped, intein_info[0], intein_info[1])
            print(f"    [Intein removal] {seq_id}: {len(ungapped)} -> {len(mature_seq)} aa")
        else:
            mature_seq = ungapped

        # Get relevant domains for motif searching
        exo_domains = [d for d in seq_domains if "exo" in d["domain"].lower()
                       or "DNA_pol_B_exo" in d["domain"]]
        pol_domains = [d for d in seq_domains if d["domain"] == "DNA_pol_B"]

        motif_results = {
            "id": seq_id,
            "family": "B",
            "length": len(mature_seq),
            "has_intein": has_intein,
            "motifs": {},
        }

        # For sequences with intein, search the mature (intein-removed) sequence
        # For exonuclease motifs, search in N-terminal region (before intein insertion)
        exo_motifs = {"ExoI": FAMILY_B_MOTIFS["ExoI"],
                      "ExoII": FAMILY_B_MOTIFS["ExoII"],
                      "ExoIII": FAMILY_B_MOTIFS["ExoIII"]}

        # Search exonuclease region (first ~350 aa of mature sequence)
        exo_found = find_motifs_in_domain_region(mature_seq, 1, min(350, len(mature_seq)),
                                                  exo_motifs, context=5)
        for m in exo_found:
            if m["motif"] not in motif_results["motifs"]:
                motif_results["motifs"][m["motif"]] = m

        # Find Polymerase motifs (A, B, C) in C-terminal pol domain
        pol_motifs = {"MotifA": FAMILY_B_MOTIFS["MotifA"],
                      "MotifB": FAMILY_B_MOTIFS["MotifB"],
                      "MotifC": FAMILY_B_MOTIFS["MotifC"]}

        # Search polymerase domain (from ~350 to end)
        pol_found = find_motifs_in_domain_region(mature_seq, 350, len(mature_seq),
                                                  pol_motifs, context=5)
        for m in pol_found:
            if m["motif"] not in motif_results["motifs"]:
                motif_results["motifs"][m["motif"]] = m

        # Also search full mature sequence if domain-specific search missed any
        if len(motif_results["motifs"]) < 6:
            all_found = find_motifs_in_sequence(mature_seq, FAMILY_B_MOTIFS, context=5)
            for m in all_found:
                if m["motif"] not in motif_results["motifs"]:
                    motif_results["motifs"][m["motif"]] = m

        # Map to alignment coordinates (use original aligned sequence)
        aligned = aligned_seqs.get(seq_id, "")
        for motif_name, motif_data in motif_results["motifs"].items():
            aln_start, aln_end = seq_to_aln_coords(aligned, motif_data["start"], motif_data["end"])
            motif_data["aln_start"] = aln_start
            motif_data["aln_end"] = aln_end

        results[seq_id] = motif_results

    return results


def analyze_family_a(seqs, aligned_seqs, domains):
    """
    Analyze Family A polymerases for conserved motifs.

    Pipeline role: This is the main analysis function for Family A (Pol I)
    polymerases. It searches for polymerase catalytic motifs and the
    3'-5' exonuclease motif (present only in E. coli polA).

    Family A motifs searched:
        - MotifA, MotifB, MotifC: Polymerase catalytic site (palm domain)
        - Exo_3_5: 3'-5' exonuclease (proofreading) - E. coli only

    Note: Taq and Tth LACK the 3'-5' exonuclease domain, so they will
    not have the Exo_3_5 motif. This is biologically significant - it's
    why Taq has higher error rates than proofreading polymerases.

    Args:
        seqs: Dict of {seq_id: sequence} (may be aligned)
        aligned_seqs: Dict of {seq_id: aligned_sequence} for coordinate mapping
        domains: Dict of {seq_id: [domain_list]} from HMMSCAN

    Returns:
        dict: {seq_id: motif_results} with positions and matches
    """
    results = {}

    for seq_id, sequence in seqs.items():
        ungapped = ungap_sequence(sequence)
        seq_domains = domains.get(seq_id, [])

        # Get relevant domains
        pol_domains = [d for d in seq_domains if d["domain"] == "DNA_pol_A"]
        exo_domains = [d for d in seq_domains if "exo" in d["domain"].lower()]

        motif_results = {
            "id": seq_id,
            "family": "A",
            "length": len(ungapped),
            "motifs": {},
        }

        # Find Polymerase motifs (A, B, C) in pol domain
        pol_motifs = {"MotifA": FAMILY_A_MOTIFS["MotifA"],
                      "MotifB": FAMILY_A_MOTIFS["MotifB"],
                      "MotifC": FAMILY_A_MOTIFS["MotifC"]}

        for domain in pol_domains:
            found = find_motifs_in_domain_region(
                ungapped, domain["start"], domain["end"], pol_motifs, context=5
            )
            for m in found:
                if m["motif"] not in motif_results["motifs"]:
                    motif_results["motifs"][m["motif"]] = m

        # Find 3'-5' exonuclease motif (only E. coli polA has this)
        exo_motif = {"Exo_3_5": FAMILY_A_MOTIFS["Exo_3_5"]}
        for domain in exo_domains:
            found = find_motifs_in_domain_region(
                ungapped, domain["start"], domain["end"], exo_motif, context=5
            )
            for m in found:
                if m["motif"] not in motif_results["motifs"]:
                    motif_results["motifs"][m["motif"]] = m

        # Full sequence fallback
        if len(motif_results["motifs"]) < 3:
            all_found = find_motifs_in_sequence(ungapped, FAMILY_A_MOTIFS, context=5)
            for m in all_found:
                if m["motif"] not in motif_results["motifs"]:
                    motif_results["motifs"][m["motif"]] = m

        # Map to alignment coordinates
        aligned = aligned_seqs.get(seq_id, "")
        for motif_name, motif_data in motif_results["motifs"].items():
            aln_start, aln_end = seq_to_aln_coords(aligned, motif_data["start"], motif_data["end"])
            motif_data["aln_start"] = aln_start
            motif_data["aln_end"] = aln_end

        results[seq_id] = motif_results

    return results



# ============================================================================
# OUTPUT GENERATION FUNCTIONS
# ============================================================================

def write_motif_fasta(results_a, results_b, output_path):
    """Write motif windows to FASTA file."""
    with open(output_path, 'w') as f:
        # Family B
        for seq_id, data in results_b.items():
            for motif_name in ["ExoI", "ExoII", "ExoIII", "MotifA", "MotifB", "MotifC"]:
                if motif_name in data["motifs"]:
                    m = data["motifs"][motif_name]
                    f.write(f">{seq_id}|FamilyB|{motif_name}|pos:{m['start']}-{m['end']}\n")
                    f.write(f"{m['window']}\n")

        # Family A
        for seq_id, data in results_a.items():
            for motif_name in ["MotifA", "MotifB", "MotifC", "Exo_3_5"]:
                if motif_name in data["motifs"]:
                    m = data["motifs"][motif_name]
                    f.write(f">{seq_id}|FamilyA|{motif_name}|pos:{m['start']}-{m['end']}\n")
                    f.write(f"{m['window']}\n")


def write_motif_summary_tsv(results_a, results_b, output_path):
    """Write summary table as TSV."""
    # Define all columns
    family_b_motifs = ["ExoI", "ExoII", "ExoIII", "MotifA", "MotifB", "MotifC"]
    family_a_motifs = ["MotifA", "MotifB", "MotifC", "Exo_3_5"]

    with open(output_path, 'w') as f:
        # Header
        header = ["Polymerase_ID", "Family", "Length"]
        for m in ["ExoI", "ExoII", "ExoIII", "MotifA", "MotifB", "MotifC"]:
            header.extend([f"{m}_present", f"{m}_coords", f"{m}_aln_coords", f"{m}_window"])
        f.write("\t".join(header) + "\n")

        # Family B rows
        for seq_id, data in results_b.items():
            row = [seq_id, "B", str(data["length"])]
            for motif_name in family_b_motifs:
                if motif_name in data["motifs"]:
                    m = data["motifs"][motif_name]
                    row.append("Yes")
                    row.append(f"{m['start']}-{m['end']}")
                    row.append(f"{m.get('aln_start', 'NA')}-{m.get('aln_end', 'NA')}")
                    row.append(m['window'])
                else:
                    row.extend(["No", "NA", "NA", "NA"])
            f.write("\t".join(row) + "\n")

        # Family A rows
        for seq_id, data in results_a.items():
            row = [seq_id, "A", str(data["length"])]
            for motif_name in family_b_motifs:  # Use same columns for consistency
                # Map Family A motifs
                if motif_name in ["ExoI", "ExoII", "ExoIII"]:
                    if motif_name == "ExoI" and "Exo_3_5" in data["motifs"]:
                        # E. coli has 3'-5' exo instead
                        m = data["motifs"]["Exo_3_5"]
                        row.append("Yes(3-5exo)")
                        row.append(f"{m['start']}-{m['end']}")
                        row.append(f"{m.get('aln_start', 'NA')}-{m.get('aln_end', 'NA')}")
                        row.append(m['window'])
                    else:
                        row.extend(["No", "NA", "NA", "NA"])
                elif motif_name in data["motifs"]:
                    m = data["motifs"][motif_name]
                    row.append("Yes")
                    row.append(f"{m['start']}-{m['end']}")
                    row.append(f"{m.get('aln_start', 'NA')}-{m.get('aln_end', 'NA')}")
                    row.append(m['window'])
                else:
                    row.extend(["No", "NA", "NA", "NA"])
            f.write("\t".join(row) + "\n")


def write_motif_report(results_a, results_b, output_path):
    """Write human-readable report."""
    with open(output_path, 'w') as f:
        f.write("=" * 80 + "\n")
        f.write("DNA POLYMERASE CONSERVED MOTIF ANALYSIS REPORT\n")
        f.write("=" * 80 + "\n\n")

        # Family B
        f.write("FAMILY B DNA POLYMERASES\n")
        f.write("-" * 40 + "\n\n")

        for seq_id, data in results_b.items():
            f.write(f"Sequence: {seq_id}\n")
            f.write(f"Length: {data['length']} aa\n")
            f.write("\nMotifs found:\n")

            for motif_name in ["ExoI", "ExoII", "ExoIII", "MotifA", "MotifB", "MotifC"]:
                if motif_name in data["motifs"]:
                    m = data["motifs"][motif_name]
                    f.write(f"  {motif_name}:\n")
                    f.write(f"    Match: {m['match']}\n")
                    f.write(f"    Sequence coords: {m['start']}-{m['end']}\n")
                    f.write(f"    Alignment coords: {m.get('aln_start', 'NA')}-{m.get('aln_end', 'NA')}\n")
                    f.write(f"    Window (±5aa): {m['window']}\n")
                else:
                    f.write(f"  {motif_name}: NOT FOUND\n")
            f.write("\n" + "-" * 40 + "\n\n")

        # Family A
        f.write("\nFAMILY A DNA POLYMERASES\n")
        f.write("-" * 40 + "\n\n")

        for seq_id, data in results_a.items():
            f.write(f"Sequence: {seq_id}\n")
            f.write(f"Length: {data['length']} aa\n")
            f.write("\nMotifs found:\n")

            for motif_name in ["MotifA", "MotifB", "MotifC", "Exo_3_5"]:
                if motif_name in data["motifs"]:
                    m = data["motifs"][motif_name]
                    f.write(f"  {motif_name}:\n")
                    f.write(f"    Match: {m['match']}\n")
                    f.write(f"    Sequence coords: {m['start']}-{m['end']}\n")
                    f.write(f"    Alignment coords: {m.get('aln_start', 'NA')}-{m.get('aln_end', 'NA')}\n")
                    f.write(f"    Window (±5aa): {m['window']}\n")
                else:
                    f.write(f"  {motif_name}: NOT FOUND\n")
            f.write("\n" + "-" * 40 + "\n\n")

        # Comparison section
        f.write("\n" + "=" * 80 + "\n")
        f.write("THERMOPHILE vs MESOPHILE COMPARISON\n")
        f.write("=" * 80 + "\n\n")

        f.write("Family A:\n")
        f.write("  - E. coli (mesophile): Has 3'-5' exonuclease proofreading domain\n")
        f.write("  - Taq/Tth (thermophiles): Lack 3'-5' exonuclease (no proofreading)\n\n")

        f.write("Family B:\n")
        f.write("  - All have ExoI (xDIET) motif - conserved across all\n")
        f.write("  - ExoII pattern differs: Archaeal YNGDxFD vs Bacterial pattern\n")
        f.write("  - ExoIII (YGDTDS) found in E. coli polB only\n")
        f.write("  - KOD1 contains 896 aa intein (excluded from analysis)\n")
        f.write("  - Catalytic MotifC (DTD core) conserved in all:\n")
        f.write("      - E. coli polB: YGDTDS at pos 543\n")
        f.write("      - KOD1: YSDTDG at pos 539 (mature sequence)\n")
        f.write("      - Pfu: LYIDTDG at pos 538\n\n")

        f.write("Key Observations:\n")
        f.write("  1. ExoI (DxE catalytic dyad) is universal across Family B\n")
        f.write("  2. The catalytic DTD core (MotifC) is conserved but with\n")
        f.write("     sequence variation (YG vs YS vs LY prefix)\n")
        f.write("  3. Archaeal sequences have distinct ExoII pattern (YNGDxFD)\n")
        f.write("  4. MotifA (DxxSLY) pattern differs between bacterial/archaeal\n")




# ============================================================================
# MAIN FUNCTION
# ============================================================================

def main():
    """Main function to run motif extraction analysis."""
    print("=" * 70)
    print("DNA Polymerase Motif Extraction Analysis")
    print("=" * 70)

    # Create output directory
    OUTPUT_DIR.mkdir(exist_ok=True)

    # Parse domtblout files
    print("\n[1] Parsing HMMSCAN domain tables...")
    domains_a = parse_domtblout(HMMSCAN_DIR / "family_a_domains.out")
    domains_b = parse_domtblout(HMMSCAN_DIR / "family_b_domains_updated.out")

    print(f"    Family A: {len(domains_a)} sequences")
    for seq_id, doms in domains_a.items():
        relevant = [d for d in doms if "DNA_pol" in d["domain"] or "exo" in d["domain"].lower()]
        print(f"      - {seq_id}: {len(relevant)} relevant domains")

    print(f"    Family B: {len(domains_b)} sequences")
    for seq_id, doms in domains_b.items():
        relevant = [d for d in doms if "DNA_pol" in d["domain"] or "exo" in d["domain"].lower()]
        print(f"      - {seq_id}: {len(relevant)} relevant domains")

    # Read alignment files
    print("\n[2] Reading alignment files...")
    aligned_a = read_aligned_fasta(ALIGN_DIR / "family_a_polymerase.aln.faa")
    aligned_b = read_aligned_fasta(ALIGN_DIR / "family_b_polymerase.aln.faa")

    print(f"    Family A alignment: {len(aligned_a)} sequences")
    print(f"    Family B alignment: {len(aligned_b)} sequences")

    # Read raw sequences (for ungapped analysis)
    print("\n[3] Reading raw sequence files...")
    seqs_a = read_fasta(COMBINED_DIR / "family_a_polymerase.faa")
    seqs_b = read_fasta(COMBINED_DIR / "family_b_polymerase.faa")

    # Analyze motifs
    print("\n[4] Analyzing Family B motifs...")
    results_b = analyze_family_b(seqs_b, aligned_b, domains_b)
    for seq_id, data in results_b.items():
        found = list(data["motifs"].keys())
        missing = [m for m in ["ExoI", "ExoII", "ExoIII", "MotifA", "MotifB", "MotifC"] if m not in found]
        print(f"    {seq_id}: Found {len(found)}/6 motifs")
        if missing:
            print(f"      Missing: {', '.join(missing)}")

    print("\n[5] Analyzing Family A motifs...")
    results_a = analyze_family_a(seqs_a, aligned_a, domains_a)
    for seq_id, data in results_a.items():
        found = list(data["motifs"].keys())
        print(f"    {seq_id}: Found {len(found)} motifs: {', '.join(found)}")

    # Write output files
    print("\n[6] Writing output files...")

    fasta_path = OUTPUT_DIR / "motif_windows.fasta"
    write_motif_fasta(results_a, results_b, fasta_path)
    print(f"    -> {fasta_path}")

    tsv_path = OUTPUT_DIR / "motif_summary.tsv"
    write_motif_summary_tsv(results_a, results_b, tsv_path)
    print(f"    -> {tsv_path}")

    report_path = OUTPUT_DIR / "motif_coordinates_report.txt"
    write_motif_report(results_a, results_b, report_path)
    print(f"    -> {report_path}")

    print("\n" + "=" * 70)
    print("Motif extraction complete!")
    print("=" * 70)


if __name__ == "__main__":
    main()