# DNA Polymerase Thermostability & Fidelity Analysis

Comparative analysis of DNA polymerases across thermal adaptation groups to identify compositional and structural features associated with thermostability and fidelity.

## Organisms Analyzed

| Polymerase | Organism | Family | OGT (°C) | Thermal Group |
|------------|----------|--------|----------|---------------|
| Ecoli_polA | *Escherichia coli* | A | 37 | Mesophile |
| Ecoli_polB | *Escherichia coli* | B | 37 | Mesophile |
| Taq | *Thermus aquaticus* | A | 72 | Thermophile |
| Tth | *Thermus thermophilus* | A | 68 | Thermophile |
| KOD1 | *Thermococcus kodakarensis* | B | 85 | Hyperthermophile |
| Pfu | *Pyrococcus furiosus* | B | 100 | Hyperthermophile |

---

## Pipeline Overview

```
┌─────────────────────────────────────────────────────────────────────────────┐
│                           DATA ACQUISITION                                   │
│                                                                             │
│   NCBI Genome Downloads              UniProt/AlphaFold                      │
│         ↓                                  ↓                                │
│   ┌─────────────┐                   ┌──────────────┐                        │
│   │ .fna / .faa │                   │  .pdb files  │                        │
│   └──────┬──────┘                   └──────┬───────┘                        │
└──────────┼─────────────────────────────────┼────────────────────────────────┘
           ↓                                 ↓
┌──────────────────────────────┐   ┌─────────────────────────────────────────┐
│     SEQUENCE EXTRACTION      │   │         STRUCTURE PIPELINE              │
│                              │   │                                         │
│  extract_dna_pols.py         │   │  download_alphafold.py                  │
│  extract_dna_pols_protein.py │   │         ↓                               │
│         ↓                    │   │  hmmscan (Pfam-A)                       │
│  family_a_combine.py         │   │         ↓                               │
│  family_b_combine.py         │   │  motif_extraction.py ──→ motif_summary  │
│         ↓                    │   │         ↓                               │
│  ┌─────────────┐             │   │  pymol_family_a.pml                     │
│  │ MAFFT align │             │   │  pymol_family_b.pml                     │
│  └──────┬──────┘             │   │                                         │
└─────────┼────────────────────┘   └─────────────────────────────────────────┘
          ↓
┌─────────────────────────────────────────────────────────────────────────────┐
│                       COMPOSITIONAL ANALYSIS                                 │
│                                                                             │
│  compositional_analysis.py                                                  │
│         ↓                                                                   │
│  ┌─────────────────────────────────────────────────────────────────────┐    │
│  │  polymerase_composition_full.csv    thermostability_residues.csv    │    │
│  └─────────────────────────────────────────────────────────────────────┘    │
│         ↓                                                                   │
│  DNApol_comprehensive_data.csv (merged with literature values)              │
│                                                                             │
└─────────────────────────────────────────────────────────────────────────────┘
          ↓
┌─────────────────────────────────────────────────────────────────────────────┐
│                          VISUALIZATION & STATISTICS                          │
│                                                                             │
│  R Scripts:                                                                 │
│    figure1_compositional_barplot.R  ──→  Grouped barplots                   │
│    figure2_thermostability_scatter.R ──→  Correlation plots                 │
│    regression_analysis.R            ──→  Ridge regression                   │
│                                                                             │
│  PyMOL Scripts:                                                             │
│    pymol_family_a.pml  ──→  Structure visualization with motif colors       │
│    pymol_family_b.pml  ──→  Structure visualization with motif colors       │
│                                                                             │
└─────────────────────────────────────────────────────────────────────────────┘
```

---

## File Structure

```
DNA_POL/
├── README.md
├── DNApol_comprehensive_data.csv          # [Manual] Master data table
│
├── data/
│   ├── raw_sequences/                     # [Manual] NCBI downloads
│   │   ├── Ecoli/
│   │   ├── KOD1/
│   │   ├── Pfu/
│   │   ├── Taq/
│   │   └── Tth/
│   ├── combined_sequences/                # [Script output]
│   │   ├── family_a_polymerase.faa/.fna
│   │   ├── family_b_polymerase.faa/.fna
│   │   └── polymerase_all.faa/.fna
│   └── alignments/                        # [MAFFT output]
│       ├── family_a_polymerase.aln.faa
│       ├── family_b_polymerase.aln.faa
│       └── polymerase_all.aln.fasta
│
├── py_congregation/                       # Python scripts
│   ├── extract_dna_pols.py                # [Manual]
│   ├── extract_dna_pols_protein.py        # [Manual]
│   ├── family_a_combine.py                # [Manual]
│   ├── family_b_combine.py                # [Manual]
│   ├── download_alphafold.py              # [Manual]
│   ├── compositional_analysis.py          # [AI-Generated]
│   └── motif_extraction.py                # [AI-Generated]
│
├── compositional_analysis/
│   └── results/                           # [Script output]
│       ├── polymerase_composition_full.csv
│       ├── thermostability_residues.csv
│       └── thermostability_summary.csv
│
├── motif_structure_analysis/
│   ├── hmmscan_results/                   # [hmmscan output]
│   │   ├── family_a_domains.out
│   │   └── family_b_domains.out
│   ├── motif_results/                     # [Script output]
│   │   ├── motif_summary.tsv
│   │   ├── motif_windows.fasta
│   │   └── motif_coordinates_report.txt
│   └── structures/
│       ├── pdb_files/                     # [AlphaFold downloads]
│       │   ├── Ecoli_polA_AF.pdb
│       │   ├── Ecoli_polB_AF.pdb
│       │   ├── Taq_AF.pdb
│       │   ├── Tth_AF.pdb
│       │   ├── KOD1_AF.pdb
│       │   └── Pfu_AF.pdb
│       └── pymol_scripts/
│           ├── pymol_family_a.pml         # [AI-Generated]
│           └── pymol_family_b.pml         # [AI-Generated]
│
├── visualization/
│   ├── family_a_legend.xlsx               # [AI-Generated]
│   ├── family_b_legend.xlsx               # [AI-Generated]
│   └── R_scripts/
│       ├── figure1_compositional_barplot.R    # [AI-Generated]
│       ├── figure2_thermostability_scatter.R  # [AI-Generated]
│       ├── regression_analysis.R              # [AI-Generated]
│       └── *.pdf, *.png                       # [Script output]
│
└── datasets_test/                         # [Manual] Test data
```

---

## Generation Labels

| Label | Description |
|-------|-------------|
| `[Manual]` | Personally created/curated |
| `[AI-Generated]` | Generated with AI assistance (Claude/Augment) |
| `[Script output]` | Generated by running pipeline scripts |
| `[MAFFT output]` | Generated by MAFFT alignment |
| `[hmmscan output]` | Generated by HMMER hmmscan |
| `[AlphaFold downloads]` | Downloaded from EBI AlphaFold database |

---

## AI-Generated Files Summary

**Python Scripts:**
- `py_congregation/compositional_analysis.py`
- `py_congregation/motif_extraction.py`

**R Scripts:**
- `visualization/R_scripts/figure1_compositional_barplot.R`
- `visualization/R_scripts/figure2_thermostability_scatter.R`
- `visualization/R_scripts/regression_analysis.R`

**PyMOL Scripts:**
- `motif_structure_analysis/structures/pymol_scripts/pymol_family_a.pml`
- `motif_structure_analysis/structures/pymol_scripts/pymol_family_b.pml`

**Data Files:**
- `visualization/family_a_legend.xlsx`
- `visualization/family_b_legend.xlsx`

---

## Dependencies

**Python:** pandas, openpyxl, biopython  
**R:** ggplot2, dplyr, tidyr, glmnet  
**External:** MAFFT, HMMER (hmmscan), PyMOL, Pfam-A.hmm database

