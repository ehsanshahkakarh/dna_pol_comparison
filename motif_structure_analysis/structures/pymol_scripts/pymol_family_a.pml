# AI-GENERATED SCRIPT
# PyMOL script to visualize Family A DNA polymerases with motif annotations
# Run in PyMOL: File > Run Script > select this file

# Load structures (relative to pymol_scripts directory)
load ../pdb_files/Taq_AF.pdb, Taq
load ../pdb_files/Tth_AF.pdb, Tth
load ../pdb_files/Ecoli_polA_AF.pdb, Ecoli_polA

# Hide everything, show cartoon
hide all
show cartoon

# Color schemes for motifs
set_color motif_A, [0.2, 0.6, 1.0]         # Blue - MotifA
set_color motif_B, [0.2, 0.8, 0.4]         # Green - MotifB
set_color motif_C, [1.0, 0.9, 0.0]         # Yellow - MotifC
set_color exo_domain, [1.0, 0.3, 0.3]      # Red - Exonuclease

# Base colors
color salmon, Taq
color palecyan, Tth
color paleyellow, Ecoli_polA

# ============================================================
# E. coli polA motif annotations
# ============================================================
# MotifA: 388-394
select Ecoli_MotifA, Ecoli_polA and resi 388-394
color motif_A, Ecoli_MotifA
show sticks, Ecoli_MotifA

# 3'-5' Exonuclease domain (N-terminal, ~1-300)
select Ecoli_Exo, Ecoli_polA and resi 1-300
color exo_domain, Ecoli_Exo

# ============================================================
# Taq motif annotations
# ============================================================
# MotifB: 709-718
select Taq_MotifB, Taq and resi 709-718
color motif_B, Taq_MotifB
show sticks, Taq_MotifB

# 5'-3' Exonuclease domain (N-terminal)
select Taq_5_3_Exo, Taq and resi 1-290
color exo_domain, Taq_5_3_Exo

# ============================================================
# Tth motif annotations  
# ============================================================
# MotifB: 711-720
select Tth_MotifB, Tth and resi 711-720
color motif_B, Tth_MotifB
show sticks, Tth_MotifB

# 5'-3' Exonuclease domain
select Tth_5_3_Exo, Tth and resi 1-290
color exo_domain, Tth_5_3_Exo

# ============================================================
# Display settings
# ============================================================
bg_color white
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set antialias, 2

# Labels for key features
# label Taq and resi 709 and name CA, "MotifB"

center all
zoom all
orient

print "Family A polymerases loaded"
print "Note: Taq/Tth lack 3'-5' exonuclease (no proofreading)"
print "E. coli polA has both 5'-3' and 3'-5' exonuclease domains"

