# AI-GENERATED SCRIPT
# PyMOL script to visualize Family B DNA polymerases with motif annotations
# Run in PyMOL: File > Run Script > select this file
# Or: pymol -r pymol_family_b.pml

# Load structures (relative to pymol_scripts directory)
load ../pdb_files/Pfu_AF.pdb, Pfu
load ../pdb_files/KOD1_AF.pdb, KOD1
load ../pdb_files/Ecoli_polB_AF.pdb, Ecoli_polB

# Hide everything, show cartoon
hide all
show cartoon

# Color schemes
set_color motif_exoI, [1.0, 0.3, 0.3]      # Red - ExoI
set_color motif_exoII, [1.0, 0.6, 0.2]     # Orange - ExoII  
set_color motif_exoIII, [0.8, 0.4, 0.1]    # Brown - ExoIII
set_color motif_A, [0.2, 0.6, 1.0]         # Blue - MotifA
set_color motif_B, [0.2, 0.8, 0.4]         # Green - MotifB
set_color motif_C, [1.0, 0.9, 0.0]         # Yellow - MotifC (catalytic)

# Base colors for each protein
color palegreen, Pfu
color lightblue, KOD1
color lightorange, Ecoli_polB

# ============================================================
# Pfu motif annotations (coordinates from motif_summary.tsv)
# ============================================================
# ExoI: 140-144
select Pfu_ExoI, Pfu and resi 140-144
color motif_exoI, Pfu_ExoI
show sticks, Pfu_ExoI

# ExoII: 209-215
select Pfu_ExoII, Pfu and resi 209-215
color motif_exoII, Pfu_ExoII
show sticks, Pfu_ExoII

# MotifB: 488-495
select Pfu_MotifB, Pfu and resi 488-495
color motif_B, Pfu_MotifB
show sticks, Pfu_MotifB

# MotifC (catalytic DTD): 538-544
select Pfu_MotifC, Pfu and resi 538-544
color motif_C, Pfu_MotifC
show sticks, Pfu_MotifC
show spheres, Pfu_MotifC and name CA

# ============================================================
# E. coli polB motif annotations
# ============================================================
# ExoI: 155-159
select Ecoli_ExoI, Ecoli_polB and resi 155-159
color motif_exoI, Ecoli_ExoI
show sticks, Ecoli_ExoI

# ExoIII: 543-548
select Ecoli_ExoIII, Ecoli_polB and resi 543-548
color motif_exoIII, Ecoli_ExoIII
show sticks, Ecoli_ExoIII

# MotifA: 419-424
select Ecoli_MotifA, Ecoli_polB and resi 419-424
color motif_A, Ecoli_MotifA
show sticks, Ecoli_MotifA

# MotifB: 493-500
select Ecoli_MotifB, Ecoli_polB and resi 493-500
color motif_B, Ecoli_MotifB
show sticks, Ecoli_MotifB

# MotifC: 543-549
select Ecoli_MotifC, Ecoli_polB and resi 543-549
color motif_C, Ecoli_MotifC
show sticks, Ecoli_MotifC
show spheres, Ecoli_MotifC and name CA

# ============================================================
# Display settings
# ============================================================
bg_color white
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set antialias, 2
set ray_shadows, 0

# Center view
center all
zoom all

# Create a nice default view
orient

print "Family B polymerases loaded with motif annotations"
print "Motif colors: ExoI=Red, ExoII=Orange, ExoIII=Brown, MotifA=Blue, MotifB=Green, MotifC=Yellow"

