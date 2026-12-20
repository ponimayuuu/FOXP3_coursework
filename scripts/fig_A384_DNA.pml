# FOXP3 forkhead-DNA: location of Ala384 (p.Ala384Thr). PyMOL 2.x/3.x
# Paths are relative: run it from the coursework/scripts folder (any OS), e.g.
#   cd /mnt/d/ITMO/2_course/Structural_bioinformatics/coursework/scripts   (WSL Ubuntu)
#   pymol -c fig_A384_DNA.pml
# or inside PyMOL:  cd <that folder>   then   @fig_A384_DNA.pml
load ../../HW5/fold_foxp3_fkhsite_dna/fold_foxp3_fkhsite_dna_model_0.cif, af3
remove af3 and chain A and not resi 335-423
hide everything
bg_color white
show cartoon
set cartoon_ring_mode, 0
# protein grey, helix H3 (378-389) light blue, DNA wheat
color grey80, af3 and chain A
color lightblue, af3 and chain A and resi 378-389
color wheat, af3 and (chain B or chain C)
# other DNA-contacting residues (HW5, contact_probs > 0.5) as slate sticks
show sticks, af3 and chain A and resi 383+386+387+390 and not name N+C+O
color slate, af3 and chain A and resi 383+386+387+390 and elem C
# Ala384 as red spheres
show spheres, af3 and chain A and resi 384 and not name N+C+O
color red, af3 and chain A and resi 384 and elem C
set label_size, 20
label af3 and chain A and resi 383+384+386+387+390 and name CA, resn+resi
orient af3 and chain A and resi 378-390
set ray_opaque_background, 1
png ../fig1_A384_DNA.png, width=2000, height=1500, dpi=300, ray=1
