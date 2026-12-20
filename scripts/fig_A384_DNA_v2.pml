# Figure 1 - FOXP3 forkhead on DNA: where Ala384 sits (p.Ala384Thr).
# Improved framing and labelling over fig_A384_DNA.pml; also draws the distance
# that the figure legend quotes. PyMOL 2.x / 3.x.
#   pymol -cq fig_A384_DNA_v2.pml        (run from the coursework/scripts folder)
# Output: ../fig1_A384_DNA_v2.png -> copy it to ../latex/figures/ and point
# main.tex at it (\includegraphics{...fig1_A384_DNA_v2.png}).

load ../../HW5/fold_foxp3_fkhsite_dna/fold_foxp3_fkhsite_dna_model_0.cif, af3
remove af3 and chain A and not resi 335-423
hide everything
bg_color white
set ray_opaque_background, 1
set cartoon_ring_mode, 0
set cartoon_nucleic_acid_mode, 4
set antialias, 2
set ray_shadows, 0

# cartoons: protein grey, recognition helix H3 (378-389) light blue, DNA wheat
show cartoon
color grey80, af3 and chain A
color lightblue, af3 and chain A and resi 378-389
color wheat, af3 and (chain B or chain C)

# base-contacting neighbours (HW5 contact_probs > 0.5) as slate sticks
show sticks, af3 and chain A and resi 383+386+387+390 and not name N+C+O
color slate, af3 and chain A and resi 383+386+387+390 and elem C

# Ala384 as red spheres
show spheres, af3 and chain A and resi 384 and not name N+C+O
color red, af3 and chain A and resi 384 and elem C
set sphere_scale, 0.8, af3 and chain A and resi 384

# the measurement quoted in the legend: CB of Ala384 to the nearest DNA atom
distance d_A384, af3 and chain A and resi 384 and name CB, af3 and (chain B or chain C), 5.0, 4
color black, d_A384
set dash_width, 3
set label_distance_digits, 2

# labels, offset so that they do not sit on the atoms they name
set label_size, 22
set label_color, black
set label_outline_color, white
set label_position, (0, 1.6, 2.5)
label af3 and chain A and resi 383+384+386+387+390 and name CA, "%s%s" % (resn, resi)

# frame on helix H3 and its DNA site, with room around it
orient af3 and chain A and resi 378-390
zoom af3 and chain A and resi 376-392, 7
turn x, -10

png ../fig1_A384_DNA_v2.png, width=2400, height=1700, dpi=300, ray=1
