# Alternative scene for the 4J7D complex movie: whole protein as a surface,
# no water, ligand visible through it.
#
#   @movie.pml
#   @complex_scene.pml
#   @clip_gif.pml
#
# The waters come from the CRYSTAL object, not the trajectory. complex_movie.pdb
# holds protein + ligand only, while xtal_4J7D_A.pdb carries 125 HOH.
#
# No semicolons outside the python block: PyMOL splits on them even inside a "#"
# comment and runs the tail as a command.

# --- water and the crystal reference out of the way -------------------------
hide everything, xtal and solvent
disable xtal
disable hb
disable hb_int

# --- drop the pocket-only representations from movie.pml --------------------
hide surface, pocket
hide sticks, pocket and sidechain
hide lines, pocket

# --- whole protein as a surface ---------------------------------------------
# movie.pml carves a hole in the surface around the ligand. Switch that off so
# the surface is continuous. Set it back to 4.5 for the carved look.
set surface_carve_cutoff, 0

show surface, md and polymer
color grey80, md and polymer
set two_sided_lighting, 1
set transparency, 0.25
set surface_quality, 0

# --- the ligand, through the surface ----------------------------------------
show sticks, md and not polymer
color marine, md and not polymer and elem C
util.cnc("md")
set stick_radius, 0.20, md
hide sticks, hydro and not (neighbor (elem N+O))

# interior colour matters once the surface is nearly opaque, otherwise the
# ligand reads as a dark smudge when ray traced
set ray_interior_color, grey60

bg_color white
set ray_opaque_background, 1
set ambient, 0.2
set specular, 0.25
set ray_shadows, off

orient md and not polymer
zoom md and not polymer, 8

# ---------------------------------------------------------------------------
# TRANSPARENCY is the dial you will actually want to turn. The ligand is buried,
# so there is a real trade-off and no single right answer.
#
#   set transparency, 0.15      nearly solid. Protein shape reads best, ligand
#                               is barely there.
#   set transparency, 0.25      the default set above.
#   set transparency, 0.45      ligand clearly visible, surface reads as a shell.
#
# IF THE LIGAND IS TOO HARD TO SEE at a low transparency, better options than
# raising it:
#   set surface_carve_cutoff, 4.5     cut a window in the surface around the
#                                     ligand, leaving the rest solid
#   set surface_cavity_mode, 1        show the pocket as a cavity
#   clip slab, 20                     slice the front off the protein
#
# RENDER TIME: a whole-protein surface is much more expensive than the pocket
# patch, roughly 2-4 s per ray traced frame, so 75 frames is several minutes.
# Do a pass with RAY = 0 in clip_gif.pml first to settle the camera.
# For the final take, "set surface_quality, 1" looks better and costs more.
#
# TO GET THE ORIGINAL SCENE BACK: rerun @movie.pml
# ---------------------------------------------------------------------------
