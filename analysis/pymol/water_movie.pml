# 4j7d in WATER, REST2 simulation, state 0 (unscaled / physical state)
# 600 frames from whole_state0_prod1.nc = 100 ps per movie frame, 60 ns total.
#
#   from inside PyMOL:   @water_movie.pml
#   from a shell:        pymol water_movie.pml
#
# Companion to movie.pml, which is the 4J7D COMPLEX movie (800 frames, 50 ps each,
# 40 ns). The complex run is shorter than the water run, so do not caption the two
# clips with the same length. Side by side they are the argument: the ligand
# samples freely in water and is pinned in the site.
#
# NOTE ON PML SYNTAX, because it bites hard here:
#   - PyMOL splits a line on a semicolon EVEN INSIDE A "#" COMMENT, and runs the
#     tail as a command. So this file contains no semicolon at all, anywhere.
#   - A trailing "# comment" after a command is not reliably stripped either, so
#     every comment below sits on its own line.
#   - A trailing "\" is a line-continuation, so never end a path with one.
#
# TWO VIEWS OF THE SAME RUN. Only one is enabled at a time. They sit in different
# reference frames, so showing both at once just draws the ligand twice.
#
#   lig    (on)   ligand only, every frame superposed on its heavy atoms. The
#                 molecule stands still and the TORSIONS are the only motion left.
#                 This is the one that shows conformational freedom.
#   solv   (off)  ligand + 586 waters + 2 Na+ / 3 Cl-. Periodic images repaired and
#                 translated to keep the ligand centred, but deliberately NOT
#                 rotated, so the solvent still moves the way it actually did.
#
# COLOUR KEY
#   marine sticks    the simulated ligand, carbons only. N blue, O red as usual.
#   pale blue dots   water oxygens
#   purple spheres   Na+
#   green spheres    Cl-
#
# INPUT FILES come from analysis/pymol/make_movie_inputs.py on scicore. They are
# simulation output, so they live outside the git repo, in
#   /scicore/home/lill0000/popa0002/thesis/movies/4j7d/

reinitialize
cd C:/Users/ioapo/thesis-remote/pymol/4J7D

# --- trajectory playback performance ---------------------------------------
# Build geometry one state at a time rather than all 600 at once.
set defer_builds_mode, 3
set async_builds, on

# --- the trajectories -------------------------------------------------------
load 4j7d_water_ligand.pdb, lig
load_traj 4j7d_water_ligand.dcd, lig, state=1

load 4j7d_water_solvated.pdb, solv
load_traj 4j7d_water_solvated.dcd, solv, state=1

# --- representation ---------------------------------------------------------
hide everything

# the ligand, in both objects
show sticks, lig
color marine, lig and elem C
util.cnc("lig")

show sticks, solv and not (solvent or inorganic)
color marine, solv and not (solvent or inorganic) and elem C
util.cnc("solv")

set stick_radius, 0.15

# Water as oxygen dots. Two reasons, and the second is a trap worth knowing.
# 1. 586 full H2O molecules drawn as lines is a blizzard you cannot see through.
# 2. "lines" draws BONDS, not atoms. Hiding the water hydrogens from a lines rep
#    removes every bond a water has, leaving isolated oxygens with nothing to
#    draw, and the solvent vanishes. Lone atoms need a nonbonded rep.
show nb_spheres, solv and solvent and elem O
set nb_spheres_size, 0.12
color skyblue, solv and solvent

# Counter-ions. 2 Na+ and 3 Cl- carry net -1, which neutralises the ligand's
# amidinium +1 charge. The remaining two NaCl pairs are background salt.
# Select these by resn, not by elem: "elem Cl" also picks up the sodiums.
show spheres, solv and (resn NA or resn CL)
set sphere_scale, 0.35, solv and (resn NA or resn CL)
color purple, solv and resn NA
color green, solv and resn CL

# non-polar hydrogens off, keeping the ones that can make H-bonds
hide sticks, hydro and not (neighbor (elem N+O))

# The ligand's own internal H-bonds, recomputed every frame. Separate object so
# it can be toggled. This is what actually changes as the torsions turn.
distance hb_int, lig, lig, 3.5, mode=2
set dash_color, grey40, hb_int
set dash_width, 3.0
set dash_gap, 0.30
set dash_radius, 0.045
hide labels, hb_int
disable hb_int

# --- scene ------------------------------------------------------------------
bg_color white
set ray_opaque_background, 1
set all_states, off
set movie_loop, 1
set movie_fps, 15
set ambient, 0.2
set antialias, 2
set ray_shadows, off
set specular, 0.25
set depth_cue, 0

# start on the ligand-only view
disable solv
orient lig
zoom lig, 3
mplay

# ---------------------------------------------------------------------------
# Useful one-liners once it is open. Type them one per line, never joined with
# a semicolon, for the reason given at the top of this file.
#
#   mstop                                stop playback
#   frame 1                              jump to the start
#   disable lig
#   enable solv                          switch to the solvated view
#   disable solv
#   enable lig                           switch back
#   enable hb_int                        the ligand's internal H-bonds
#   show labels, hb_int                  their distances in angstrom
#   hide nb_spheres, solv and solvent    drop the water, keep the ions
#   hide spheres, solv                   drop the ions, keep the water
#   show lines, solv and solvent         real H2O molecules instead of O dots
#   set nb_spheres_size, 0.2             fatter solvent dots
#   set movie_fps, 30                    play faster
#   intra_fit lig and not hydro          re-superpose on the heavy atoms
#
# To render a video, run:
#   @render.pml
# ---------------------------------------------------------------------------
