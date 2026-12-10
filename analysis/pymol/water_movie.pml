# 4j7d in WATER, REST2 simulation, state 0 (unscaled / physical state)
# 600 frames from whole_state0_prod1.nc = 100 ps per movie frame, 60 ns total.
#
#   from inside PyMOL:   @water_movie.pml
#   from a shell:        pymol water_movie.pml
#
# Companion to movie.pml, which is the 4J7D COMPLEX movie (800 frames, 50 ps each,
# 40 ns -- the complex run is shorter than the water run, so don't caption them
# with the same length). Side by side they are the argument: the ligand samples
# freely in water and is pinned in the site.
#
# TWO VIEWS OF THE SAME RUN. Only one is enabled at a time -- they sit in different
# reference frames, so showing both together is meaningless.
#
#   lig    (on)   ligand only, every frame superposed on its heavy atoms. The
#                 molecule stands still and the TORSIONS are the only motion left.
#                 This is the one that shows conformational freedom.
#   solv   (off)  ligand + 586 waters + 2 Na+ / 3 Cl-. Periodic images repaired and
#                 translated to keep the ligand centred, but deliberately NOT
#                 rotated, so the solvent still moves the way it actually did.
#
#   to swap:   disable lig ; enable solv          (and the reverse to come back)
#
# COLOUR KEY
#   marine sticks    the simulated ligand -- carbons only; N blue, O red as usual
#   pale blue lines  water
#   purple / green   Na+ / Cl- spheres
#
# INPUT FILES come from analysis/pymol/make_movie_inputs.py on scicore (they are
# simulation output, so they live outside the git repo):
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

# solvent and counter-ions, only ever seen in the solv object
#
# Water as oxygen dots. Two reasons, and the second one is a trap worth knowing:
#   1. 586 full H2O molecules drawn as lines is a blizzard you cannot see through.
#   2. `lines` draws BONDS, not atoms. Hiding the water hydrogens from a lines rep
#      removes every bond a water has, leaving isolated oxygens with nothing to
#      draw -- the solvent vanishes completely. Use nonbonded reps for lone atoms.
show nb_spheres, solv and solvent and elem O
set nb_spheres_size, 0.12
color skyblue, solv and solvent

# counter-ions: 2 Na+ and 3 Cl- carry net -1, neutralising the ligand's amidinium
# +1 charge; the remaining two NaCl pairs are background salt
show spheres, solv and inorganic
set sphere_scale, 0.35, solv and inorganic
color purple, solv and elem Na
color green, solv and elem Cl

# non-polar hydrogens off; keep the ones that can make H-bonds
hide sticks, hydro and not (neighbor (elem N+O))

# the ligand's own internal H-bonds, recomputed every frame -- separate object
# so it can be toggled; this is what actually changes as the torsions turn.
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

disable solv                      # start on the ligand-only view
orient lig
zoom lig, 3
mplay

# ---------------------------------------------------------------------------
# useful one-liners once it is open:
#
#   mstop ; frame 1                 stop, jump to the start
#   disable lig ; enable solv       switch to the solvated view
#   disable solv ; enable lig       switch back
#   enable hb_int                   the ligand's internal H-bonds
#   show labels, hb_int             their distances in angstrom
#   hide nb_spheres, solv and solvent     drop the water, keep the ions
#   hide spheres, solv and inorganic      drop the ions, keep the water
#   show lines, solv and solvent          real H2O molecules instead of O dots
#   set nb_spheres_size, 0.2              fatter solvent dots
#   set movie_fps, 30               play faster
#   intra_fit lig and not hydro     re-superpose on the heavy atoms
#   intra_fit lig and resn L03 and name C1+C2+C3    superpose on a chosen core
#
# to render a video, run:   @render.pml
# ---------------------------------------------------------------------------
