# STEP 1 of 2: render PNG frames of whatever is currently on screen.
#
#   @export_gif.pml       <- this file, renders the frames
#   @make_gif.pml         <- then this one, builds the GIF
#
# It has to be two steps. mpng returns BEFORE the frames are on disk, even with
# modal=1, so anything that tries to assemble the GIF in the same script finds an
# empty folder and silently produces nothing. Wait for the "Movie: frame N of N"
# counter to finish, then run @make_gif.pml.
#
# Uses the CURRENT camera, the CURRENT enabled objects and the CURRENT window
# size, so frame the molecule how you want it first.
#
# No semicolons outside the python block: PyMOL splits on them even inside a "#"
# comment and runs the tail as a command.

mstop

python
import os
import shutil

# ---- edit these ------------------------------------------------------------
SECONDS = 5             # length of the clip
FPS     = 15            # frames per second. Keep this equal to FPS in make_gif.pml.
FIRST   = 1             # first movie frame. 1 = start of the run.
                        # water: 100 ps per state, so 151 starts at 15 ns
RAY     = 0             # 0 = grab the window as you see it, fast
                        # 1 = ray traced, prettier, about 0.5 s per frame
SRC     = "gif_frames"  # scratch folder, EMPTIED each run
# ----------------------------------------------------------------------------

n = int(round(SECONDS * FPS))
last = FIRST + n - 1
total = cmd.count_frames() or cmd.count_states("all")
if last > total:
    last = total
    print("clipped to the end of the movie")

# start from an empty folder so stale frames cannot be swept into the GIF
if os.path.isdir(SRC):
    shutil.rmtree(SRC)
os.makedirs(SRC)

# save the camera so this exact view can be restored later
view = cmd.get_view()
with open("last_view.txt", "w") as fh:
    fh.write("set_view (\\\n")
    fh.write(",\\\n".join("  %10.6f" % v for v in view))
    fh.write(")\n")

cmd.set("ray_trace_frames", RAY)
cmd.set("cache_frames", 0)
print("rendering frames %d-%d of %d into %s/" % (FIRST, last, total, SRC))
print("WHEN THE FRAME COUNTER FINISHES, RUN:   @make_gif.pml")
cmd.mpng(os.path.join(SRC, "f"), FIRST, last)
python end

# ---------------------------------------------------------------------------
# A DIFFERENT STRETCH of the run: change FIRST. The water movie stores 100 ps
# per frame, so FIRST = 151 starts at 15 ns and FIRST = 301 at 30 ns.
#
# The camera is saved to last_view.txt as a set_view block. Paste its contents
# back into PyMOL to return to this exact angle.
# ---------------------------------------------------------------------------
