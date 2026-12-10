# One-shot GIF export of whatever is currently on screen in PyMOL.
#
#   @export_gif.pml
#
# Uses the CURRENT camera, the CURRENT enabled objects and the CURRENT window
# size, so frame the molecule how you want it first, then run this. It renders
# into a freshly emptied folder, builds the GIF with PyMOL's own Pillow (no
# ffmpeg needed), and saves the camera to a text file so you can reproduce it.
#
# No semicolons outside the python block: PyMOL splits on them even inside a "#"
# comment and runs the tail as a command.

mstop

python
import glob
import os
import shutil
from PIL import Image

# ---- edit these ------------------------------------------------------------
SECONDS = 5             # length of the clip
FPS     = 15            # frames per second
FIRST   = 1             # first movie frame. 1 = start of the run.
                        # water: 100 ps per state, so 151 starts at 15 ns
MAXW    = 640           # GIF is shrunk to this width. 480 for a smaller file.
RAY     = 0             # 0 = grab the window as you see it, fast
                        # 1 = ray traced, prettier, 1-3 s per frame
SRC     = "gif_frames"  # scratch folder, EMPTIED each run
OUT     = "water_clip.gif"
# ----------------------------------------------------------------------------

LANCZOS = getattr(getattr(Image, "Resampling", Image), "LANCZOS")
MEDIANCUT = getattr(getattr(Image, "Quantize", Image), "MEDIANCUT")
FS = getattr(getattr(Image, "Dither", Image), "FLOYDSTEINBERG")

n = int(round(SECONDS * FPS))
last = FIRST + n - 1
total = cmd.count_frames() or cmd.count_states("all")
if last > total:
    last = total
    n = last - FIRST + 1
    print("clipped to the end of the movie: %d frames" % n)

# start from an empty folder so stale frames cannot be swept into the GIF
if os.path.isdir(SRC):
    shutil.rmtree(SRC)
os.makedirs(SRC)

# save the camera, so this exact view can be restored later
view = cmd.get_view()
with open("last_view.txt", "w") as fh:
    fh.write("set_view (\\\n")
    fh.write(",\\\n".join("  %10.6f" % v for v in view))
    fh.write(")\n")

cmd.set("ray_trace_frames", RAY)
cmd.set("cache_frames", 0)
print("rendering frames %d-%d of %d ..." % (FIRST, last, total))
# modal=1 matters: without it mpng returns immediately and the GIF would be
# assembled before the frames exist
cmd.mpng(os.path.join(SRC, "f"), FIRST, last, 0, 1)

files = sorted(glob.glob(os.path.join(SRC, "*.png")))
if not files:
    print("no frames were written -- nothing to assemble")
else:
    frames = []
    for f in files:
        im = Image.open(f).convert("RGB")
        if im.width > MAXW:
            h = int(round(im.height * MAXW / float(im.width)))
            im = im.resize((MAXW, h), LANCZOS)
        frames.append(im)

    # one shared palette from the middle frame, so colours do not shimmer
    pal = frames[len(frames) // 2].quantize(colors=255, method=MEDIANCUT)
    try:
        q = [im.quantize(palette=pal, dither=FS) for im in frames]
    except TypeError:
        q = [im.quantize(palette=pal) for im in frames]

    q[0].save(OUT, save_all=True, append_images=q[1:],
              duration=int(round(1000.0 / FPS)), loop=0, optimize=True, disposal=2)
    print("wrote %s -- %d frames, %.1f s at %d fps, %dx%d, %.1f MB"
          % (OUT, len(q), len(q) / float(FPS), FPS, q[0].width, q[0].height,
             os.path.getsize(OUT) / 1e6))
    print("camera saved to last_view.txt -- paste its contents to restore this view")
python end

# ---------------------------------------------------------------------------
# TO RUN IT AGAIN with a different view, just reframe and run @export_gif.pml.
# The folder is emptied each time, so nothing stale leaks in.
#
# A DIFFERENT STRETCH of the run: change FIRST. The water movie stores 100 ps
# per frame, so FIRST = 151 starts at 15 ns, FIRST = 301 at 30 ns.
#
# TOO BIG: drop MAXW to 480, or SECONDS to 3.
# TOO ROUGH: set RAY = 1, which takes about 2 minutes for 75 frames.
# ---------------------------------------------------------------------------
