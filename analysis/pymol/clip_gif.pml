# One-shot clip export: renders the frames AND writes the GIF, in a single run.
#
# Run it after whichever movie script you are using, once you have framed the view:
#
#   @movie.pml            the 4J7D complex
#   @clip_gif.pml
#
#   @water_movie.pml      the water run
#   @clip_gif.pml
#
# WHY THIS ONE WORKS where export_gif.pml needed two steps: it never calls mpng.
# mpng hands control back before the PNGs are on disk, so anything assembling the
# GIF in the same script finds an empty folder. cmd.ray and cmd.draw followed by
# cmd.png are synchronous, so a plain loop over frames is reliable.
#
# Uses the CURRENT camera, the CURRENT enabled objects and the CURRENT window
# aspect ratio. Frame the molecule how you want it first.
#
# No semicolons outside the python block: PyMOL splits on them even inside a "#"
# comment and runs the tail as a command.

mstop

python
import glob
import os
import shutil
import time
from PIL import Image

# ---- edit these ------------------------------------------------------------
TOTAL_NS = 40.0           # 40.0 for the 4J7D complex, 60.0 for the water run.
                          # Only used to report which ns the clip covers.
SECONDS  = 5.0            # length of the finished clip
FPS      = 15             # frames per second
FIRST    = 1              # first movie frame. 1 = start of the run.
RAY      = 1              # 1 = ray traced, about 0.5-2 s per frame with a surface
                          # 0 = fast OpenGL draw, seconds for the whole clip
MAXW     = 640            # output width. 480 for a smaller file.
SRC      = "clip_frames"  # scratch folder, EMPTIED each run
OUT      = "complex_clip.gif"
# ----------------------------------------------------------------------------

LANCZOS = getattr(getattr(Image, "Resampling", Image), "LANCZOS")
MEDIANCUT = getattr(getattr(Image, "Quantize", Image), "MEDIANCUT")

total = cmd.count_frames() or cmd.count_states("all")
n = int(round(SECONDS * FPS))
first = max(1, min(int(FIRST), total))
last = min(first + n - 1, total)
frames = list(range(first, last + 1))

ps = TOTAL_NS * 1000.0 / total
print("movie    : %d frames over %.0f ns = %.0f ps per frame" % (total, TOTAL_NS, ps))
print("clip     : frames %d-%d (%d of them) = %.2f - %.2f ns, contiguous"
      % (first, last, len(frames), (first - 1) * ps / 1000.0, last * ps / 1000.0))
print("playback : %d fps, %.1f s of video for %.2f ns of simulation"
      % (FPS, len(frames) / float(FPS), len(frames) * ps / 1000.0))

# keep the window's aspect ratio so the framing is exactly what you see
vw, vh = cmd.get_viewport()
W = int(MAXW)
H = int(round(MAXW * vh / float(vw)))
H += H % 2
print("size     : %dx%d, ray tracing %s" % (W, H, "on" if RAY else "off"))

# start from an empty folder so stale frames cannot be swept into the GIF
if os.path.isdir(SRC):
    shutil.rmtree(SRC)
os.makedirs(SRC)

# save the camera so this exact take can be reproduced
view = cmd.get_view()
with open("last_view.txt", "w") as fh:
    fh.write("set_view (\\\n")
    fh.write(",\\\n".join("  %10.6f" % v for v in view))
    fh.write(")\n")

cmd.set("cache_frames", 0)
t0 = time.time()
paths = []
for k, state in enumerate(frames):
    cmd.frame(state)
    cmd.refresh()                       # let deferred geometry (surfaces) build
    if RAY:
        cmd.ray(W, H)
    else:
        cmd.draw(W, H)
    p = os.path.join(SRC, "f%04d.png" % k)
    cmd.png(p)
    paths.append(p)
    if (k + 1) % 10 == 0 or k + 1 == len(frames):
        el = time.time() - t0
        print("  %d/%d frames, %.0f s elapsed, %.0f s to go"
              % (k + 1, len(frames), el, el / (k + 1) * (len(frames) - k - 1)))

# cmd.png can lag very slightly behind the loop on some builds
for _ in range(40):
    if all(os.path.exists(p) and os.path.getsize(p) > 0 for p in paths):
        break
    time.sleep(0.25)

files = sorted(glob.glob(os.path.join(SRC, "*.png")))
if not files:
    print("no frames were written -- nothing to assemble")
else:
    imgs = []
    for f in files:
        im = Image.open(f).convert("RGB")
        if im.width > MAXW:
            h = int(round(im.height * MAXW / float(im.width)))
            im = im.resize((MAXW, h), LANCZOS)
        imgs.append(im)

    # one shared palette from the middle frame, so colours do not shimmer
    pal = imgs[len(imgs) // 2].quantize(colors=255, method=MEDIANCUT)
    q = []
    for im in imgs:
        try:
            q.append(im.quantize(palette=pal, dither=1))
        except TypeError:
            q.append(im.quantize(palette=pal))

    q[0].save(OUT, save_all=True, append_images=q[1:],
              duration=int(round(1000.0 / FPS)), loop=0, optimize=True, disposal=2)
    print("")
    print("wrote %s -- %d frames, %.1f s at %d fps, %dx%d, %.2f MB"
          % (OUT, len(q), len(q) / float(FPS), FPS, q[0].width, q[0].height,
             os.path.getsize(OUT) / 1e6))
    print("camera saved to last_view.txt")
python end

# ---------------------------------------------------------------------------
# COMPLEX   800 frames over 40 ns = 50 ps per frame.
#           5 s at 15 fps = 75 frames = 3.75 ns. FIRST = 301 starts at 15 ns.
# WATER     600 frames over 60 ns = 100 ps per frame. Set TOTAL_NS = 60.
#           5 s at 15 fps = 75 frames = 7.5 ns. FIRST = 151 starts at 15 ns.
#
# FIRST PASS: set RAY = 0 to check the camera in a few seconds, then RAY = 1.
# TOO BIG: drop MAXW to 480 and run again.
# SLOW: the carved surface in movie.pml is the expensive part. "hide surface,
#       pocket" before rendering if you do not need it.
# ---------------------------------------------------------------------------
