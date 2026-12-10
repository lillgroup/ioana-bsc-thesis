# STEP 2 of 2: turn the rendered PNG frames into a GIF, using PyMOL's own
# Pillow. No ffmpeg needed, and there is none installed on this machine.
#
#   @export_gif.pml       <- renders the frames, wait for the counter to finish
#   @make_gif.pml         <- this file, builds the GIF
#
# No semicolons outside the python block: PyMOL splits on them even inside a "#"
# comment and runs the tail as a command.

python
import glob
import os
from PIL import Image

# ---- edit these ------------------------------------------------------------
SRC  = "gif_frames"      # folder of PNG frames, must match export_gif.pml
OUT  = "water_clip.gif"
FPS  = 15                # must match export_gif.pml
MAXW = 640               # GIF is shrunk to this width. 480 for a smaller file.
# ----------------------------------------------------------------------------

LANCZOS = getattr(getattr(Image, "Resampling", Image), "LANCZOS")
MEDIANCUT = getattr(getattr(Image, "Quantize", Image), "MEDIANCUT")

files = sorted(glob.glob(os.path.join(SRC, "*.png")))
if not files:
    print("no PNGs in %s/ -- has @export_gif.pml finished rendering?" % SRC)
else:
    print("%d frames from %s/" % (len(files), SRC))
    frames = []
    for f in files:
        im = Image.open(f).convert("RGB")
        if im.width > MAXW:
            h = int(round(im.height * MAXW / float(im.width)))
            im = im.resize((MAXW, h), LANCZOS)
        frames.append(im)

    # one shared palette from the middle frame, so colours do not shimmer
    pal = frames[len(frames) // 2].quantize(colors=255, method=MEDIANCUT)
    q = []
    for im in frames:
        try:
            q.append(im.quantize(palette=pal, dither=1))
        except TypeError:
            q.append(im.quantize(palette=pal))

    q[0].save(OUT, save_all=True, append_images=q[1:],
              duration=int(round(1000.0 / FPS)), loop=0, optimize=True, disposal=2)
    print("wrote %s -- %d frames, %.1f s at %d fps, %dx%d, %.2f MB"
          % (OUT, len(q), len(q) / float(FPS), FPS, q[0].width, q[0].height,
             os.path.getsize(OUT) / 1e6))
python end

# ---------------------------------------------------------------------------
# TOO BIG: drop MAXW to 480 and run this file again. No need to re-render.
# TOO ROUGH: set RAY = 1 in export_gif.pml and re-render.
#
# THIS ALSO WORKS FROM A SHELL, without opening PyMOL, using the python that
# ships with PyMOL. From this directory:
#   & "$env:LOCALAPPDATA\Schrodinger\PyMOL2\python.exe" -I png2gif.py gif_frames water_clip.gif 15 640
# ---------------------------------------------------------------------------
