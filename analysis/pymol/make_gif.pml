# Turn PNG frames into a GIF using PyMOL's own Pillow. No ffmpeg needed.
#
#   @make_gif.pml
#
# Assumes you already rendered frames, e.g.
#   mstop
#   viewport 640, 360
#   set ray_trace_frames, 0
#   set cache_frames, 0
#   mpng gif5s/f, 1, 75
#
# No semicolons outside the python block: PyMOL splits on them even inside a "#"
# comment and runs the tail as a command.

python
import glob
import os
from PIL import Image

# ---- edit these ------------------------------------------------------------
SRC = "gif5s"          # folder holding the PNG frames
OUT = "water5s.gif"    # the GIF to write
FPS = 15               # must match the fps the frames were meant to play at
SCALE = 1.0            # 0.75 or 0.5 to shrink the file
# ----------------------------------------------------------------------------

files = sorted(glob.glob(os.path.join(SRC, "*.png")))
if not files:
    print("no PNGs found in %s/ -- run mpng first" % SRC)
else:
    frames = []
    for f in files:
        im = Image.open(f).convert("RGB")
        if SCALE != 1.0:
            im = im.resize((int(im.width * SCALE), int(im.height * SCALE)), Image.LANCZOS)
        frames.append(im)

    # One shared palette taken from the middle frame, so colours do not flicker
    # between frames the way they do with a per-frame adaptive palette.
    pal = frames[len(frames) // 2].quantize(colors=255, method=Image.MEDIANCUT)
    try:
        q = [im.quantize(palette=pal, dither=Image.FLOYDSTEINBERG) for im in frames]
    except TypeError:
        q = [im.quantize(palette=pal) for im in frames]

    q[0].save(OUT, save_all=True, append_images=q[1:],
              duration=int(round(1000.0 / FPS)), loop=0, optimize=True, disposal=2)
    mb = os.path.getsize(OUT) / 1e6
    print("wrote %s -- %d frames, %.1f s at %d fps, %dx%d, %.1f MB"
          % (OUT, len(q), len(q) / float(FPS), FPS, q[0].width, q[0].height, mb))
python end

# ---------------------------------------------------------------------------
# IF THE FILE IS TOO BIG
#   set SCALE = 0.75 or 0.5 above and run again
#   or render fewer frames, or at a smaller viewport
#
# FOR AN MP4 INSTEAD (much smaller, and PowerPoint plays it) you do need ffmpeg:
#   winget install Gyan.FFmpeg
# then restart the shell and
#   ffmpeg -y -framerate 15 -i gif5s/f%04d.png -c:v libx264 -pix_fmt yuv420p -crf 20 water5s.mp4
# ---------------------------------------------------------------------------
