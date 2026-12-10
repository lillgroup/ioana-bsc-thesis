"""Assemble PNG frames into a GIF. Run with PyMOL's bundled python (it has Pillow).

  python -I png2gif.py <src_dir> <out.gif> <fps> <max_width>
"""
import glob
import os
import sys

from PIL import Image

src, out = sys.argv[1], sys.argv[2]
fps = float(sys.argv[3]) if len(sys.argv) > 3 else 15.0
maxw = int(sys.argv[4]) if len(sys.argv) > 4 else 640

LANCZOS = getattr(getattr(Image, "Resampling", Image), "LANCZOS")
MEDIANCUT = getattr(getattr(Image, "Quantize", Image), "MEDIANCUT")

files = sorted(glob.glob(os.path.join(src, "*.png")))
if not files:
    sys.exit("no PNGs in %s" % src)
print("%d frames from %s" % (len(files), src))

frames = []
for f in files:
    im = Image.open(f).convert("RGB")
    if im.width > maxw:
        h = int(round(im.height * maxw / float(im.width)))
        im = im.resize((maxw, h), LANCZOS)
    frames.append(im)

# one shared palette from the middle frame, so colours do not shimmer
pal = frames[len(frames) // 2].quantize(colors=255, method=MEDIANCUT)
q = []
for im in frames:
    try:
        q.append(im.quantize(palette=pal, dither=1))
    except TypeError:
        q.append(im.quantize(palette=pal))

q[0].save(out, save_all=True, append_images=q[1:],
          duration=int(round(1000.0 / fps)), loop=0, optimize=True, disposal=2)
print("wrote %s -- %d frames, %.1f s at %g fps, %dx%d, %.2f MB"
      % (out, len(q), len(q) / fps, fps, q[0].width, q[0].height,
         os.path.getsize(out) / 1e6))
