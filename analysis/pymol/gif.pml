# Render a fixed-length clip (default 10 s) from whichever movie is loaded.
# Run AFTER water_movie.pml or movie.pml:
#
#   @water_movie.pml
#   @gif.pml
#
# It subsamples across the FULL trajectory rather than taking the first N frames,
# so a 10 s clip still shows all 60 ns rather than only the first 15.
#
# No semicolons outside the python block: PyMOL splits on them even inside a "#"
# comment and runs the tail as a command.

mstop

python
import os

# ---- edit these ------------------------------------------------------------
PREFIX  = "frames_gif"   # change this if you render a second clip
SECONDS = 10             # wall-clock length of the finished clip
FPS     = 15             # 15 is plenty for a GIF, 25 for an mp4
WIDTH   = 640            # GIFs get very large above ~640 px
HEIGHT  = 360
RAY     = 1              # 0 = fast OpenGL grab for a draft, 1 = ray traced
# ----------------------------------------------------------------------------

n = cmd.count_states("all")
want = SECONDS * FPS
step = max(1, int(round(n / float(want))))
frames = list(range(1, n + 1, step))[:want]

os.makedirs(PREFIX, exist_ok=True)
cmd.mset(" ".join(str(i) for i in frames))
cmd.set("ray_trace_frames", RAY)
cmd.set("cache_frames", 0)
print("clip: %d states, every %d -> %d frames at %d fps = %.1f s"
      % (n, step, len(frames), FPS, len(frames) / float(FPS)))
print("writing to %s/ ..." % PREFIX)
cmd.mpng(PREFIX + "/f", width=WIDTH, height=HEIGHT)
print("done. now run the ffmpeg commands in the comments below.")
python end

# ---------------------------------------------------------------------------
# For the water run: 600 states, every 4th, 150 frames at 15 fps = 10.0 s,
# still spanning the whole 60 ns. For the complex: 800 states, every 5th.
#
# TO PUT THE FULL TRAJECTORY BACK afterwards (mset above replaced it):
#   mset 1 -600            for water_movie.pml
#   mset 1 -800            for movie.pml
#
# THEN MAKE THE GIF, in a shell with ffmpeg on PATH, from this directory.
# Two passes, because a GIF has only 256 colours and a single pass bands badly
# on a white background with smooth shading.
#
#   ffmpeg -y -framerate 15 -i frames_gif/f%04d.png ^
#          -vf "fps=15,scale=640:-1:flags=lanczos,palettegen=stats_mode=diff" ^
#          palette.png
#
#   ffmpeg -y -framerate 15 -i frames_gif/f%04d.png -i palette.png ^
#          -lavfi "fps=15,scale=640:-1:flags=lanczos[x][x][1:v]paletteuse=dither=bayer" ^
#          4j7d_water.gif
#
# NOTE: in the second command the filter graph needs a semicolon between [x] and
# [x][1:v]. It is written joined above only because this file must stay free of
# semicolons. Put one back when you paste it, so the -lavfi argument reads
#   "fps=15,scale=640:-1:flags=lanczos[x];[x][1:v]paletteuse=dither=bayer"
#
# IF THE GIF IS TOO BIG (150 frames at 640 px is typically 8-20 MB):
#   - drop WIDTH to 480 and HEIGHT to 270
#   - drop FPS to 10 and re-run, which is 100 frames for the same 10 s
#   - add ",crop=iw*0.8:ih*0.8" after the scale filter to trim empty background
#
# AN MP4 IS USUALLY THE BETTER CHOICE FOR SLIDES. PowerPoint and Keynote both
# play it, it is perhaps a twentieth the size, and it keeps full colour:
#   ffmpeg -y -framerate 15 -i frames_gif/f%04d.png ^
#          -c:v libx264 -pix_fmt yuv420p -crf 20 4j7d_water.mp4
# ---------------------------------------------------------------------------
