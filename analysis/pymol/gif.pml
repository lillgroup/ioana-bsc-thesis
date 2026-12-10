# Render a CONTIGUOUS window of simulation time from whichever movie is loaded.
# Run AFTER water_movie.pml or movie.pml:
#
#   @water_movie.pml
#   @gif.pml
#
# Unlike subsampling the whole run, this takes an unbroken stretch, so what you
# see is real continuous dynamics with nothing skipped. Default is the middle
# 10 ns. The playback rate is derived so the clip comes out SECONDS long.
#
# No semicolons outside the python block: PyMOL splits on them even inside a "#"
# comment and runs the tail as a command.

mstop

python
import os

# ---- edit these ------------------------------------------------------------
TOTAL_NS  = 60.0          # 60.0 for the water run, 40.0 for the complex
NS_WINDOW = 10.0          # how much simulation time to show
NS_START  = None          # None centres the window, or give a start time in ns
SECONDS   = 10.0          # wall-clock length of the finished clip
PREFIX    = "frames_gif"  # change this if you render a second clip
WIDTH     = 640           # GIFs get very large above ~640 px
HEIGHT    = 360
RAY       = 1             # 0 = fast OpenGL grab for a draft, 1 = ray traced
# ----------------------------------------------------------------------------

# Count states on the ENABLED object, not on "all". The ligand-only and solvated
# water views are built from different source trajectories and so have different
# numbers of frames, and "all" would return whichever is longer.
_objs = [o for o in cmd.get_names("objects", enabled_only=1) if cmd.count_states(o) > 1]
n = max(cmd.count_states(o) for o in _objs) if _objs else cmd.count_states("all")
print("counting states on: %s" % (", ".join(_objs) if _objs else "all"))
ps_per_frame = TOTAL_NS * 1000.0 / n
nframes = max(1, int(round(NS_WINDOW * 1000.0 / ps_per_frame)))

start_ns = (TOTAL_NS - NS_WINDOW) / 2.0 if NS_START is None else float(NS_START)
first = int(round(start_ns * 1000.0 / ps_per_frame)) + 1
first = max(1, min(first, n - nframes + 1))
frames = list(range(first, first + nframes))
fps = len(frames) / float(SECONDS)

print("run      : %d states over %.0f ns = %.0f ps per frame"
      % (n, TOTAL_NS, ps_per_frame))
print("window   : %.1f - %.1f ns, contiguous, states %d-%d (%d frames)"
      % (start_ns, start_ns + NS_WINDOW, frames[0], frames[-1], len(frames)))
print("playback : %.2f fps for a %.1f s clip" % (fps, SECONDS))
print("ffmpeg   : use -framerate %g and fps=%g" % (fps, fps))

os.makedirs(PREFIX, exist_ok=True)
cmd.mset(" ".join(str(i) for i in frames))
cmd.set("ray_trace_frames", RAY)
cmd.set("cache_frames", 0)
print("writing to %s/ ..." % PREFIX)
cmd.mpng(PREFIX + "/f", width=WIDTH, height=HEIGHT)
print("done. now run the ffmpeg commands in the comments below.")
python end

# ---------------------------------------------------------------------------
# WATER   600 states over 60 ns = 100 ps per frame.
#         The middle 10 ns is 25-35 ns, states 251-350, 100 frames.
#         100 frames over 10 s = 10 fps.
# COMPLEX 800 states over 40 ns = 50 ps per frame. Set TOTAL_NS = 40.
#         The middle 10 ns is 15-25 ns, states 301-500, 200 frames.
#         200 frames over 10 s = 20 fps.
#
# 10 fps looks slightly choppy. Either set SECONDS = 7 for a brisker 14 fps clip,
# or keep 10 fps, which is fine for a slide that loops quietly behind you.
#
# TO PUT THE FULL TRAJECTORY BACK afterwards (mset above replaced it):
#   mset 1 -600            for water_movie.pml
#   mset 1 -800            for movie.pml
#
# THEN MAKE THE GIF, in a shell with ffmpeg on PATH, from this directory.
# Substitute the fps the script printed for FPS in both lines. Two passes,
# because a GIF has only 256 colours and one pass bands badly on white.
#
#   ffmpeg -y -framerate FPS -i frames_gif/f%04d.png ^
#          -vf "fps=FPS,scale=640:-1:flags=lanczos,palettegen=stats_mode=diff" ^
#          palette.png
#
#   ffmpeg -y -framerate FPS -i frames_gif/f%04d.png -i palette.png ^
#          -lavfi "fps=FPS,scale=640:-1:flags=lanczos[x][x][1:v]paletteuse=dither=bayer" ^
#          4j7d_water.gif
#
# NOTE: the second filter graph needs a semicolon between [x] and [x][1:v]. It is
# written joined above only because this file must stay free of semicolons. Put
# one back when you paste it, so the -lavfi argument reads
#   "fps=FPS,scale=640:-1:flags=lanczos[x];[x][1:v]paletteuse=dither=bayer"
#
# IF THE GIF IS TOO BIG (100 frames at 640 px is typically 5-15 MB):
#   - drop WIDTH to 480 and HEIGHT to 270
#   - add ",crop=iw*0.8:ih*0.8" after the scale filter to trim empty background
#
# AN MP4 IS USUALLY BETTER FOR SLIDES. PowerPoint and Keynote both play it, it is
# perhaps a twentieth the size, and it keeps full colour:
#   ffmpeg -y -framerate FPS -i frames_gif/f%04d.png ^
#          -c:v libx264 -pix_fmt yuv420p -crf 20 4j7d_water.mp4
# ---------------------------------------------------------------------------
