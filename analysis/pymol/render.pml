# Render whatever movie is currently loaded to PNG frames, then to mp4.
# Run AFTER movie.pml (complex) or water_movie.pml (water):
#
#   @movie.pml
#   @render.pml
#
# Frames go to frames_<something>/ in this directory. Set the prefix below first
# if you are rendering both, or the second render will overwrite the first.
#
# No semicolons in this file outside the python block: PyMOL splits on them even
# inside a "#" comment and runs the tail as a command.

mstop
frame 1

# --- where the frames go ----------------------------------------------------
# EDIT THIS LINE per movie: frames_water or frames_complex
python
import os
PREFIX = "frames_water"          # <-- change to frames_complex for movie.pml
os.makedirs(PREFIX, exist_ok=True)
cmd.set("ray_trace_frames", 1)   # 0 = fast OpenGL grab for a draft, 1 = ray traced
cmd.set("cache_frames", 0)       # do not try to hold 600-800 rendered frames in RAM
cmd.mpng(PREFIX + "/f", width=1280, height=720)
python end

# ---------------------------------------------------------------------------
# HOW LONG THIS TAKES
#   ray_trace_frames, 1 is roughly 1-3 s per frame at 1280x720, so 600 frames is
#   10-30 min and the complex (800 frames, with the carved surface) is longer.
#   Do a draft first:  set ray_trace_frames, 0   -- seconds per hundred frames.
#
# THEN ENCODE (shell, needs ffmpeg on PATH):
#
#   ffmpeg -framerate 25 -i frames_water/f%04d.png ^
#          -c:v libx264 -pix_fmt yuv420p -crf 20 4j7d_water.mp4
#
#   ffmpeg -framerate 25 -i frames_complex/f%04d.png ^
#          -c:v libx264 -pix_fmt yuv420p -crf 20 4j7d_complex.mp4
#
#   -pix_fmt yuv420p matters: without it PowerPoint and Quicktime may refuse the file.
#   -crf 20 is good quality. Raise to 26 for a smaller file, drop to 16 for better.
#   At 25 fps the water clip is 24 s and the complex 32 s. Add -r 30 before the
#   output name if you want it conformed to 30 fps for slides.
#
# IF YOUR PYMOL HAS THE MOVIE MODULE (incentive builds ship with ffmpeg):
#   movie.produce 4j7d_water.mp4, mode=ray, quality=90, width=1280, height=720
#   -- one step, no separate ffmpeg, but no control over the codec flags above.
#
# MAKING THE TWO CLIPS COMPARABLE
#   The water run is 60 ns over 600 frames. The complex is 40 ns over 800. Played
#   at the same fps they run at different ns/s, which is misleading side by side.
#   To match the physical rate at 25 fps, play the complex at 12.5 fps, or encode it
#   with -framerate 12.5 and drop its clip to the same ns/s as the water one.
# ---------------------------------------------------------------------------
