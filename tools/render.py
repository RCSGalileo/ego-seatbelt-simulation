# SPDX-License-Identifier: MIT
"""Render a deterministic axonometric view from the simulated node positions."""
import csv
import math
import os
import subprocess
from functools import lru_cache
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

W, H, S = 1280, 720, 2
ink, dim, green, orange = "#122638", "#506878", "#007e73", "#db541e"


@lru_cache(None)
def font(sz, bold, mono):
    face = "DejaVuSans" + ("Mono" if mono else "") + ("-Bold" if bold else "")
    return ImageFont.truetype(face + ".ttf", sz*S)


def render(frames, force, f):
    im = Image.new("RGB", (W*S, H*S), "#f3f6f7")
    draw = ImageDraw.Draw(im)

    def label(x, y, s, size=17, color=ink, bold=False, mono=False):
        draw.text((x*S, y*S), s, font=font(size, bold, mono), fill=color, anchor="lm")

    def line(path, fill, width=1):
        draw.line([(round(x*S), round(y*S)) for x, y in path], fill, round(S*width), joint="curve")

    def poly(path, fill):
        draw.polygon([(round(x*S), round(y*S)) for x, y in path], fill)

    def dot(x, y, r, fill):
        draw.ellipse(((x-r)*S, (y-r)*S, (x+r)*S, (y+r)*S), fill)

    def view(p):
        x, y, z = p
        return (442+2310*(.907*x-.421*z), 373+2310*(.165*x-.92*y+.356*z))

    def ring(r, z):
        return [view((r*math.sin(i*math.pi/48), r*math.cos(i*math.pi/48), z)) for i in range(96)]

    label(50, 46, "WEBBING   /   SYNTHETIC BENCH", 16, green, True, True)
    label(48, 91, "Seatbelt over a fixed roller", 37, ink, True)
    label(954, 85, "C++17    /    51 × 5 NODES", 17, dim, False, True)
    line([(48, 132), (1230, 132)], "#c7d5db")
    line([(859, 167), (859, 604)], "#c7d5db")
    for i in range(0, 26):
        for j in range(14):
            dot(57+i*30, 190+j*30, 1, "#d6e1e6")

    # Static drum, axle and front flange.
    a, b = ring(.05, -.04), ring(.05, .04)
    poly(a, "#657f90")
    for i in range(-18, 31):
        c = int(127+40*math.cos((i+5)*math.pi/48))
        poly([a[i], b[i], b[i+1], a[i+1]], (c, c+20, c+32))
    for r, z, color in [(.05, .04, "#465f72"), (.048, .04, "#cbdae1"),
                        (.041, .04, "#a3bac6"), (.039, .04, "#bbced8"),
                        (.02, .04, "#7a95a5"), (.017, .041, "#2c4356"),
                        (.010, .042, "#e4eef2")]:
        poly(ring(r, z), color)
    # Actual cross-width elements, including the two outer edges.
    p = [list(map(view, row)) for row in frames[f]]
    for i in range(50):
        for j in range(4):
            poly([p[i][j], p[i+1][j], p[i+1][j+1], p[i][j+1]],
                 ("#fc8b43", "#f76d29", "#f76d29", "#ff8a42")[j])
        line(p[i], "#d4521a", .65)
    for j in range(5):
        line([r[j] for r in p], "#a23717" if j in (0, 4) else "#ffb371", 2 if j in (0, 4) else 1)
    for i, col in [(0, ink), (-1, green)]:
        line(p[i], col, 13)
        for x, y in (p[i][0], p[i][-1]):
            dot(x, y, 6.5, col)
            dot(x, y, 2, "white")
    for x, col, name in [(55, ink, "Anchor"), (200, green, "Driven end"), (393, orange, "Simulated mesh")]:
        dot(x+5, 594, 5, col)
        label(x+20, 594, name, 16, dim)

    label(906, 186, "NORMAL FORCE SUM", 16, dim, True, True)
    label(903, 241, f"{force[f]:.3f} N", 42, ink, True)
    for i in range(3):
        y = 416-64*i
        line([(910, y), (1198, y)], "#cad8de")
        label(1209, y, str(i), 14, dim, mono=True)
    curve = [(910+288*i/120, 416-64*force[i]) for i in range(f+1)]
    if f:
        line(curve, green, 3)
    dot(*curve[-1], 5, green)
    for j in range(5):
        label(906+72*j, 440, str(j)+(" s" if j == 4 else ""), 14, dim, mono=True)
    label(905, 501, "DRIVEN END  /  X, Y", 16, dim, True, True)
    x, y, _ = frames[f][-1][2]
    label(904, 546, f"{x*1000:.1f}, {y*1000:.1f} mm", 25, ink, True)
    line([(50, 631), (1230, 631)], "#d4dfe4", 4)
    line([(50, 631), (50+1180*f/120, 631)], green, 4)
    label(50, 673, "01   SETTLE" if f < 15 else "02   WRAP" if f <= 100 else "03   HOLD",
          18, green, True, True)
    label(870, 673, f"0.5×    /    SIM TIME  {f/30:4.2f} s",
          17, dim, mono=True)
    return im.resize((W, H), Image.Resampling.LANCZOS)


def main():
    frames, forces = [], []
    with Path("build/motion.csv").open() as stream:
        for f, i, j, x, y, z, load in csv.reader(list(stream)[1:]):
            if i == "0" and j == "0":
                frames.append([])
                forces.append(float(load))
            if j == "0":
                frames[-1].append([])
            frames[-1][-1].append((float(x), float(y), float(z)))
    if len(frames) != 121:
        raise ValueError("Run make test before rendering")
    render(frames, forces, 116).save("build/preview.png")
    args = [os.getenv("FFMPEG", "ffmpeg"), "-loglevel", "error", "-y", "-f", "rawvideo",
            "-pix_fmt", "rgb24", "-s", f"{W}x{H}", "-r", "15", "-i", "-", "-an",
            "-c:v", "libx264", "-threads", "3", "-crf", "17", "-pix_fmt", "yuv420p",
            "-movflags", "+faststart", "build/demo.mp4"]
    with subprocess.Popen(args, stdin=subprocess.PIPE) as proc:
        for i in range(len(frames)):
            proc.stdin.write(render(frames, forces, i).tobytes())
    if proc.returncode:
        raise SystemExit(proc.returncode)


if __name__ == "__main__":
    main()
