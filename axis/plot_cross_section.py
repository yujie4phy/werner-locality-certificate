"""Plot the (x3, y3) section of the Werner locality certificate in Appendix D.

From the repository root, install the optional plotting dependencies and run

    python3 -m pip install numpy matplotlib contourpy
    python3 axis/plot_cross_section.py

The script reads axis/partition.json and writes a vector PDF and a 600 dpi
PNG beside it. Add --png-from-pdf to render the PNG from the PDF with
Poppler's pdftoppm, as used for the manuscript PNG. Add --paper for shorter
headings and a per-box legend. See --help for slice and zoom parameters.

The rectangles use the exact bisections of the certificate. The hatching
uses a numerical contour for illustration only. Verification is independent
of this script and uses only the Python standard library.
"""
import argparse
import json
import subprocess
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import ConnectionPatch, Patch, PathPatch, Rectangle
from matplotlib.path import Path as PlotPath
from contourpy import contour_generator  # Installed with Matplotlib.


HERE = Path(__file__).resolve().parent
DEFAULT = (Fraction(1, 40), Fraction(-1, 10), Fraction(-41, 50))
ZOOM = (-0.30, 0.30, 0.42, 1.02)
COLORS = {"i": "#e3e3e3", "ii": "#f0a12c", "iii": "#8fbce6"}


def slice_boxes(tree, fixed):
    """Intersect the five-dimensional tree with x2, x4 and y4 fixed.

    The split coordinates are (x2, x3, y3, x4, y4). Midpoints are exact.
    If a fixed coordinate lies on a split, display its upper child only.
    This tie convention does not affect the supplied example.
    """
    q, s, t = fixed
    values = (q, None, None, s, t)

    def visit(node, intervals):
        if not isinstance(node, list):
            kind = "i" if node is None else "ii" if node == "cap" else "iii"
            yield (*intervals[1], *intervals[2], kind)
            return
        k, left, right = node
        a, b = intervals[k]
        mid = (a + b) / 2
        if values[k] is None or values[k] < mid:
            child = intervals.copy()
            child[k] = (a, mid)
            yield from visit(left, child)
        if values[k] is None or values[k] >= mid:
            child = intervals.copy()
            child[k] = (mid, b)
            yield from visit(right, child)

    root = [(Fraction(0), Fraction(3, 4))] + [(Fraction(-1), Fraction(1))] * 4
    return list(visit(tree, root))


def admissibility_margin(x, y, q, s, t):
    """Pointwise admissibility in the north-pole chart, independent of the tree.

    Write (x,y)=(x3,y3), (q,s,t)=(x2,x4,y4). Up to a common positive
    factor, the following weights solve sum_i w_i p_i = 0. The first two
    margins impose the unit disk and w3 >= w4. The next two impose the
    other weight tests. The last two impose p1.p2 <= p2.p3 <= p1.p3.
    The zero contour draws the boundary, including limiting points.
    """
    r = x*x + y*y
    d = s*s + t*t
    R = (1 - r) / (1 - d)
    v = -(x + s*R) / q
    w1 = (1 - q*q)*v - 2*(y + t*R)
    w2 = (1 + q*q)*v
    w4 = (1 + d)*R                     # w3 = 1 + r
    margin = np.minimum(1 - r, r - d)   # w3 - w4 = 2(r-d)/(1-d)
    margin = np.minimum(margin, q*(w1 - w4))
    margin = np.minimum(margin, q*(w2 - w4))
    margin = np.minimum(margin, (1 - q*q)*(x*x + (1 - y)**2) + 4*q*x)
    return np.minimum(margin, y - q*x)


def admissible_paths(fixed, grid):
    """Calculate a vector contour once for both panels. Block rows save RAM."""
    q, s, t = map(float, fixed)
    u = np.linspace(-1.002, 1.002, grid)
    z = np.empty((grid, grid))
    for i in range(0, grid, 64):
        z[i:i+64] = admissibility_margin(u[None, :], u[i:i+64, None], q, s, t)
    gen = contour_generator(x=u, y=u, z=z, fill_type="OuterCode")
    polygons, codes = gen.filled(0.0, 2.0)  # The margin never exceeds 1.
    return [PlotPath(vertices, code) for vertices, code in zip(polygons, codes)]


def draw(boxes, paths, fixed, zoom, paper):
    """Draw the full section and the enlarged region at equal axis scales."""
    width, height = 1372, 834 if paper else 872
    scale = 168  # pixels per inch at the reference size
    fig = plt.figure(figsize=(width/scale, height/scale), dpi=scale)
    left, right = [fig.add_axes((x/width, 225.1/height, 553.6/width, 553.6/height))
                   for x in (132, 706.7)]
    x0, x1, y0, y1 = zoom
    if x1 <= x0 or y1 <= y0:
        raise ValueError("The zoom bounds must be increasing.")
    for ax, limits, lw in [(left, (-1.05, 1.05, -1.05, 1.05), 0.7),
                           (right, zoom, 1.45)]:
        ax.set_xlim(*limits[:2])
        ax.set_ylim(*limits[2:])
        ax.set_aspect("equal", adjustable="box")
        for a, b, c, d, kind in boxes:
            ax.add_patch(Rectangle((float(a), float(c)), float(b-a), float(d-c),
                                   facecolor=COLORS[kind], edgecolor="white", lw=lw))
        for path in paths:
            ax.add_patch(PathPatch(path, facecolor="none", edgecolor="#141414",
                                   hatch="////", lw=1.65, joinstyle="round", zorder=3))
        ax.set_xlabel(r"$x_3$", fontsize=12.15, labelpad=4)
        ax.set_ylabel(r"$y_3$", fontsize=12.15, labelpad=4)
        ax.tick_params(labelsize=10.15, width=0.6, length=3.5, pad=4)

    ticks = [-1, -0.5, 0, 0.5, 1]
    left.set_xticks(ticks)
    left.set_yticks(ticks)
    right.yaxis.tick_right()
    right.yaxis.set_label_position("right")
    if tuple(zoom) == ZOOM:
        right.set_xticks([-0.2, -0.1, 0.0, 0.1, 0.2])
        right.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
        if fixed == DEFAULT:
            for x, y, label in [(0.1875, 0.75, "(i)"), (0.075, 0.941, "(ii)"),
                                (-0.125, 0.5625, "(iii)")]:
                right.text(x, y, label, ha="center", va="center", fontsize=12.2)

    left.add_patch(Rectangle((x0, y0), x1-x0, y1-y0, fill=False,
                             edgecolor="#191919", lw=1.25, zorder=4))
    for y in (y0, y1):
        fig.add_artist(ConnectionPatch(xyA=(x1, y), coordsA=left.transData,
                                       xyB=(x0, y), coordsB=right.transData,
                                       color="#686868", lw=0.9, clip_on=False))

    q, s, t = map(float, fixed)
    if paper:
        titles = ("(a) Full cross-section", "(b) Enlarged region")
        labels = ["(i) No admissible tetrahedron", r"(iii) One $\mathsf{K}$ per box",
                  "(ii) One axis per box", "Admissible tetrahedra"]
    else:
        titles = ("Whole cross-section\n" + rf"$(x_2={q:g},\,x_4={s:g},\,y_4={t:g})$",
                  "The framed part,\nenlarged")
        labels = ["type (i): no valid tetrahedron", "type (iii): covered by one K",
                  "type (ii): covered by one axis", "valid tetrahedra"]
    for ax, title in zip((left, right), titles):
        ax.set_title(title, loc="left", fontsize=12.2, pad=6.5)

    handles = [Patch(facecolor=COLORS[k], edgecolor=edge, lw=0.65)
               for k, edge in [("i", "#bdbdbd"), ("iii", "#91b7d9"), ("ii", "#d89122")]]
    handles.append(Patch(facecolor="white", edgecolor="#141414", hatch="////", lw=0.7))
    fig.legend(handles, labels, ncol=2, frameon=False, loc="center",
               bbox_to_anchor=(0.5, 56/height), fontsize=11.2,
               columnspacing=2, handlelength=2, handletextpad=0.8)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partition", type=Path, default=HERE/"partition.json")
    parser.add_argument("--out", type=Path, default=HERE, help="Output directory")
    parser.add_argument("--paper", action="store_true", help="Use concise manuscript labels")
    for name, value in zip(("x2", "x4", "y4"), DEFAULT):
        parser.add_argument("--"+name, type=Fraction, default=value,
                            help=f"Fixed coordinate (default {float(value):g})")
    parser.add_argument("--zoom", type=float, nargs=4, default=ZOOM,
                        metavar=("XMIN", "XMAX", "YMIN", "YMAX"))
    parser.add_argument("--grid", type=int, default=3007, help="Contour samples per axis")
    parser.add_argument("--dpi", type=int, default=600, help="PNG resolution (default 600)")
    parser.add_argument("--png-from-pdf", action="store_true",
                        help="Render the PDF with Poppler pdftoppm instead of Matplotlib for PNG output")
    args = parser.parse_args()
    fixed = (args.x2, args.x4, args.y4)
    if not 0 < args.x2 <= Fraction(3, 4) or args.x4**2 + args.y4**2 >= 1:
        parser.error("Require 0 < x2 <= 3/4 and x4^2 + y4^2 < 1.")
    if args.grid < 100 or args.dpi <= 0:
        parser.error("Require --grid >= 100 and --dpi > 0.")
    tree = json.loads(args.partition.read_text(encoding="utf-8"))
    boxes = slice_boxes(tree, fixed)
    counts = Counter(box[-1] for box in boxes)
    if sum((b-a)*(d-c) for a, b, c, d, _ in boxes) != 4:
        raise ValueError("The projected areas do not add up to the area of the square.")
    print(f"{len(boxes)} boxes. " + ", ".join(f"({k}) {counts[k]}" for k in COLORS))
    paths = admissible_paths(fixed, args.grid)
    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
                         "axes.linewidth": 0.65, "hatch.linewidth": 1.0,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "axes.unicode_minus": True})
    fig = draw(boxes, paths, fixed, tuple(args.zoom), args.paper)
    stem = "Werner_cross_section" + ("_paper" if args.paper else "")
    args.out.mkdir(exist_ok=True, parents=True)
    pdf = args.out / (stem + ".pdf")
    png_stem = args.out / f"{stem}_{args.dpi}dpi"
    fig.savefig(pdf, metadata={"CreationDate": None})
    if args.png_from_pdf:
        subprocess.run(["pdftoppm", "-r", str(args.dpi), "-singlefile", "-png",
                        str(pdf), str(png_stem)], check=True)
    else:
        fig.savefig(str(png_stem) + ".png", dpi=args.dpi)
    plt.close(fig)


if __name__ == "__main__":
    main()
