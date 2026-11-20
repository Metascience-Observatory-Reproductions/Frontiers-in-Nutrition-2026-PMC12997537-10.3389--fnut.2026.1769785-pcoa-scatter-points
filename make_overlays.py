"""Overlay the generated values on Figure 2B (PCoA scatter, page 7) of the article PDF.

Left: the figure as published. Right: the same crop with
  - a red ring around every published point whose PCoA1 and PCoA2 replay.py both reproduces,
  - a black + at the generated (PCoA1, PCoA2), converted to the page with the axis calibration of
    extract_figure_points.py,
  - a grey ring around every extracted point that is not reproduced (none),
  - a label on each group with its stream positions and constants.
Also writes a close-up of the crowded baseline groups. Needs PyMuPDF, NumPy and matplotlib.
Run replay.py first (it writes compare.csv); then:  python make_overlays.py
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from replay import GROUPS, N, POINTS, TOL_PT  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.3389--fnut.2026.1769785.pdf"
OUT = HERE / "overlays"
ZOOM = 6                                   # render scale (pixels per pt)
CLIP = fitz.Rect(300, 268, 545, 450)       # panel B with axes, axis titles and legend
RED = "#d62728"


def render(page, clip):
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def main():
    OUT.mkdir(exist_ok=True)
    pts = list(csv.DictReader(open(POINTS, encoding="utf-8")))
    cmp_ = {(r["group"], int(r["point"]), r["axis"]): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    # page position (pt) as a linear function of the axis value, from the extraction itself
    cal = {}
    for axis, col in (("PCoA1", "x_pt"), ("PCoA2", "y_pt")):
        cal[axis] = np.polyfit([float(r[axis]) for r in pts], [float(r[col]) for r in pts], 1)  # pt = c0*value + c1
    d, worst = [], 0.0
    for r in pts:
        key = (r["group"], int(r["point"]))
        c1, c2 = cmp_[key + ("PCoA1",)], cmp_[key + ("PCoA2",)]
        ok = all(abs(float(c["diff"])) <= TOL_PT * abs(1 / cal[c["axis"]][0]) for c in (c1, c2))
        gx = np.polyval(cal["PCoA1"], float(c1["generated"]))
        gy = np.polyval(cal["PCoA2"], float(c2["generated"]))
        d.append({"group": r["group"], "x": float(r["x_pt"]), "y": float(r["y_pt"]), "gx": gx, "gy": gy, "ok": ok})
        worst = max(worst, abs(gx - float(r["x_pt"])), abs(gy - float(r["y_pt"])))
    rep = [p for p in d if p["ok"]]
    other = [p for p in d if not p["ok"]]
    page = fitz.open(str(PDF))[6]
    img = render(page, CLIP)
    ext = [CLIP.x0, CLIP.x1, CLIP.y1, CLIP.y0]

    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec=RED, label="published point, reproduced"),
        Line2D([], [], ls="", marker="+", color="black", label="generated value"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="0.55", label="published point, not reproduced"),
    ]
    title = f"Figure 2B: {len(rep)} of {len(d)} points reproduced by MATLAB rng(789); randn"

    def draw(ax, s_ring, s_plus):
        if other:
            ax.scatter([p["x"] for p in other], [p["y"] for p in other], s=s_ring, facecolors="none",
                       edgecolors="0.55", linewidths=0.7)
        ax.scatter([p["x"] for p in rep], [p["y"] for p in rep], s=s_ring, facecolors="none", edgecolors=RED,
                   linewidths=0.8)
        ax.scatter([p["gx"] for p in rep], [p["gy"] for p in rep], s=s_plus, marker="+", color="black",
                   linewidths=0.7)

    fig, axes = plt.subplots(1, 2, figsize=(15, 6.2), dpi=170)
    for ax in axes:
        ax.imshow(img, extent=ext, interpolation="lanczos")
        ax.set_xlim(CLIP.x0, CLIP.x1)
        ax.set_ylim(CLIP.y1, CLIP.y0)
        ax.axis("off")
    axes[0].set_title("Figure 2B as published", fontsize=11)
    axes[1].set_title(title, fontsize=11)
    draw(axes[1], 40, 22)
    lines = []
    for k, (g, m1, s1, m2, s2) in enumerate(GROUPS):
        if any(p["group"] == g for p in rep):
            lines.append(f"{g}: draws {2 * k * N}-{(2 * k + 2) * N - 1};  PCoA1 = {m1:g} + {s1:g} z,  PCoA2 = {m2:g} + {s2:g} z")
    fig.text(0.53, 0.235, "\n".join(lines), ha="left", va="top", fontsize=7.5, color=RED, linespacing=1.5,
             bbox=dict(boxstyle="round,pad=0.4", fc="white", ec=RED, lw=0.5))
    fig.legend(handles=handles, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.0), fontsize=8, frameon=False)
    fig.text(0.5, 0.075, f"largest distance between a published point and its generated value: {worst:.4f} pt",
             ha="center", fontsize=7.5, color="0.3")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.90, bottom=0.25, wspace=0.03)
    fig.savefig(OUT / "figure_2_overlay.png")
    plt.close(fig)

    # close-up of the crowded baseline groups
    base = [p for p in d if p["group"] in ("INT (BL)", "CTR (BL)")]
    zc = fitz.Rect(min(p["x"] for p in base) - 6, min(p["y"] for p in base) - 6,
                   max(p["x"] for p in base) + 6, max(p["y"] for p in base) + 6)
    zi = render(page, zc)
    fz, axz = plt.subplots(figsize=(6.5, 6.5 * zc.height / zc.width + 0.7), dpi=200)
    axz.imshow(zi, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
    inside = lambda p: zc.x0 < p["x"] < zc.x1 and zc.y0 < p["y"] < zc.y1
    zr = [p for p in rep if inside(p)]
    axz.scatter([p["x"] for p in zr], [p["y"] for p in zr], s=170, facecolors="none", edgecolors=RED, linewidths=0.9)
    axz.scatter([p["gx"] for p in zr], [p["gy"] for p in zr], s=90, marker="+", color="black", linewidths=0.9)
    axz.set_xlim(zc.x0, zc.x1)
    axz.set_ylim(zc.y1, zc.y0)
    axz.axis("off")
    axz.set_title("Figure 2B, baseline groups (close-up): red ring = published point, black + = generated value",
                  fontsize=7)
    fz.tight_layout()
    fz.savefig(OUT / "figure_2_zoom_baseline.png")
    plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")), f"; {len(rep)} of {len(d)} points reproduced")


if __name__ == "__main__":
    main()
