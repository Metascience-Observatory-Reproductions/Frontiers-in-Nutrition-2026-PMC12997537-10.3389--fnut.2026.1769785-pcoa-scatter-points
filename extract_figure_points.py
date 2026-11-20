"""Read the plotted points of Figure 2B (PCoA scatter, page 7) out of the article PDF.

Needs PyMuPDF (`pip install pymupdf`) and the article PDF saved as
sources/10.3389--fnut.2026.1769785.pdf (open access, not redistributed with this repository).
Writes `Frontiers-in-Nutrition-2026-PMC12997537-10.3389--fnut.2026.1769785-pcoa-scatter-points.csv`:
one row per plotted point with its PDF coordinates (pt, centre of the marker) and its position
on the PCoA1 (x) and PCoA2 (y) axes.

How it works: the four groups of the panel are vector markers drawn one after another:
  INT (BL)   hollow blue circles   (filled ring, 8 Bezier curves, 5.01 pt wide)
  INT (W24)  solid blue circles    (4 Bezier curves, 4.33 pt wide)
  CTR (W24)  solid grey squares    (filled rectangles, 3.51 pt wide)
  CTR (BL)   hollow grey squares   (one stroked path made of 28 rectangles, 2.92 pt wide)
Within a group the markers are kept in the order in which the PDF draws them (the PDF draws the groups in the order INT (BL), INT (W24), CTR (W24), CTR (BL); the CSV lists them in legend order). The axes are calibrated from the tick
marks: the x ticks are the short vertical lines of the bottom axis (-0.3 ... 0.3 in steps of 0.1)
and the y ticks the short horizontal lines of the left axis (-0.2 ... 0.2 in steps of 0.1). The
tick labels are outlined glyphs in the PDF (no text layer), so the label values were read off the
printed figure.

Run:  python extract_figure_points.py
"""

import csv
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.3389--fnut.2026.1769785.pdf"
OUT = HERE / "Frontiers-in-Nutrition-2026-PMC12997537-10.3389--fnut.2026.1769785-pcoa-scatter-points.csv"
PANEL = fitz.Rect(330, 270, 560, 420)   # panel B of Figure 2 on page 7
X_TICKS = (-0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3)
Y_TICKS = (-0.2, -0.1, 0.0, 0.1, 0.2)
GROUPS = ("INT (BL)", "CTR (BL)", "INT (W24)", "CTR (W24)")   # legend order; rows are written in this order


def axis_fits(page):
    """value = a + b * pt for both axes, from the tick marks."""
    xt, yt = [], []
    for d in page.get_drawings(extended=True):
        if d.get("type") != "s" or "rect" not in d or not fitz.Rect(325, 270, 560, 430).intersects(d["rect"]):
            continue
        r = d["rect"]
        for it in d["items"]:
            if it[0] != "l":
                continue
            p, q = it[1], it[2]
            if abs(p.y - q.y) < 1e-6 and 1 < abs(p.x - q.x) < 3 and 328 < min(p.x, q.x) < 331 \
                    and 275 < p.y < 426:
                yt.append(p.y)
            if abs(p.x - q.x) < 1e-6 and 1 < abs(p.y - q.y) < 3 and 425 < p.y < 428 \
                    and 335 < p.x < 491:
                xt.append(p.x)
    xt, yt = sorted(set(round(v, 4) for v in xt)), sorted(set(round(v, 4) for v in yt), reverse=True)
    assert len(xt) == len(X_TICKS) and len(yt) == len(Y_TICKS), (xt, yt)
    bx, ax = np.polyfit(xt, X_TICKS, 1)
    by, ay = np.polyfit(yt, Y_TICKS, 1)
    print(f"x ticks (pt) {xt}\ny ticks (pt) {yt}")
    print(f"PCoA1 = {ax:.6f} + {bx:.8f} * x_pt (largest tick residual "
          f"{np.abs(ax + bx * np.array(xt) - X_TICKS).max():.2e})")
    print(f"PCoA2 = {ay:.6f} + {by:.8f} * y_pt (largest tick residual "
          f"{np.abs(ay + by * np.array(yt) - Y_TICKS).max():.2e})")
    return (ax, bx), (ay, by)


def markers(page):
    """Marker centres of the four groups, in drawing order."""
    out = {g: [] for g in GROUPS}
    for d in page.get_drawings(extended=True):
        if d.get("type") in ("clip", "group") or "rect" not in d:
            continue
        r = d["rect"]
        if not (PANEL.x0 < r.x0 and r.x1 < PANEL.x1 and PANEL.y0 < r.y0 and r.y1 < PANEL.y1):
            continue
        ops = "".join(it[0] for it in d["items"])
        if d["type"] == "f" and ops == "c" * 8 and abs(r.width - 5.01) < 0.05:
            out["INT (BL)"].append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
        elif d["type"] == "f" and ops == "c" * 4 and abs(r.width - 4.33) < 0.05:
            out["INT (W24)"].append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
        elif d["type"] == "f" and ops == "re" and abs(r.width - 3.51) < 0.05:
            out["CTR (W24)"].append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
        elif d["type"] == "s" and set(ops.replace("re", "R")) == {"R"} and len(d["items"]) > 5:
            for it in d["items"]:
                q = it[1]
                out["CTR (BL)"].append(((q.x0 + q.x1) / 2, (q.y0 + q.y1) / 2))
    return out


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the open-access article PDF there first")
    page = fitz.open(str(PDF))[6]
    (ax, bx), (ay, by) = axis_fits(page)
    mk = markers(page)
    rows = []
    for g in GROUPS:
        for i, (x, y) in enumerate(mk[g]):
            rows.append({"group": g, "point": i + 1, "x_pt": f"{x:.4f}", "y_pt": f"{y:.4f}",
                         "PCoA1": f"{ax + bx * x:.6f}", "PCoA2": f"{ay + by * y:.6f}"})
        print(f"{g}: {len(mk[g])} points")
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT.name}: {len(rows)} points")


if __name__ == "__main__":
    main()
