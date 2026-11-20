"""Consistency checks for the Figure 2B reproduction that need no detector.

Run:  python checks.py      (needs numpy; check 6 also needs pymupdf and sources/<doi>.pdf)
"""

import csv
import collections
from pathlib import Path

import numpy as np

from replay import GROUPS, N, POINTS, matlab_randn, SEED

HERE = Path(__file__).resolve().parent
pts = list(csv.DictReader(open(POINTS, encoding="utf-8")))
z = matlab_randn(6000, SEED)
OFFS = {}
for k, (g, *_rest) in enumerate(GROUPS):
    OFFS[(g, "PCoA1")], OFFS[(g, "PCoA2")] = 2 * k * N, (2 * k + 1) * N


def col(g, axis):
    return np.array([float(r[axis]) for r in pts if r["group"] == g])


def pt_scale(axis):
    c = "x_pt" if axis == "PCoA1" else "y_pt"
    return abs(np.polyfit([float(r[c]) for r in pts], [float(r[axis]) for r in pts], 1)[0])


print("1. Free fit of value = a + b*z per series (axis units), against the generator constants")
const = {(g, "PCoA1"): (m1, s1) for g, m1, s1, m2, s2 in GROUPS}
const.update({(g, "PCoA2"): (m2, s2) for g, m1, s1, m2, s2 in GROUPS})
for key, off in OFFS.items():
    v, w = col(*key), z[off:off + N]
    A = np.c_[np.ones(N), w]
    (a, b), *_ = np.linalg.lstsq(A, v, rcond=None)
    res = np.abs(A @ np.array([a, b]) - v).max() / pt_scale(key[1])
    print(f"   {key[0]:10s} {key[1]}  draws {off:3d}-{off + N - 1:3d}  a = {a:+.5f}  b = {b:.5f}"
          f"   constants {const[key][0]:+.2f}, {const[key][1]}   largest residual {res:.4f} pt")

print("\n2. The eight windows tile the stream with no gap")
spans = sorted(OFFS.values())
print(f"   windows start at {spans}; each has {N} draws; covered draws 0-{spans[-1] + N - 1}:",
      all(b - a == N for a, b in zip(spans, spans[1:])) and spans[0] == 0)

print("\n3. Other seeds: the same eight windows against seeds 0-199 (best correlation of any series)")
best = 0.0
for s in range(200):
    if s == SEED:
        continue
    zs = matlab_randn(224, s)
    for key, off in OFFS.items():
        r = abs(np.corrcoef(col(*key), zs[off:off + N])[0, 1])
        best = max(best, r)
print(f"   largest |r| over seeds other than {SEED}: {best:.3f}; seed {SEED}: "
      f"{min(abs(np.corrcoef(col(*k), z[o:o + N])[0, 1]) for k, o in OFFS.items()):.6f} (smallest of the eight)")

print("\n4. Points per group in Figure 2B versus the analysed sample in the paper")
cnt = collections.Counter(r["group"] for r in pts)
print("   plotted:", dict(cnt), "= %d points" % len(pts))
print("   paper (Results, Figure 1 description): 140 randomized, 70 per arm; final analysis 58 (intervention) and 61 (control)")

print("\n5. Independence of x and y within a group, and of baseline and week-24 draws")
for g, *_ in GROUPS:
    print(f"   {g:10s} r(PCoA1, PCoA2) = {np.corrcoef(col(g, 'PCoA1'), col(g, 'PCoA2'))[0, 1]:+.3f}")
print("   r(INT (BL) PCoA1, INT (W24) PCoA1) = %+.3f; r(CTR (BL) PCoA1, CTR (W24) PCoA1) = %+.3f"
      % (np.corrcoef(col("INT (BL)", "PCoA1"), col("INT (W24)", "PCoA1"))[0, 1],
         np.corrcoef(col("CTR (BL)", "PCoA1"), col("CTR (W24)", "PCoA1"))[0, 1]))
print("   (no relation between the baseline and the week-24 series is visible; this is an observation, not a test)")

print("\n6. Every other marker group of 8 or more on pages 5-13 against the first 6000 draws (|r| of the best window)")
pdf = HERE / "sources" / "10.3389--fnut.2026.1769785.pdf"
if not pdf.exists():
    print("   skipped: save the article PDF as", pdf.relative_to(HERE))
else:
    import fitz
    doc = fitz.open(str(pdf))
    rows, top = [], 0.0
    for pn in range(5, 14):
        grp = collections.defaultdict(list)
        for d in doc[pn - 1].get_drawings(extended=True):
            if "rect" not in d or d.get("type") in ("clip", "group"):
                continue
            r = d["rect"]
            if 1 < r.width < 9 and 1 < r.height < 9 and abs(r.width - r.height) < 0.2:
                ops = "".join(it[0] for it in d["items"])
                ops = "c*" if len(ops) > 10 and set(ops) == {"c"} else ops
                grp[(d["type"], ops, round(r.width, 1), str(d.get("fill"))[:28])].append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
        for k, v in grp.items():
            if len(v) < 8:
                continue
            v = np.array(v)
            for ax in (0, 1):
                s = v[:, ax]
                if np.ptp(s) < 1e-6:
                    continue
                n = len(s)
                zz = np.lib.stride_tricks.sliding_window_view(z, n)
                r = ((zz - zz.mean(1, keepdims=True)) / zz.std(1, keepdims=True)) @ ((s - s.mean()) / s.std()) / n
                rows.append((pn, n, "xy"[ax], int(np.argmax(np.abs(r))), float(np.abs(r).max())))
    fig2b = [r for r in rows if r[0] == 7 and r[1] == 28]
    others = [r for r in rows if not (r[0] == 7 and r[1] == 28)]
    print(f"   Figure 2B groups (page 7, 28 markers; the stroked squares of CTR (BL) are one path and not in this scan): {len(fig2b)} series, |r| >= {min(r[4] for r in fig2b):.5f}")
    print(f"   {len(others)} other series ({min(r[1] for r in others)}-{max(r[1] for r in others)} markers): "
          f"largest |r| = {max(r[4] for r in others):.3f} (none reaches 0.999; the Figure 2B series are at 1.00000)")
