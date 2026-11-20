"""Regenerate the 224 plotted coordinates of Figure 2B (PCoA scatter) of Wang, Tao & Zhu,
"Effects of functional dietary fiber supplementation combined with home-based exercise on gut
microbiota diversity and low-grade inflammation in urban sedentary adults", Frontiers in Nutrition
13:1769785 (2026), https://doi.org/10.3389/fnut.2026.1769785, from MATLAB's random stream.

The program that reproduces the figure is (MATLAB):

    rng(789);  n = 28;
    INT (BL):   PCoA1 = -0.05 + 0.045*randn(n,1);  PCoA2 =  0.01 + 0.04*randn(n,1);
    CTR (BL):   PCoA1 =  0.00 + 0.045*randn(n,1);  PCoA2 = -0.02 + 0.04*randn(n,1);
    INT (W24):  PCoA1 =  0.18 + 0.035*randn(n,1);  PCoA2 =  0.12 + 0.035*randn(n,1);
    CTR (W24):  PCoA1 = -0.15 + 0.035*randn(n,1);  PCoA2 = -0.12 + 0.035*randn(n,1);

i.e. one stream of 224 standard normal draws, PCoA1 then PCoA2 of each group in legend order.

MATLAB's randn has no public specification, so it is re-implemented below on the raw 32-bit
outputs of the Mersenne Twister (NumPy's legacy RandomState supplies those); the same
re-implementation reproduces the draws exported from MATLAB itself (checks.py).

The "published" values are the marker positions read from the article PDF by
extract_figure_points.py (<name>.csv), converted to axis units with the tick marks. The PDF stores
positions to 0.001 pt, so a value counts as reproduced when it lies within 0.01 pt (about 4e-5 axis
units) of the generated one, as in other reproductions of plotted points.

Run:  python replay.py     (needs only numpy; exits non-zero unless every value reproduces)
Writes compare.csv (published, generated, diff for every plotted coordinate).
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POINTS = HERE / "Frontiers-in-Nutrition-2026-PMC12997537-10.3389--fnut.2026.1769785-pcoa-scatter-points.csv"
SEED, N = 789, 28
TOL_PT = 0.01                       # tolerance in PDF points

# (group, PCoA1 mean, PCoA1 sd, PCoA2 mean, PCoA2 sd): stream order
GROUPS = [
    ("INT (BL)", -0.05, 0.045, 0.01, 0.04),
    ("CTR (BL)", 0.00, 0.045, -0.02, 0.04),
    ("INT (W24)", 0.18, 0.035, 0.12, 0.035),
    ("CTR (W24)", -0.15, 0.035, -0.12, 0.035),
]

# ---------------------------------------------------------------- MATLAB randn (ziggurat on MT19937)
R_TAIL = 3.6541528853610088        # start of the tail (Marsaglia & Tsang, 256 layers)


def _ziggurat_tables():
    M = 2.0 ** 52
    v = R_TAIL * math.exp(-R_TAIL ** 2 / 2) + math.sqrt(math.pi / 2) * math.erfc(R_TAIL / math.sqrt(2))
    w, k, f = [0.0] * 256, [0.0] * 256, [0.0] * 256
    x1 = R_TAIL
    w[255], f[255] = x1 / M, math.exp(-0.5 * x1 * x1)
    k[0], w[0], f[0] = int(x1 * f[255] / v * M), v / f[255] / M, 1.0
    for i in range(254, 0, -1):
        x = math.sqrt(-2 * math.log(v / x1 + f[i + 1]))
        k[i + 1], w[i], f[i] = int(x / x1 * M), x / M, math.exp(-0.5 * x * x)
        x1 = x
    k[1] = 0.0
    return w, k, f


def matlab_randn(n, seed):
    """n draws of MATLAB's randn after rng(seed).  Per draw: two 32-bit words a, b;
    layer = (b >> 24) + 1 mod 256; mantissa = ((a >> 3) << 24 | b & 0xFFFFFF) - 2**52 (53 bits,
    signed); accepted when below the layer's bound, else a wedge test with one 53-bit uniform
    (two words) or, in the base layer, the tail algorithm (two uniforms per try)."""
    w, k, f = _ziggurat_tables()
    words = np.random.RandomState(seed).randint(0, 2 ** 32, size=int(n * 2.4) + 400, dtype=np.uint32)
    words = [int(x) for x in words]
    pos = 0

    def nxt():
        nonlocal pos
        pos += 1
        return words[pos - 1]

    def u53():
        a, b = nxt() >> 5, nxt() >> 6
        return (a * 67108864.0 + b) / 9007199254740992.0

    out = np.empty(n)
    for j in range(n):
        while True:
            a, b = nxt(), nxt()
            layer = ((b >> 24) + 1) & 255
            q = (((a >> 3) << 24) | (b & 0xFFFFFF)) - 2 ** 52
            x = q * w[layer]
            if abs(q) < k[layer]:
                break
            if layer == 0:                                   # tail
                while True:
                    xx, yy = -math.log(u53()) / R_TAIL, -math.log(u53())
                    if yy + yy >= xx * xx:
                        break
                x = (R_TAIL + xx) if q > 0 else -(R_TAIL + xx)
                break
            if f[layer] + u53() * (f[layer - 1] - f[layer]) < math.exp(-0.5 * x * x):
                break
        out[j] = x
    return out


def generate():
    """{(group, axis): 28 generated coordinates}, drawn in stream order."""
    z = matlab_randn(8 * N, SEED).reshape(8, N)
    gen, row = {}, 0
    for g, ax_m, ax_s, ay_m, ay_s in GROUPS:
        gen[(g, "PCoA1")] = ax_m + ax_s * z[row]
        gen[(g, "PCoA2")] = ay_m + ay_s * z[row + 1]
        row += 2
    return gen


def main():
    pts = list(csv.DictReader(open(POINTS, encoding="utf-8")))
    # axis units per PDF point (the PCoA columns are a linear image of the PDF coordinates)
    scale = {}
    for axis, col in (("PCoA1", "x_pt"), ("PCoA2", "y_pt")):
        pt = np.array([float(r[col]) for r in pts])
        v = np.array([float(r[axis]) for r in pts])
        scale[axis] = abs(np.polyfit(pt, v, 1)[0])
    gen = generate()
    out, bad, worst = [], 0, 0.0
    stream = {}
    row = 0
    for g, *_ in GROUPS:
        stream[(g, "PCoA1")], stream[(g, "PCoA2")] = row * N, (row + 1) * N
        row += 2
    for g, *_ in GROUPS:
        rows = [r for r in pts if r["group"] == g]
        assert len(rows) == N, (g, len(rows))
        for axis in ("PCoA1", "PCoA2"):
            tol = TOL_PT * scale[axis]
            for i, r in enumerate(rows):
                pub, gv = float(r[axis]), float(gen[(g, axis)][i])
                d = pub - gv
                bad += abs(d) > tol
                worst = max(worst, abs(d) / scale[axis])
                out.append({"group": g, "point": i + 1, "axis": axis, "draw": stream[(g, axis)] + i,
                            "published": r[axis], "generated": repr(gv),
                            "diff": "0" if d == 0 else f"{d:.2e}"})
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    for g, *_ in GROUPS:
        for axis in ("PCoA1", "PCoA2"):
            n_ok = sum(1 for o in out if o["group"] == g and o["axis"] == axis and abs(float(o["diff"])) <= TOL_PT * scale[axis])
            print(f"{g} {axis}: {n_ok} of {N} reproduced (draws {stream[(g, axis)]}-{stream[(g, axis)] + N - 1})")
    n = len(out)
    print(f"\n{n - bad} of {n} plotted coordinates reproduced within {TOL_PT} pt "
          f"(largest difference {worst:.4f} pt).")
    sys.exit(0 if bad == 0 else 1)


if __name__ == "__main__":
    main()
