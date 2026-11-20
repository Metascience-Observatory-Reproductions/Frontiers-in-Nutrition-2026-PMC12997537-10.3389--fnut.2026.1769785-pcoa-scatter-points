"""Write screen/pcoa_series.csv: the eight plotted series of Figure 2B (PCoA1 and PCoA2 of the four
groups, 28 values each) as columns, for `rngdetect screen` (run from the rngdetect repository:
python -m rngdetect.cli screen <this csv> --deep --jobs 1 --out screen/out)."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
rows = list(csv.DictReader(open(HERE / "Frontiers-in-Nutrition-2026-PMC12997537-10.3389--fnut.2026.1769785-pcoa-scatter-points.csv")))
cols = {}
for g in ("INT (BL)", "CTR (BL)", "INT (W24)", "CTR (W24)"):
    for ax in ("PCoA1", "PCoA2"):
        cols[f"{g} {ax}"] = [r[ax] for r in rows if r["group"] == g]
with open(HERE / "screen" / "pcoa_series.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(cols)
    w.writerows(zip(*cols.values()))
