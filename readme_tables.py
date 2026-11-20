"""Print the HTML table of the README (published vs generated, from compare.csv)."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
groups = ["INT (BL)", "CTR (BL)", "INT (W24)", "CTR (W24)"]
by = {(r["group"], r["axis"], int(r["point"])): r for r in rows}
show = [1, 2, 3, 28]
out = ["<table>", "<tr><th rowspan=\"3\">point</th>" + "".join(f"<th colspan=\"4\">{g}</th>" for g in groups) + "</tr>"]
out.append("<tr>" + "".join("<th colspan=\"2\">PCoA1</th><th colspan=\"2\">PCoA2</th>" for _ in groups) + "</tr>")
out.append("<tr>" + "<th>published</th><th>generated</th>" * 8 + "</tr>")
for i in show:
    cells = []
    for g in groups:
        for ax in ("PCoA1", "PCoA2"):
            r = by[(g, ax, i)]
            cells += [f"{float(r['published']):.4f}", f"{float(r['generated']):.4f}"]
    out.append(f"<tr><td>{i}</td>" + "".join(f"<td>{c}</td>" for c in cells) + "</tr>")
out.append("</table>")
print("\n".join(out))
