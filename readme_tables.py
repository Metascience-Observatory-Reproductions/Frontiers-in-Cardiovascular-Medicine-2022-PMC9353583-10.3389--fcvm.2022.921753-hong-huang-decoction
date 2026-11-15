"""Build the tables of README.md from compare.csv, not_reproduced.csv and data_sheet_1_values.csv.
Writes blocks.csv and prints the block summary table or the side-by-side table; run `python replay.py` first.

Run:  python readme_tables.py [blocks|example]
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import replay

HERE = Path(__file__).resolve().parent
TIMES = ["before", "3 months", "6 months"]
GROUPS = {"试验组": "treatment", "对照组": "placebo"}


def read(name):
    return list(csv.DictReader(open(HERE / name, newline="", encoding="utf-8")))


def block_records():
    comp = read("compare.csv")
    info = {(r["sheet"], r["cell"]): r for r in read("data_sheet_1_values.csv")}
    n_claimed = defaultdict(int)
    for r in comp:
        n_claimed[int(r["block"])] += 1
    recs = []
    for bi, (sheet, col, r0, r1, start, a, b, dec, claimed, shift) in enumerate(replay.BLOCKS, 1):
        r = info[(sheet, f"{col}{claimed[0]}")]
        recs.append(dict(block=bi, sheet=sheet, column=col, marker=r["marker"], group=GROUPS[r["group"]],
                         time=TIMES[int(r["time_index"])], segment_rows=f"{r0}-{r1}", stream_offset=start, a=f"{a:g}",
                         b=f"{b:g}", decimals="unrounded" if dec is None else dec, shift=f"{shift:g}",
                         claimed_cells=n_claimed[bi], claimed_rows=" ".join(map(str, claimed))))
    return recs


def write_blocks_csv():
    recs = block_records()
    with open(HERE / "blocks.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(recs[0]))
        w.writeheader()
        w.writerows(recs)


def blocks_table():
    """one row per marker and group: stream offset (claimed cells) for before, 3 months, 6 months"""
    cells = defaultdict(dict)
    order = []
    for r in block_records():
        key = (r["sheet"], r["marker"], r["group"])
        if key not in order:
            order.append(key)
        cells[key][r["time"]] = f"{r['stream_offset']} ({r['claimed_cells']})"
    out = ["| sheet | marker | group | before | 3 months | 6 months |", "|---|---|---|---|---|---|"]
    for key in order:
        out.append("| " + " | ".join(key) + " | " + " | ".join(cells[key].get(t, "-") for t in TIMES) + " |")
    return "\n".join(out)


def example_table():
    """TNF-a, SOD, GLS and LDH columns, every row of the sheet segment."""
    comp = {(r["sheet"], r["cell"]): r for r in read("compare.csv")}
    nrep = {(r["sheet"], r["cell"]): r for r in read("not_reproduced.csv")}
    info = {(r["sheet"], r["cell"]): r for r in read("data_sheet_1_values.csv")}
    cols = [("TNF-A", "I", "TNF-a, placebo, before", 2), ("SOD", "G", "SOD, placebo, before", None),
            ("EF and GLS", "G", "GLS, treatment, before", 2), ("Myocardial enzym", "Q", "LDH, placebo, before", 0)]
    out = ['<table>', '<tr><th rowspan="2">sheet row</th>']
    for sheet, c, label, _d in cols:
        out.append(f'<th colspan="2">{label} (sheet "{sheet}", column {c})</th>')
    out.append("</tr><tr>" + "<th>published</th><th>generated</th>" * len(cols) + "</tr>")
    for row in list(range(2, 7)) + [None] + list(range(26, 28)):
        if row is None:
            out.append('<tr><td>...</td>' + "<td>...</td><td>...</td>" * len(cols) + "</tr>")
            continue
        out.append(f"<tr><td>{row}</td>")
        for sheet, c, label, dec in cols:
            cell = f"{c}{row}"
            if (sheet, cell) not in info:
                out.append("<td>-</td><td>-</td>")
                continue
            p = float(info[(sheet, cell)]["value"])
            fmt = (lambda v: f"{v:.12g}") if dec is None else (lambda v, d=dec: f"{v:.{d}f}")
            if (sheet, cell) in comp:
                out.append(f"<td>{fmt(p)}</td><td><b>{fmt(float(comp[(sheet, cell)]['generated']))}</b></td>")
            else:
                g = float(nrep[(sheet, cell)]["generated"])
                out.append(f"<td>{fmt(p)}</td><td><i>({fmt(g)})</i></td>")
        out.append("</tr>")
    out.append("</table>")
    return "\n".join(out)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "blocks"
    write_blocks_csv()
    print(blocks_table() if what == "blocks" else example_table())
