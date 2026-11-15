"""Consistency checks on Data_Sheet_1.xlsx (as transcribed in data_sheet_1_values.csv) that do not
need the generator, except observation 1, which prints the first draws of the replayed stream.

  1. the replayed stream equals MATLAB's documented first randn draws
  2. which cells of each sheet are claimed, and where in each column the stream matches
  3. SOD sheet: every cell with more than two decimals is an unrounded a + b*z, with whole-number a and b
  4. means and SDs recomputed from the sheet against Tables 3-6 of the article
  5. P values recomputed from the sheet against Tables 3-6
  6. patient counts: the sheet, Table 2 and the text
  7. the generator parameters (a, b) of the blocks

The printed table values below were transcribed from Tables 3-6 of the article (Frontiers in
Cardiovascular Medicine 9:921753); "x" marks values the article prints as "<=0.001".
Run:  python checks.py
"""

import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

import replay

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "data_sheet_1_values.csv", newline="", encoding="utf-8")))
VAL = {(r["sheet"], r["cell"]): float(r["value"]) for r in rows}
T, C = "试验组", "对照组"          # treatment group, control (placebo) group


def column(marker, group, k):
    """The 25 values of one marker, group and time index (0 before, 1 after 3 months, 2 after 6 months)."""
    out = [(r["sheet"], r["cell"], float(r["value"])) for r in rows
           if r["marker"] == marker and r["group"] == group and int(r["time_index"]) == k]
    return np.array([v for *_, v in out])


def head(n, text):
    print(f"\n[{n}] {text}")


# ---------------------------------------------------------------- 1. the stream
head(1, "replayed stream against MATLAB's documented first randn draws after rng('default')")
z = replay.matlab_randn(8)
doc = [0.5377, 1.8339, -2.2588, 0.8622, 0.3188, -1.3077, -0.4336, 0.3426]
print("   replayed:", " ".join(f"{v:.4f}" for v in z))
print("   MATLAB  :", " ".join(f"{v:.4f}" for v in doc))
assert all(abs(a - b) < 5e-5 for a, b in zip(z, doc))
print("   equal to four decimals")

# ---------------------------------------------------------------- 2. coverage
head(2, "claimed cells per sheet, and where in each column they are")
per_sheet = defaultdict(lambda: [0, 0])
for (sheet, _), _v in VAL.items():
    per_sheet[sheet][1] += 1
for sheet, col, r0, r1, start, a, b, dec, claimed, shift in replay.BLOCKS:
    per_sheet[sheet][0] += len(claimed)
for sheet, (n, tot) in per_sheet.items():
    print(f"   {sheet:30s} {n:4d} of {tot:4d} numeric cells claimed")
print("   claimed rows per block (sheet column, first-last row of the segment: claimed rows):")
for bi, (sheet, col, r0, r1, start, a, b, dec, claimed, shift) in enumerate(replay.BLOCKS, 1):
    runs, s = [], claimed[0]
    for p, q in zip(claimed, claimed[1:] + [None]):
        if q != p + 1:
            runs.append(f"{s}-{p}" if p != s else f"{s}")
            s = q
    print(f"   {bi:2d} {sheet[:22]:22s} {col:2s} rows {r0}-{r1}, offset {start:4d}: {len(claimed):2d} of {r1 - r0 + 1} claimed: "
          + ",".join(runs))

# ---------------------------------------------------------------- 3. SOD
head(3, "SOD sheet: cells with more than two decimals")


def decimals(x):
    s = repr(x)
    return len(s.split(".")[1]) if "." in s and not s.endswith(".0") else 0


sod = {k: v for k, v in VAL.items() if k[0] == "SOD"}
long_cells = {k for k, v in sod.items() if decimals(v) > 2}
claimed_sod = {("SOD", f"{b[1]}{r}") for b in replay.BLOCKS if b[0] == "SOD" for r in b[8]}
print(f"   {len(sod)} numeric cells; {len(long_cells)} have more than two decimals "
      f"(up to {max(decimals(v) for v in sod.values())}), {len(sod) - len(long_cells)} have two or fewer")
print(f"   the cells with more than two decimals are exactly the claimed cells: {long_cells == claimed_sod}")
zs = replay.matlab_randn(replay.N_DRAWS)
for sheet, col, r0, r1, start, a, b, dec, claimed, shift in replay.BLOCKS:
    if sheet != "SOD":
        continue
    dev = max(abs(VAL[(sheet, f"{col}{r}")] - (a + b * zs[start + r - r0])) for r in claimed)
    print(f"   column {col}: a = {a:g}, b = {b:g}, {len(claimed):2d} unrounded cells, largest |published - (a + b*z)| = {dev:.1e}")
print("   (a published value such as 875.441754856335 has 15 significant digits: it was not typed or rounded to two decimals)")

# ---------------------------------------------------------------- 4 and 5. Tables 3-6
# marker: [(printed mean, printed SD) for before, 3 months, 6 months] for treatment, then control;
#         printed P within group (3 months vs before, 6 months vs before) and between groups (before, 3, 6)
TABLES = {
    "EF": (("Table 3", "LVEF"), [(66.28, 3.02), (66.26, 2.41), (64.96, 2.69)], [(66.76, 1.95), (65.68, 2.34), (65.48, 3.12)],
           [0.970, 0.094], [0.045, 0.060], [0.596, 0.392, 0.531]),
    "GLS": (("Table 4", "GLS (sign dropped)"), [(21.58, 1.21), (20.91, 2.44), (19.95, 1.16)], [(21.77, 1.35), (20.61, 2.03), (19.06, 1.64)],
            [0.22, None], [0.003, None], [0.613, 0.638, 0.03]),
    "CK-MB": (("Table 5", "CK-MB"), [(9.36, 4.01), (9.12, 3.69), (9.28, 2.39)], [(9.56, 3.24), (8.12, 2.82), (8.96, 2.42)],
              [0.715, 0.896], [0.1, 0.505], [0.847, 0.287, 0.640]),
    "LDH": (("Table 5", "LDH"), [(171.40, 42.11), (176.30, 39.24), (169.52, 27.60)], [(174.16, 28.88), (167.30, 31.12), (172.48, 23.76)],
            [0.595, 0.777], [0.461, 0.840], [0.788, 0.371, 0.686]),
    "BNP": (("Table 5", "BNP"), [(15.04, 9.42), (34.96, 17.31), (24.08, 15.63)], [(14.16, 10.40), (56.96, 20.71), (45.20, 18.65)],
            [None, 0.014], [None, None], [0.692, None, None]),
    "SOD": (("Table 6", "SOD"), [(883.50, 164.26), (717.48, 233.11), (689.71, 203.60)], [(887.04, 114.26), (844.56, 150.04), (807.88, 182.10)],
            [0.003, None], [0.228, 0.109], [0.930, 0.026, 0.036]),
    "IL-6": (("Table 6", "IL-6"), [(177.90, 52.22), (110.80, 28.57), (58.04, 22.06)], [(179.60, 54.89), (220.50, 57.8), (194.20, 40.14)],
             [None, None], [None, 0.171], [0.912, None, None]),
    "IL-10": (("Table 6", "IL-10"), [(63.44, 20.24), (137.60, 55.70), (237.90, 94.98)], [(64.68, 36.82), (65.64, 40.23), (68.0, 32.92)],
              [None, None], [0.905, 0.581], [0.883, None, None]),
    "NO": (("Table 6", "NO"), [(85.64, 16.90), (78.18, 22.22), (75.05, 26.39)], [(83.22, 18.19), (65.58, 18.73), (55.83, 19.37)],
           [0.049, 0.043], [None, None], [0.630, 0.035, 0.005]),
    "TNF-a": (("Table 6", "TNF-a"), [(261.10, 70.55), (412.20, 152.10), (301.80, 134.20)], [(251.00, 77.49), (698.70, 284.50), (680.30, 199.60)],
              [None, 0.164], [None, None], [0.634, None, None]),
}
# IL-10 control 6-month mean is printed "68." in the article: the digits after the point are missing.
MEAN_TOL = 0.06        # absolute tolerance used to call a printed mean or SD equal to the recomputed one

head(4, f"mean and SD recomputed from the sheet against Tables 3-6 (equal = both within {MEAN_TOL} of the printed values)")
n_eq = n_all = 0
bad_rows = []
for marker, (tab, t_rows, c_rows, *_p) in TABLES.items():
    for gname, grp, printed in (("treatment", T, t_rows), ("placebo", C, c_rows)):
        for k, (pm, ps) in enumerate(printed):
            x = column(marker, grp, k)
            m, s = x.mean(), x.std(ddof=1)
            ok = abs(m - pm) <= MEAN_TOL and abs(s - ps) <= MEAN_TOL
            n_all += 1
            n_eq += ok
            if not ok:
                bad_rows.append(f"   NOT equal: {tab} {marker} {gname} time {k}: printed {pm} +- {ps}, sheet {m:.2f} +- {s:.2f}")
print(f"   {n_eq} of {n_all} printed mean +- SD pairs (10 markers x 2 groups x 3 times) equal the values recomputed from the sheet")
print("\n".join(bad_rows))

head(5, "P values recomputed from the sheet (between groups: Student t-test; within group: paired t-test, 3 and 6 months vs before)")
P_TOL = 0.0015
n_eq = n_all = 0
bad_rows = []
for marker, (tab, t_rows, c_rows, pw_t, pw_c, pb) in TABLES.items():
    tx = [column(marker, T, k) for k in range(3)]
    cx = [column(marker, C, k) for k in range(3)]
    checks = []
    for k in range(3):
        checks.append((f"between groups, time {k}", pb[k], stats.ttest_ind(tx[k], cx[k]).pvalue))
    for k in (1, 2):
        checks.append((f"treatment, time {k} vs 0", pw_t[k - 1], stats.ttest_rel(tx[k], tx[0]).pvalue))
        checks.append((f"placebo, time {k} vs 0", pw_c[k - 1], stats.ttest_rel(cx[k], cx[0]).pvalue))
    for what, printed, p in checks:
        if printed is None:
            continue
        n_all += 1
        ok = abs(p - printed) <= P_TOL
        n_eq += ok
        if not ok:
            bad_rows.append(f"   NOT equal: {tab} {marker}, {what}: printed {printed}, sheet {p:.3f}")
print(f"   {n_eq} of {n_all} numerically printed P values equal the recomputed ones (within {P_TOL})")
print("\n".join(bad_rows))
print("   (P values printed as '<=0.001' are not compared)")

# ---------------------------------------------------------------- 6. patient counts
head(6, "patient counts")
by_group = defaultdict(set)
for r in rows:
    by_group[(r["sheet"], r["group"])].add(r["id"])
sizes = sorted({len(v) for v in by_group.values()})
print(f"   every sheet has {sizes} patients per group (one size only: {len(sizes) == 1})")
t2 = {"Tumor size": ((16, 9), (15, 10)), "Operation mode": ((11, 11, 3), (11, 12, 2)),
      "Lymphatic metastasis": ((13, 6, 6), (12, 6, 7)), "Chemotherapy regimens": ((6, 9, 10), (6, 8, 11))}
for name, (tx, cx) in t2.items():
    print(f"   Table 2 {name}: treatment {'+'.join(map(str, tx))} = {sum(tx)}, placebo {'+'.join(map(str, cx))} = {sum(cx)}")
print("   the text says 51 patients were enrolled (Results) and Figure 4 is described as 'GLS values of 51 patients';"
      " the sheets and Table 2 count 25 + 25 = 50")

# ---------------------------------------------------------------- 7. parameters
head(7, "generator parameters (a, b) by marker, group and time, and the stream offset of each block's first row")
INFO = {(r["sheet"], r["cell"]): r for r in rows}
print("   sheet        column marker  group  time_index        a        b   offset")
for sheet, col, r0, r1, start, a, b, dec, claimed, shift in replay.BLOCKS:
    r = INFO[(sheet, f"{col}{claimed[0]}")]
    grp = "treat" if r["group"] == T else "plac"
    print(f"   {sheet[:12]:12s} {col:3s}    {r['marker']:6s} {grp:5s}  {r['time_index']}      {a:10g} {b:8g} {start:6d}")
print("   SOD: b = 200, 360, 251 for before, 3 months, 6 months in both groups; a = 888 (both groups, before),"
      " 696 / 863 (3 months, treatment / placebo), 697 / 762 (6 months)")

# ---------------------------------------------------------------- 8. GLS columns
head(8, "GLS columns: the cells above the claimed rows have one decimal; the claimed cells are one-decimal values plus a constant")
for sheet, col, r0, r1, start, a, b, dec, claimed, shift in replay.BLOCKS:
    if sheet != "EF and GLS":
        continue
    first = min(claimed)
    above = [VAL[(sheet, f"{col}{r}")] for r in range(r0, first)]
    n1 = sum(abs(v * 10 - round(v * 10)) < 1e-9 for v in above)
    inside = [VAL[(sheet, f"{col}{r}")] for r in claimed]
    last_digit = {round(v * 100) % 10 for v in inside}
    gap = [r for r in range(first, r1 + 1) if r not in claimed]
    print(f"   column {col}: rows {r0}-{first - 1}: {n1} of {len(above)} cells have one decimal; claimed rows {first}-{r1}"
          + (f" except {gap}" if gap else "") + f": second decimal of every claimed cell in {sorted(last_digit)} (shift {shift:g}); "
          f"a = {a:g}, b = {b:g}")
