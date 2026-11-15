"""Regenerate values in Data_Sheet_1.xlsx (the supplementary spreadsheet) of Cao et al., "Effects of the
Chinese herbal medicine Hong Huang decoction, on myocardial injury in breast cancer patients who
underwent anthracycline-based chemotherapy", Frontiers in Cardiovascular Medicine (2022),
https://doi.org/10.3389/fcvm.2022.921753, from MATLAB's default random stream.

One stream of standard normal draws, z = randn(N, 1) after rng('default') (the Mersenne Twister
seeded with 5489, MATLAB's ziggurat transform for randn), is read in order.  Each block below is a
window of that stream, a + b*z, for the cells of one spreadsheet column: round(a + b*z, dp) for the
laboratory columns (dp = 0 or 2 decimals, as printed), round(a + b*z, 1) + shift for the GLS columns
(a one-decimal value plus a constant of a few hundredths), and the unrounded a + b*z for the 15-digit
values in the SOD sheet (dp = None).  BLOCKS lists: sheet, column, first row and last row of the
column segment, stream offset (0-based) of the first row, a, b, dp, the rows that reproduce, shift.
Only the listed rows are claimed; the other cells of each window are written to
not_reproduced.csv (they are the cells of the same columns that do not equal the stream).

MATLAB's randn has no public specification, so it is re-implemented below on the raw 32-bit
outputs of the Mersenne Twister (NumPy's legacy RandomState with seed 5489 supplies those).  The
re-implementation reproduces MATLAB's randn to about 1e-14 (checks.py prints the first draws
against the values MATLAB documents); replay.m uses MATLAB's own randn.

Run:  python replay.py     (needs only numpy; exits non-zero unless every claimed cell reproduces)
Writes compare.csv (every claimed cell) and not_reproduced.csv (cells inside the windows that do
not reproduce).
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data_sheet_1_values.csv"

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


def matlab_randn(n, seed=5489):
    """n draws of MATLAB's randn after rng('default') (seed 5489).  Per draw: two 32-bit words a, b;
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


# ---------------------------------------------------------------- the windows
# (sheet, column, first row, last row, stream offset of the first row, a, b, decimals or None, claimed rows, shift)
# value = round(a + b*z, decimals) + shift   (shift is 0 except for the GLS columns)
BLOCKS = [
    ('SOD', 'G', 3, 27, 356, 888.0, 200.0, None, [7, 8, 9, 10, 11, 12, 13, 15, 16, 18, 19, 20, 21], 0.0),
    ('SOD', 'H', 3, 27, 386, 863.0, 360.0, None, [8, 12, 15, 16, 17, 18, 22], 0.0),
    ('SOD', 'I', 3, 27, 416, 762.0, 251.0, None, [7, 8, 9, 11, 12, 14, 15, 16, 17, 18, 19, 20], 0.0),
    ('SOD', 'B', 3, 27, 441, 888.0, 200.0, None, [12, 15, 16, 18, 19, 20, 21, 22], 0.0),
    ('SOD', 'C', 3, 27, 471, 696.0, 360.0, None, [12, 13, 14, 15, 17, 21], 0.0),
    ('SOD', 'D', 3, 27, 501, 697.0, 251.0, None, [13, 14, 16], 0.0),
    ('NO', 'C', 3, 27, 30, 86.44, 16.82, 2, [8, 9, 11, 13, 14, 16, 18, 19, 20, 22, 23, 24, 26], 0.0),
    ('NO', 'D', 3, 27, 55, 79.84, 21.91, 2, [9, 10, 11, 13, 17, 19, 20, 23, 24, 26], 0.0),
    ('NO', 'I', 3, 27, 150, 83.08, 14.11, 2, [3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 21, 23, 24, 25], 0.0),
    ('NO', 'J', 3, 27, 175, 65.2, 15.95, 2, [3, 4, 5, 6, 8, 9, 11, 12, 13, 14, 16, 17, 18, 19, 21, 22, 24], 0.0),
    ('NO', 'K', 3, 27, 200, 56.12, 14.73, 2, [3, 4, 6, 8, 9, 10, 12, 13, 14, 15, 17, 18, 19, 20, 22, 23, 24, 25, 27], 0.0),
    ('TNF-A', 'C', 3, 27, 180, 261.71, 84.23, 2, [3, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22, 23, 24, 25, 26], 0.0),
    ('TNF-A', 'D', 3, 27, 205, 409.18, 120.97, 2, [3, 4, 6, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 23, 24, 27], 0.0),
    ('TNF-A', 'E', 3, 27, 230, 301.71, 104.13, 2, [3, 4, 5, 6, 8, 9, 12, 13, 15, 16, 17, 18, 19, 20, 21, 23, 24, 25, 26], 0.0),
    ('TNF-A', 'I', 3, 27, 255, 251.26, 69.42, 2, [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27], 0.0),
    ('TNF-A', 'J', 3, 27, 280, 693.57, 225.19, 2, [3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15, 16, 17, 19, 21, 22, 23, 24, 26, 27], 0.0),
    ('TNF-A', 'K', 3, 27, 305, 678.22, 149.72, 2, [3, 5, 6, 7, 9, 10, 12, 13, 14, 15, 18, 19, 20, 21, 22, 23, 25], 0.0),
    ('Myocardial enzym', 'C', 2, 26, 1875, 9.2, 3.5, 0, [16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.0),
    ('Myocardial enzym', 'M', 2, 26, 1900, 9.24, 3.46, 0, [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.0),
    ('Myocardial enzym', 'D', 2, 26, 1915, 8.7, 3.2, 0, [17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.0),
    ('Myocardial enzym', 'N', 2, 26, 1940, 8.9, 3.2, 0, [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.0),
    ('Myocardial enzym', 'O', 2, 26, 1979, 8.24, 2.22, 0, [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.0),
    ('Myocardial enzym', 'G', 2, 26, 1994, 161.5, 30.9, 0, [19, 20, 21, 22, 23, 24, 25], 0.0),
    ('Myocardial enzym', 'Q', 2, 26, 2019, 161.7, 30.8, 0, [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.0),
    ('Myocardial enzym', 'H', 2, 26, 2034, 168.5, 27.5, 0, [18, 19, 20, 21, 22, 23, 24, 25, 26], 0.0),
    ('Myocardial enzym', 'R', 2, 26, 2059, 168.54, 27.5, 0, [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.0),
    ('Myocardial enzym', 'I', 2, 26, 2074, 173.4, 25.6, 0, [18, 19, 20, 21, 22, 23, 24, 25, 26], 0.0),
    ('Myocardial enzym', 'S', 2, 26, 2099, 173.4, 25.5, 0, [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.0),
    ('Inflammatory plasma markers', 'C', 3, 27, 2115, 188.5, 49.3, 0, [18, 19, 20, 21, 22, 23, 24, 25, 26, 27], 0.0),
    ('Inflammatory plasma markers', 'D', 3, 27, 2125, 105.0, 26.2, 0, [18, 19, 20, 21, 22, 23, 24, 25, 26, 27], 0.0),
    ('Inflammatory plasma markers', 'E', 3, 27, 2135, 57.0, 18.3, 0, [18, 19, 20, 21, 22, 23, 24, 25, 26, 27], 0.0),
    ('Inflammatory plasma markers', 'G', 3, 27, 2145, 62.62, 17.4, 2, [18, 19, 20, 21, 22, 23, 24, 25, 26, 27], 0.0),
    ('Inflammatory plasma markers', 'H', 3, 27, 2155, 134.42, 48.51, 2, [18, 20, 21, 22, 23, 25, 26, 27], 0.0),
    ('Inflammatory plasma markers', 'C', 32, 56, 2175, 165.0, 52.6, 0, [47, 48, 49, 50, 51, 52, 53, 54, 55, 56], 0.0),
    ('Inflammatory plasma markers', 'D', 32, 56, 2185, 221.7, 41.5, 0, [47, 48, 49, 50, 51, 52, 53, 54, 55, 56], 0.0),
    ('Inflammatory plasma markers', 'E', 32, 56, 2195, 205.6, 32.3, 0, [47, 48, 50, 51, 52, 53, 54, 55, 56], 0.0),
    ('Inflammatory plasma markers', 'G', 32, 56, 2205, 72.66, 27.92, 2, [47, 48, 49, 50, 51, 52, 53, 54, 55, 56], 0.0),
    ('Inflammatory plasma markers', 'H', 32, 56, 2215, 77.92, 35.39, 2, [47, 48, 49, 50, 51, 52, 53, 54, 55, 56], 0.0),
    ('Inflammatory plasma markers', 'I', 32, 56, 2225, 70.41, 29.01, 2, [48, 49, 50, 51, 52, 53, 54, 56], 0.0),
    ('EF and GLS', 'G', 2, 26, 921, 21.36, 1.06, 1, [11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.06),
    ('EF and GLS', 'P', 2, 26, 938, 21.46, 1.05, 1, [10, 11, 12, 13, 14, 15, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.09),
    ('EF and GLS', 'H', 2, 26, 961, 19.76, 2.0, 1, [11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.06),
    ('EF and GLS', 'Q', 2, 26, 978, 20.86, 2.0, 1, [10, 11, 12, 13, 14, 15, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.02),
    ('EF and GLS', 'I', 2, 26, 1001, 19.8, 1.0, 1, [11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.05),
    ('EF and GLS', 'R', 2, 26, 1018, 18.7, 1.0, 1, [10, 11, 12, 13, 14, 15, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26], 0.01),
]
N_DRAWS = max(b[4] + b[3] - b[2] + 1 for b in BLOCKS)
EXACT_TOL = 1e-8        # unrounded (15-digit) cells: published and generated agree to this absolute error


def printed(x, dec):
    """Round half away from zero to `dec` decimals (MATLAB's round)."""
    return math.floor(abs(x) * 10 ** dec + 0.5) / 10 ** dec * (1 if x >= 0 else -1)


def sci(d):
    return "0" if d == 0 else f"{d:.2e}"


def main():
    z = matlab_randn(N_DRAWS)
    info = {}
    for r in csv.DictReader(open(DATA, newline="", encoding="utf-8")):
        info[(r["sheet"], r["cell"])] = r

    fields = ["sheet", "cell", "group", "id", "marker", "time_index", "block", "stream_position", "draw",
              "a", "b", "rule", "published", "generated", "diff"]
    good, bad = [], []
    for bi, (sheet, col, r0, r1, start, a, b, dec, rows, shift) in enumerate(BLOCKS, 1):
        for row in range(r0, r1 + 1):
            cell = f"{col}{row}"
            r = info.get((sheet, cell))
            if r is None:
                continue
            p = float(r["value"])
            i = start + row - r0
            g = a + b * z[i]
            if dec is None:
                ok = abs(p - g) < EXACT_TOL
                gen, rule = g, "unrounded"
            else:
                gen, rule = printed(g, dec) + shift, "round" if shift == 0 else "round + shift"
                ok = abs(gen - p) < 0.5 * 10 ** -dec * 1e-6
            claimed = row in rows
            rec = dict(sheet=sheet, cell=cell, group=r["group"], id=r["id"], marker=r["marker"],
                       time_index=r["time_index"], block=bi, stream_position=i, draw=repr(float(z[i])),
                       a=repr(a), b=repr(b), rule=rule if ok else "none", published=repr(p),
                       generated=repr(float(g)), diff=sci(p - g))
            if claimed:
                (good if ok else bad).append(rec)          # a claimed cell that fails is an error
            else:
                if ok:
                    rec["rule"] = rule + " (not claimed)"
                bad.append(rec)

    for name, recs in (("compare.csv", good), ("not_reproduced.csv", bad)):
        with open(HERE / name, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fields)
            w.writeheader()
            w.writerows(recs)

    n_claimed = sum(len(b[8]) for b in BLOCKS)
    n_exact = sum(r["rule"] == "unrounded" for r in good)
    unclaimed_match = [r for r in bad if r["rule"].endswith("(not claimed)")]
    # claimed cells that did not reproduce are those missing from `good`
    missing = n_claimed - len(good)
    print(f"{len(BLOCKS)} windows of one randn stream, stream positions {min(b[4] for b in BLOCKS)}-{N_DRAWS - 1}")
    print(f"{len(good) - n_exact} cells as round(a + b*z) (+ shift for GLS) at the printed precision, "
          f"{n_exact} 15-digit cells as the unrounded a + b*z")
    print(f"{len(bad)} other cells inside the windows do not reproduce (not_reproduced.csv)"
          + (f"; {len(unclaimed_match)} of them match by chance and are not claimed" if unclaimed_match else ""))
    print(f"{len(good)} of {n_claimed} claimed cells reproduced")
    return 0 if missing == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
