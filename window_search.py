"""How specific are the stream positions?  For every claimed block (replay.BLOCKS) this counts the
offsets, among all 15,xxx possible starts in the first 16,000 draws of the randn stream, at which the
block's claimed cells also fit one line a + b*z at the printed precision.  The claimed offset is
always one of them; any other would mean the block does not identify its position.

As a reference it repeats the count after shuffling the claimed cells within the block (a permuted
column cannot come from a window), NSHUF times: that estimates how often a window fits by chance.

Needs numpy and scipy.  Writes screen/window_search.txt.   Run:  python window_search.py
"""

import csv
import sys
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.optimize import linprog

import replay

HERE = Path(__file__).resolve().parent
NDRAWS = 16000
NSHUF = 30


def minimax(x, z):
    """smallest t such that |a + b z - x| <= t for some a, b (linear programme)."""
    n = len(x)
    A = np.r_[np.c_[np.ones(n), z, -np.ones(n)], np.c_[-np.ones(n), -z, -np.ones(n)]]
    r = linprog([0, 0, 1], A_ub=A, b_ub=np.r_[x, -x], bounds=[(None, None)] * 3, method="highs")
    return r.x[2]


def fitting_offsets(zs, idx, x, tol):
    """offsets o such that x = a + b * zs[o + idx] fits within tol for some a, b."""
    n = len(x)
    span = int(idx.max()) + 1
    W = sliding_window_view(zs, span)[:, idx]                 # one row per offset
    Wc = W - W.mean(1, keepdims=True)
    xc = x - x.mean()
    b = (Wc @ xc) / (Wc ** 2).sum(1)
    a = x.mean() - b * W.mean(1)
    res = np.abs(a[:, None] + b[:, None] * W - x[None, :]).max(1)
    hits = []
    for o in np.where(res <= tol * 1.6)[0]:
        if minimax(x, W[o]) <= tol + 1e-9:
            hits.append(int(o))
    return hits


def best_fit_rows(x, z, tol):
    """rows (indices) reproduced by the best line a + b*z: lines through two cells are tried, the
    cells within 3*tol of one are refitted by the linear programme above, and cells within tol kept."""
    n = len(x)
    best = (0, None)
    for i in range(n):
        for j in range(i + 1, n):
            if abs(z[j] - z[i]) < 0.8:
                continue
            b = (x[j] - x[i]) / (z[j] - z[i])
            a = x[i] - b * z[i]
            c = int((np.abs(a + b * z - x) <= 3 * tol).sum())
            if c > best[0]:
                best = (c, (a, b))
    a, b = best[1]
    sel = np.abs(a + b * z - x) <= 3 * tol
    while sel.sum() >= 4:
        n_s = sel.sum()
        A = np.r_[np.c_[np.ones(n_s), z[sel], -np.ones(n_s)], np.c_[-np.ones(n_s), -z[sel], -np.ones(n_s)]]
        r = linprog([0, 0, 1], A_ub=A, b_ub=np.r_[x[sel], -x[sel]], bounds=[(None, None)] * 3, method="highs")
        a, b, t = r.x
        if t <= tol + 1e-9:
            break
        res = np.abs(a + b * z - x)
        res[~sel] = -1
        sel[np.argmax(res)] = False
    return np.where(np.abs(a + b * z - x) <= tol + 1e-9)[0]


# windows that the stream layout suggests but that were NOT claimed: (sheet, column, first row, last row,
# stream offset of the first row, decimals, why it was tried)
WEAKER = [
    ("NO", "E", 3, 27, 80, 2, "treatment 6 months; the pattern 30, 55, ... predicts 80"),
    ("Inflammatory plasma markers", "I", 3, 27, 2165, 2, "IL-10 treatment 6 months; block of 10 after H, row 18 at 2180"),
    ("Myocardial enzym", "E", 2, 26, 1955, 0, "CK-MB treatment 6 months; the pattern 1875, 1915, ... predicts 1955"),
]


def weaker(zs, vals):
    out = ["", "windows tried but not claimed: sheet | column | rows | offset | cells reproduced by the best line a + b*z at the printed precision | note"]
    for sheet, col, r0, r1, start, dec, why in WEAKER:
        x = np.array([vals[(sheet, f"{col}{r}")] for r in range(r0, r1 + 1)])
        z = zs[start:start + len(x)]
        rows = best_fit_rows(x, z, 0.5 * 10.0 ** -dec)
        line = f"{sheet} | {col} | {r0}-{r1} | {start} | {len(rows)} of {len(x)} | {why}"
        print(line, flush=True)
        out.append(line)
    return out


# Columns with no claimed cells (or only a few): every run of 10 consecutive rows is tried against every
# window of the stream, at three tolerances (integers, one decimal, two decimals).
STRETCH_COLUMNS = [
    ("EF and GLS", "CDE", "treatment EF"), ("EF and GLS", "MNO", "placebo EF"),
    ("Myocardial enzym", "E", "treatment CK-MB, 6 months"),
    ("Myocardial enzym", "CDEIJK", "BNP (rows 33-57)"), ("NO", "E", "treatment NO, 6 months"),
    ("Inflammatory plasma markers", "I", "treatment IL-10, 6 months (rows 3-27)"),
]


def stretches(zs, vals, L=10):
    out = ["", f"{L}-row stretches (any {L} consecutive rows of the column) that fit a line a + b*z of some window of the first {NDRAWS} draws:",
           "sheet | column | note | tolerance 0.5 | tolerance 0.05 | tolerance 0.005"]
    W = sliding_window_view(zs, L)
    Wc = W - W.mean(1, keepdims=True)
    Wn = (Wc ** 2).sum(1)
    for sheet, cols, note in STRETCH_COLUMNS:
        for col in cols:
            r0 = 33 if (sheet == "Myocardial enzym" and col in "CDEIJK" and note.startswith("BNP")) else 3 if sheet in ("NO", "Inflammatory plasma markers") else 2
            rows = [r for r in range(r0, r0 + 25) if (sheet, f"{col}{r}") in vals]
            x = np.array([vals[(sheet, f"{col}{r}")] for r in rows])
            counts = []
            for tol in (0.5, 0.05, 0.005):
                n = 0
                for s in range(len(x) - L + 1):
                    xs = x[s:s + L]
                    if np.ptp(xs) == 0:
                        continue
                    xc = xs - xs.mean()
                    b = (Wc @ xc) / Wn
                    a = xs.mean() - b * W.mean(1)
                    res = np.abs(a[:, None] + b[:, None] * W - xs[None, :]).max(1)
                    n += sum(minimax(xs, W[o]) <= tol + 1e-9 for o in np.where(res <= tol * 1.5)[0])
                counts.append(n)
            line = f"{sheet} | {col} | {note} | {counts[0]} | {counts[1]} | {counts[2]}"
            print(line, flush=True)
            out.append(line)
    return out


def derived(zs, vals):
    """Derived columns: ratios and differences between the three time columns of a marker and group
    (after / before, 6 months / 3 months, differences, percentage change), each tried against every
    window of the stream with the rounding error of the two printed columns as tolerance."""
    import csv as _csv
    rows = list(_csv.DictReader(open(HERE / "data_sheet_1_values.csv", newline="", encoding="utf-8")))
    series = {}
    for r in rows:
        series.setdefault((r["sheet"], r["marker"], r["group"], int(r["time_index"])), []).append(float(r["value"]))

    def dp(v):
        t = repr(float(v))
        return len(t.split(".")[1]) if "." in t and not t.endswith(".0") else 0

    W = sliding_window_view(zs, 25)
    Wc = W - W.mean(1, keepdims=True)
    Wn = (Wc ** 2).sum(1)
    out = ["", "derived columns: marker, group | series tried | windows of 25 draws that fit | largest tolerance (= rounding error of the printed columns)"]
    total = hits_total = 0
    for (sheet, marker, group, k) in sorted(series):
        if k != 0:
            continue
        A, B, C = (np.array(series[(sheet, marker, group, t)]) for t in range(3))
        hs = [0.5 * 10.0 ** -max(dp(v) for v in col) if max(dp(v) for v in col) < 12 else 1e-9 for col in (A, B, C)]
        tries = {"3m/before": (B / A, np.max((hs[1] + np.abs(B / A) * hs[0]) / np.abs(A))),
                 "6m/before": (C / A, np.max((hs[2] + np.abs(C / A) * hs[0]) / np.abs(A))),
                 "6m/3m": (C / B, np.max((hs[2] + np.abs(C / B) * hs[1]) / np.abs(B))),
                 "3m-before": (B - A, hs[1] + hs[0]), "6m-before": (C - A, hs[2] + hs[0]), "6m-3m": (C - B, hs[2] + hs[1])}
        n_hit = 0
        tolmax = max(t for _, t in tries.values())
        for name, (y, tol) in tries.items():
            yc = y - y.mean()
            b = (Wc @ yc) / Wn
            a = y.mean() - b * W.mean(1)
            res = np.abs(a[:, None] + b[:, None] * W - y[None, :]).max(1)
            n_hit += sum(minimax(y, W[o]) <= tol + 1e-9 for o in np.where(res <= tol * 1.6)[0])
            total += 1
        hits_total += n_hit
        out.append(f"{marker}, {'treatment' if group == '试验组' else 'placebo'} ({sheet}) | 6 series | {n_hit} | largest tolerance {tolmax:.3g}"
                   + (" (too wide to be informative)" if tolmax > 0.1 else ""))
    out.append(f"{total} derived series tried, {hits_total} windows fit")
    print(out[-1], flush=True)
    return out


def main():
    zs = replay.matlab_randn(NDRAWS)
    vals = {(r["sheet"], r["cell"]): float(r["value"])
            for r in csv.DictReader(open(HERE / "data_sheet_1_values.csv", newline="", encoding="utf-8"))}
    rng = np.random.RandomState(0)
    out = ["block | sheet | column | rows | claimed cells | offset | windows that fit | mean windows that fit after shuffling"]
    for bi, (sheet, col, r0, r1, start, a, b, dec, claimed, shift) in enumerate(replay.BLOCKS, 1):
        idx = np.array([r - r0 for r in claimed])
        x = np.array([vals[(sheet, f"{col}{r}")] for r in claimed])
        tol = 1e-6 if dec is None else 0.5 * 10.0 ** -dec
        hits = fitting_offsets(zs, idx, x, tol)
        assert start in hits, (bi, start, hits)
        null = [len(fitting_offsets(zs, idx, rng.permutation(x), tol)) for _ in range(NSHUF)]
        line = (f"{bi} | {sheet} | {col} | {r0}-{r1} | {len(claimed)} | {start} | {len(hits)}"
                + ("" if len(hits) == 1 else f" ({hits})") + f" | {np.mean(null):.3f}")
        print(line, flush=True)
        out.append(line)
    out += weaker(zs, vals)
    out += stretches(zs, vals)
    out += derived(zs, vals)
    (HERE / "screen").mkdir(exist_ok=True)
    (HERE / "screen" / "window_search.txt").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
