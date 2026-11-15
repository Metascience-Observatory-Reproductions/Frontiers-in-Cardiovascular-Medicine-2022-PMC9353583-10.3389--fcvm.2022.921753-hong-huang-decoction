"""Transcribe the numeric sheets of the paper's supplementary spreadsheet (Data_Sheet_1.xlsx) into
data_sheet_1_values.csv, one row per numeric patient-level cell, with the spreadsheet's own labels.

Needs openpyxl and sources/Data_Sheet_1.xlsx (downloaded from the article's supplementary material,
kept out of the repository).  The CSV it writes is committed, so replay.py and checks.py do not need
openpyxl or the spreadsheet.

Sheet labels are Chinese: 试验组 = treatment group, 对照组 = control group, 编号 = patient number,
化疗前 = before chemotherapy, 化疗后3个月 / 3个月 = 3 months after, 化疗后6个月 / 6个月 = 6 months after,
入组时 = at enrolment.  Some blocks have no time label in the sheet (CK-MB and LDH in 'Myocardial
enzym'): their three columns are in the order before, 3 months, 6 months (time_index 0, 1, 2).
"""

import csv
import sys
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
XLSX = HERE / "sources" / "Data_Sheet_1.xlsx"

# (sheet, group, id column, marker, [(value column, time_index)], first row, last row, marker header row)
# The marker is the sheet's own label (row 'label_row'); the time label is read from 'time_row' if given.
LAYOUT = [
    # sheet, group, id_col, marker, cols, r0, r1, time_header_row
    ("EF and GLS", "试验组", "B", "EF", "CDE", 2, 26, 1),
    ("EF and GLS", "试验组", "B", "GLS", "GHI", 2, 26, 1),
    ("EF and GLS", "对照组", "L", "EF", "MNO", 2, 26, 1),
    ("EF and GLS", "对照组", "L", "GLS", "PQR", 2, 26, 1),
    ("Myocardial enzym", "试验组", "B", "CK-MB", "CDE", 2, 26, None),
    ("Myocardial enzym", "试验组", "B", "LDH", "GHI", 2, 26, None),
    ("Myocardial enzym", "对照组", "L", "CK-MB", "MNO", 2, 26, None),
    ("Myocardial enzym", "对照组", "L", "LDH", "QRS", 2, 26, None),
    ("Myocardial enzym", "试验组", "B", "BNP", "CDE", 33, 57, 32),
    ("Myocardial enzym", "对照组", "H", "BNP", "IJK", 33, 57, 32),
    ("Inflammatory plasma markers", "试验组", "B", "IL-6", "CDE", 3, 27, 2),
    ("Inflammatory plasma markers", "试验组", "B", "IL-10", "GHI", 3, 27, 2),
    ("Inflammatory plasma markers", "对照组", "B", "IL-6", "CDE", 32, 56, 31),
    ("Inflammatory plasma markers", "对照组", "B", "IL-10", "GHI", 32, 56, 31),
    ("SOD", "试验组", None, "SOD", "BCD", 3, 27, 2),
    ("SOD", "对照组", None, "SOD", "GHI", 3, 27, 2),
    ("NO", "试验组", "B", "NO", "CDE", 3, 27, 2),
    ("NO", "对照组", "H", "NO", "IJK", 3, 27, 2),
    ("TNF-A", "试验组", "B", "TNF-a", "CDE", 3, 27, 2),
    ("TNF-A", "对照组", "H", "TNF-a", "IJK", 3, 27, 2),
]


def main():
    wb = openpyxl.load_workbook(XLSX)
    out = []
    for sheet, group, idc, marker, cols, r0, r1, trow in LAYOUT:
        ws = wb[sheet]
        for k, c in enumerate(cols):
            header = ws[f"{c}{trow}"].value if trow else ""
            for r in range(r0, r1 + 1):
                v = ws[f"{c}{r}"].value
                if v is None:
                    continue
                assert isinstance(v, (int, float)), (sheet, c, r, v)
                pid = ws[f"{idc}{r}"].value if idc else r - r0 + 1
                out.append([sheet, f"{c}{r}", group, pid, marker, header or "", k, repr(v)])
    with open(HERE / "data_sheet_1_values.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["sheet", "cell", "group", "id", "marker", "time_header", "time_index", "value"])
        w.writerows(out)
    print(len(out), "numeric cells written to data_sheet_1_values.csv")


if __name__ == "__main__":
    sys.exit(main())
