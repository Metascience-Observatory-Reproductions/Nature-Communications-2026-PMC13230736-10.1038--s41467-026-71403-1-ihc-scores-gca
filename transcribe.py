"""Transcribe rows 1501-1503 of sheet 'Sheet1' (block 'S10') of the Source Data workbook into CSV.

Needs sources/41467_2026_71403_MOESM6_ESM.xlsx (the paper's Source Data file, open access, kept out of git)
and openpyxl. Row 1501 is 'GCA', row 1502 'SOX14(IHC)', row 1503 'DHHC9(IHC)'; columns B..KW hold 308 patients.
"""
import csv
from pathlib import Path

import openpyxl
from openpyxl.utils import get_column_letter

HERE = Path(__file__).resolve().parent
ws = openpyxl.load_workbook(HERE / "sources" / "41467_2026_71403_MOESM6_ESM.xlsx", data_only=True)["Sheet1"]
assert ws["A1500"].value == "S10" and [ws.cell(r, 1).value for r in (1501, 1502, 1503)] == ["GCA", "SOX14(IHC)", "DHHC9(IHC)"]
with open(HERE / "PMC13230736-ihc-scores-gca.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["patient", "cell_column", "GCA", "SOX14(IHC)", "DHHC9(IHC)"])
    for k in range(308):
        c = 2 + k
        w.writerow([k + 1, get_column_letter(c)] + [ws.cell(r, c).value for r in (1501, 1502, 1503)])
print("wrote 308 rows")
