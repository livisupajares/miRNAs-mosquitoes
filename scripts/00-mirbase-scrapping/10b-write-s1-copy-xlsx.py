#!/usr/bin/env python3
# ~~~~~ WRITE THE TABLE S1 COPY (Aedes aegypti) AS AN XLSX ~~~~~
#
# Takes the export of the live Table S1 Google Sheet and the rows built by
# 10-build-s1-copy-aae-literature.R, and writes a NEW workbook:
#   - only the "metadata" and "Aedes aegypti" sheets (this copy is about
#     Aedes aegypti; the other sheets are left out, not changed)
#   - every Table S1 row kept as it is, with its formatting and cell notes
#   - the new rows appended below, filled light green
#   - extra columns after doi_exp: is_new, needs_manual_revision, citation,
#     revision_reason, mirna_name_paper, sequence_source, conditions,
#     evidence_locator. needs_manual_revision = "yes" is filled orange.
#   - the COUNTUNIQUE cell that sat under the table is moved below the new rows.
# The source files are only read.
#
# Run from the project root (after 10-build-s1-copy-aae-literature.R):
#   python3 scripts/00-mirbase-scrapping/10b-write-s1-copy-xlsx.py

import csv

import openpyxl
from openpyxl.styles import Font, PatternFill

SRC = "databases/00-mirbase-scrapping/table-s1-sheet-export-2026-11-29.xlsx"
ROWS = "results/00-mirbase-v23/s1-aae-copy-new-rows.csv"
OUT = "results/00-mirbase-v23/TableS1-aae-with-new-literature.xlsx"
KEEP = ["metadata", "Aedes aegypti"]

NEW_FILL = PatternFill("solid", fgColor="FFD9EAD3")     # light green
REVIEW_FILL = PatternFill("solid", fgColor="FFF9CB9C")  # orange


def main():
    wb = openpyxl.load_workbook(SRC)
    for name in list(wb.sheetnames):
        if name not in KEEP:
            del wb[name]
    ws = wb["Aedes aegypti"]

    header = [c.value for c in ws[1]]
    n_s1_cols = len([h for h in header if h is not None])

    with open(ROWS, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    s1_cols = list(rows[0].keys())[:n_s1_cols]
    extra = list(rows[0].keys())[n_s1_cols:]
    assert s1_cols == header[:n_s1_cols], "column layout differs from Table S1"

    # Table S1's data rows end at the first row that is empty or holds only a
    # formula (the COUNTUNIQUE summary cell)
    def is_record(r):
        vals = [ws.cell(row=r, column=c).value for c in range(1, n_s1_cols + 1)]
        vals = [v for v in vals if v is not None]
        return bool(vals) and not (len(vals) == 1 and str(vals[0]).startswith("="))
    last = 1
    while is_record(last + 1):
        last += 1
    summary = []
    for r in range(last + 1, ws.max_row + 1):
        for c in range(1, n_s1_cols + 1):
            cell = ws.cell(row=r, column=c)
            if cell.value is not None:
                summary.append((c, cell.value))
                cell.value = None

    old = [r for r in rows if r["is_new"] == "no"]
    new = [r for r in rows if r["is_new"] == "yes"]
    assert len(old) == last - 1, f"{len(old)} Table S1 rows in csv, {last - 1} in sheet"

    # Extra header cells
    bold = Font(bold=True)
    for j, name in enumerate(extra):
        cell = ws.cell(row=1, column=n_s1_cols + 1 + j, value=name)
        cell.font = bold

    def put_extra(r, rec):
        for j, name in enumerate(extra):
            v = rec[name]
            ws.cell(row=r, column=n_s1_cols + 1 + j, value=None if v in ("", "NA") and name != "citation" else v)

    # Existing rows: only the new columns are written
    for i, rec in enumerate(old):
        put_extra(2 + i, rec)

    # New rows
    for i, rec in enumerate(new):
        r = last + 1 + i
        for j, name in enumerate(s1_cols):
            ws.cell(row=r, column=1 + j, value=rec[name])
        put_extra(r, rec)
        for c in range(1, n_s1_cols + len(extra) + 1):
            ws.cell(row=r, column=c).fill = NEW_FILL
        if rec["needs_manual_revision"] == "yes":
            ws.cell(row=r, column=n_s1_cols + 1 + extra.index("needs_manual_revision")).fill = REVIEW_FILL

    # Move the summary cell(s) below the new rows
    below = last + len(new) + 2
    for c, v in summary:
        ws.cell(row=below, column=c, value=v)

    ws.freeze_panes = "C2"
    wb.save(OUT)
    print(f"Table S1 rows: {len(old)}  new rows: {len(new)}  "
          f"needing revision: {sum(r['needs_manual_revision'] == 'yes' for r in new)}")
    print("Wrote", OUT)


if __name__ == "__main__":
    main()
