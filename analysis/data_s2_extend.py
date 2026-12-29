# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import sys, copy, pandas as pd, openpyxl
from openpyxl.utils import get_column_letter
tpl, unm, rec, out = sys.argv[1:5]
u = pd.read_csv(unm); u["key"] = u.species.str.replace("_", " "); u = u.set_index("key")
r = pd.read_csv(rec); n = r.species.str.replace("_", " ").value_counts()
wb = openpyxl.load_workbook(tpl); ws = wb["Data S2"]; c0 = ws.max_column + 1
hdr = ["Thinned occurrence records", "Modeled habitat before mask (km²)", "2020, GLC_FCS30D 30 m", "2020, GHSL-derived 100 m", "2020, ESA CCI 300 m"]
for i, h in enumerate(hdr):
    src = ws.cell(2, 8 if i < 2 else 10); dst = ws.cell(2, c0 + i); dst.value = h; dst._style = copy.copy(src._style)
ws.cell(1, c0 + 1).value = "Habitat models before the built-up mask"; ws.cell(1, c0 + 1)._style = copy.copy(ws.cell(1, 9)._style)
ws.merge_cells(start_row=1, start_column=c0 + 1, end_row=1, end_column=c0 + 4)
k = 0
for row in range(3, ws.max_row + 1):
    sp = ws.cell(row, 1).value
    if sp is None: continue
    vals = [int(n.get(sp, 0))]
    if sp in u.index: x = u.loc[sp]; vals += [round(float(x.habitat_km2), 1), round(float(x.GLC30_2020), 4), round(float(x.GHSL100_2020), 4), round(float(x.ESA300_2020), 4)]; k += 1
    for i, v in enumerate(vals):
        cell = ws.cell(row, c0 + i); cell.value = v; cell._style = copy.copy(ws.cell(row, 8 if i < 2 else 10)._style)
for i in range(len(hdr)): ws.column_dimensions[get_column_letter(c0 + i)].width = 16
rm = wb["README"]
for rr in range(1, rm.max_row + 1):
    v = rm.cell(rr, 2).value
    if isinstance(v, str):
        v = v.replace("labeled urban where at least 20 percent of a cell is built", "labeled urban where at least 22.5 percent of a cell is built")
        v = v.replace("with built-up land (Copernicus 100 m land cover, 2019) removed.", "with built-up land (Copernicus 100 m land cover, 2019) removed. The last five columns repeat the habitat area and the 2020 shares with the binary models before the built-up mask, provided by the authors of the prioritization.")
        rm.cell(rr, 2).value = v
last = rm.max_row
for i, (a, b) in enumerate([("Thinned occurrence records", "Occurrence records used to fit the model, thinned to one per 1 km cell"),
                            ("Modeled habitat before mask (km²)", "Area of modeled habitat in the binary model before built-up land was removed"),
                            ("2020, before mask", "Urban share of the habitat before masking under GLC_FCS30D, the GHSL-derived map, and ESA CCI")]):
    for j, t in enumerate((a, b)):
        cell = rm.cell(last + 1 + i, 1 + j); cell.value = t; cell._style = copy.copy(rm.cell(last, 1 + j)._style)
wb.save(out); print("rows with unmasked values", k, "records min", min(int(n.get(ws.cell(r_, 1).value, 0)) for r_ in range(3, ws.max_row + 1) if ws.cell(r_, 1).value))
