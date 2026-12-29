# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import sys, copy, pandas as pd, openpyxl
from openpyxl.utils import get_column_letter
tpl, fitf, reff, out = sys.argv[1:5]
f = pd.read_csv(fitf); f["key"] = f.species.str.replace("_", " "); f = f.set_index("key")
r = pd.read_csv(reff); r["key"] = r.species.str.replace("_", " "); r = r.set_index("key")
wb = openpyxl.load_workbook(tpl); ws = wb["Data S2"]; c0 = ws.max_column + 1
hdr = ["Sensitivity, before mask", "Specificity, before mask", "TSS, before mask", "Sensitivity, after mask", "Specificity, after mask", "TSS, after mask", "Refit validation AUC", "Refit Jaccard with original"]
for i, h in enumerate(hdr):
    dst = ws.cell(2, c0 + i); dst.value = h; dst._style = copy.copy(ws.cell(2, 10)._style)
for a, b, t in [(0, 5, "Fit of the binary models to their thinned records"), (6, 7, "Refit with spatially blocked tuning (107 species)")]:
    ws.cell(1, c0 + a).value = t; ws.cell(1, c0 + a)._style = copy.copy(ws.cell(1, 9)._style); ws.merge_cells(start_row=1, start_column=c0 + a, end_row=1, end_column=c0 + b)
k = kr = 0
for row in range(3, ws.max_row + 1):
    sp = ws.cell(row, 1).value
    if sp is None or sp not in f.index: continue
    x = f.loc[sp]; vals = [x.unmasked_sensitivity, x.unmasked_specificity, x.unmasked_tss, x.masked_sensitivity, x.masked_specificity, x.masked_tss]; k += 1
    if sp in r.index: vals += [r.loc[sp].auc_val, r.loc[sp].jaccard]; kr += 1
    else: vals += [None, None]
    for i, v in enumerate(vals):
        c = ws.cell(row, c0 + i); c.value = None if v is None or pd.isna(v) else round(float(v), 3); c._style = copy.copy(ws.cell(row, 10)._style)
for i in range(len(hdr)): ws.column_dimensions[get_column_letter(c0 + i)].width = 14
rm = wb["README"]; last = rm.max_row
for i, (a, b) in enumerate([("Sensitivity, specificity, TSS", "Share of thinned records inside mapped habitat, share of 10,000 random background cells outside it, and their sum minus 1, for the binary models before and after the built-up mask. The records also fit the models, so these measure fit to the training data"),
                            ("Refit validation AUC, Jaccard", "For the 107 refitted species, mean validation AUC under the spatially blocked checkerboard2 partition, and the Jaccard index between the refitted and the original binary maps before the mask")]):
    for j, t in enumerate((a, b)):
        cell = rm.cell(last + 1 + i, 1 + j); cell.value = t; cell._style = copy.copy(rm.cell(last, 1 + j)._style)
wb.save(out); print("fit rows", k, "refit rows", kr)
