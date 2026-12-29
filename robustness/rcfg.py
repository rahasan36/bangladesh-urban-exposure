# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)
from config import ROOT, HARM, MR, MR_HARM, SDM_DATA as SDM_DATA0, OUT as P26, SDM_RASTERS, GLC_LATE, GHSL_DIR, RES as OUT, SDM_UNMASKED as UNM, RECORDS as REC, IUCN_RANGES, REFIT
PA = os.path.join(P26, "BGD_PA_Jan2026.geojson"); KBA = os.path.join(P26, "BGD_KBA_2021.geojson")
GH = MR; WORK = os.path.join(OUT, "work")
for d in (WORK, OUT): os.makedirs(d, exist_ok=True)
