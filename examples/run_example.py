#!/usr/bin/env python3
"""
End-to-end example: Villarrica 30-min real waveform block (2023-02-28).

Loads waveforms from examples/waveform_30min/ and runs the full
detection + location pipeline. Requires NonLinLoc installed and
velocity grids already built (python aux_create_NLL_inputs.py).

Run from the repo root:
    cp .env.example .env   # fill in NLLBIN
    python aux_create_NLL_inputs.py
    python examples/run_example.py
"""
import os
import shutil
import sys
import time

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)
os.chdir(REPO_ROOT)

from dotenv import load_dotenv

load_dotenv(".env", override=True)
os.environ.setdefault("PYTHON_EXEC", sys.executable)

from lib.data_from_json import get_sta_df
from lib.utils import clearMseedFolder, removeDuplicates, get_eventos
from lib.run_phasenet import runPhaseNet
from lib.clustering import association1, searchProximalS
from lib.save_ev_1 import saveEv1
from lib.locs import loc1, loc2
from lib.make_figures import fig_raw_waveforms, fig_phasenet_picks, fig_clustering, fig_event

volcano = os.getenv("VOLCANO")
ini = os.getenv("INI")
fin = os.getenv("FIN")
proximal_stations = os.getenv("PROXIMAL_STATIONS").split(",")
distal_stations = os.getenv("DISTAL_STATIONS", "").split(",")
clusterSecs = int(os.getenv("CLUSTERSECS"))
minPEv = int(os.getenv("MINPEV"))
minPLoc1 = int(os.getenv("MINPLOC1"))
minSta = int(os.getenv("MINSTA"))
minStaLoc = int(os.getenv("MINSTALOC"))
VpVs = float(os.getenv("VPVS"))
VsError = float(os.getenv("VSERROR"))
freqMinAmp = float(os.getenv("FREQMINAMP"))
freqMaxAmp = float(os.getenv("FREQMAXAMP"))
t_trim_antes = int(os.getenv("T_TRIM_ANTES"))
t_trim_desp = int(os.getenv("T_TRIM_DESP"))
post_event_time = int(os.getenv("POST_EVENT_TIME"))
make_figures = os.getenv("MAKE_FIGURES", "True") == "True"

nllbin = os.getenv("NLLBIN", "")
if nllbin:
    os.environ["PATH"] += os.pathsep + nllbin

# 0. Poblar mseed/ con las trazas de ejemplo (en vez de descargarlas)
clearMseedFolder(True)
for fname in os.listdir(os.path.join("examples", "waveform_30min")):
    shutil.copy(os.path.join("examples", "waveform_30min", fname), os.path.join("mseed", fname))

estaDfProx, estaDfDist, estaDfAll = get_sta_df(proximal_stations, distal_stations)

print(f"Running example: {volcano} {ini} -> {fin}")
timings = {}

start = time.time()
runPhaseNet(use_server=False)
timings["runPhaseNet"] = time.time() - start

if make_figures:
    fig_raw_waveforms(ini, fin, volcano)
    fig_phasenet_picks(ini, fin, estaDfAll, volcano)

start = time.time()
detect = association1(estaDfProx, clusterSecs, minPEv, volcano)
timings["association1"] = time.time() - start

if not detect:
    print("No events detected. Check results/picks.csv")
    sys.exit(1)

if make_figures:
    fig_clustering(volcano)

start = time.time()
saveEv1(minSta, t_trim_antes, t_trim_desp, post_event_time, volcano, freqMinAmp, freqMaxAmp)
timings["saveEv1"] = time.time() - start

start = time.time()
loc1(ini, fin, volcano, minPLoc1, VpVs, minStaLoc)
timings["loc1"] = time.time() - start

start = time.time()
searchProximalS(volcano, ini, fin, minPLoc1, VpVs, VsError, freqMinAmp, freqMaxAmp)
timings["searchProximalS"] = time.time() - start

start = time.time()
loc2(ini, fin, volcano, minStaLoc, VpVs, "proximal")
timings["loc2"] = time.time() - start

start = time.time()
removeDuplicates(ini, fin, volcano)
timings["removeDuplicates"] = time.time() - start

evs_result, evs_names = get_eventos(ini, fin, volcano)
print(f"\nEventos localizados: {len(evs_names)}")
for nev in evs_names:
    if make_figures:
        fig_event(nev, volcano, estaDfAll)
    print(f"  - {nev}")

print("\nTimings:")
for etapa, duracion in timings.items():
    print(f" - {etapa:20s}: {duracion:.2f} s")

print(
    "\nReference (OVDAS catalog, event 524486634 / manual id 103063):\n"
    "  lat -39.423327  lon -71.881055  depth 2.46 km\n"
    "Compare against evs/autoVT_Villarrica/evs_quakeml/..."
)
