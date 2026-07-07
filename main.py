# -*- coding: utf-8 -*-
# --- Configuracion y carga de entorno ---
import os
import time
from datetime import datetime, timedelta
from dotenv import load_dotenv

from lib.data_from_json import get_sta_df
from lib.utils import clearMseedFolder, removeDuplicates, eliminar_waves_antiguos
from lib.get_waves import getWaves
from lib.run_phasenet import runPhaseNet
from lib.clustering import association1
from lib.save_ev_1 import saveEv1
from lib.locs import loc1, loc2
from lib.clustering import searchProximalS, searchExtended
from lib.make_figures import (fig_raw_waveforms, fig_phasenet_picks,
                               fig_clustering, fig_event)


load_dotenv(override=True)
#%%
# Variables desde .env
clear_mseed = os.getenv('CLEAR_MSEED') == 'True'
use_phasenet_server = os.getenv('PHASENET_SERVER', 'False') == 'True'
port = int(os.getenv('PORT'))
debug = os.getenv('DEBUG', 'False') == 'True'
max_workers = int(os.getenv('MAX_WORKERS'))
volcano = os.getenv('VOLCANO')
clusterSecs = int(os.getenv('CLUSTERSECS'))
minPEv = int(os.getenv('MINPEV'))  # minimo de P para clasificar
minPLoc1 = int(os.getenv('MINPLOC1'))  # minimo de P para localizar
minSta = int(os.getenv('MINSTA'))
minStaLoc = int(os.getenv('MINSTALOC'))  # minimo de estaciones para localizar
VpVs = float(os.getenv('VPVS'))
VsError = float(os.getenv('VSERROR'))
Vp = float(os.getenv('VP'))
freqMinAmp = float(os.getenv('FREQMINAMP'))
freqMaxAmp = float(os.getenv('FREQMAXAMP'))
t_trim_antes = int(os.getenv('T_TRIM_ANTES'))
t_trim_desp = int(os.getenv('T_TRIM_DESP'))
post_event_time = int(os.getenv('POST_EVENT_TIME'))
maxtimeExtendedP = float(os.getenv('MAXTIMEEXTENDEDP'))
channel_override = os.getenv('CHANNEL_OVERRIDE') or None
make_figures = os.getenv('MAKE_FIGURES', 'True') == 'True'
# Estaciones definidas manualmente
proximal_stations = os.getenv('PROXIMAL_STATIONS').split(',')
blacklist_amp = os.getenv('BLACKLIST_AMP', '').split(',')
distal_stations = os.getenv('DISTAL_STATIONS', '').split(',')
nllbin = os.getenv('NLLBIN', '')
if nllbin:
    os.environ["PATH"] += os.pathsep + nllbin  # PATH al binario de NLL

#%%
# Fechas
if debug:
    ini = os.getenv('INI')
    fin = os.getenv('FIN')
else:
    now = datetime.utcnow().replace(second=0, microsecond=0)
    ini_dt = now - timedelta(minutes=10)
    ini = ini_dt.isoformat()
    fin = now.isoformat()

#%%
# --- Ejecucion del flujo ---
timings = {}
total_start = time.time()
print(ini, fin)
# 1. Limpieza de carpeta mseed
start = time.time()
clearMseedFolder(clear_mseed)
timings['clearMseedFolder'] = time.time() - start

# 2. Carga y filtrado de estaciones
start = time.time()
estaDfProx, estaDfDist, estaDfAll = get_sta_df(proximal_stations, distal_stations)
timings['getStaDf'] = time.time() - start

# 3. Descarga de trazas (requiere un servidor Earthworm/Winston propio)
start = time.time()
getWaves(ini, fin, estaDfAll, port, max_workers, debug, channel_override)
timings['getWaves'] = time.time() - start

# 4. Run PhaseNet -> se corre PhaseNet para el mseed completo
start = time.time()
runPhaseNet(use_server=use_phasenet_server)
timings['runPhaseNet'] = time.time() - start

# Figuras del bloque: sismogramas brutos + picks PhaseNet
if debug and make_figures:
    fig_raw_waveforms(ini, fin, volcano)
    fig_phasenet_picks(ini, fin, estaDfAll, volcano)

# 5. Asociacion de picks P en red proximal -> deteccion de eventos
start = time.time()
detect = association1(estaDfProx, clusterSecs, minPEv, volcano)
timings['association1'] = time.time() - start

if detect:  # si hay eventos detectados en el periodo
    if make_figures:
        fig_clustering(volcano)
    # 6. Guardar evento (pickle + mseed de trazas)
    start = time.time()
    saveEv1(minSta, t_trim_antes, t_trim_desp, post_event_time, volcano, freqMinAmp, freqMaxAmp)
    timings['saveEv1'] = time.time() - start
    # 7. Primera localizacion NLL solo con P proximales
    start = time.time()
    loc1(ini, fin, volcano, minPLoc1, VpVs, minStaLoc)
    timings['loc1'] = time.time() - start
    # 8. Buscar S en red proximal usando ventana temporal desde origen NLL
    start = time.time()
    searchProximalS(volcano, ini, fin, minPLoc1, VpVs, VsError, freqMinAmp, freqMaxAmp)
    timings['searchProximalS'] = time.time() - start

    # 9. Relocalizar con P+S proximales
    start = time.time()
    loc2(ini, fin, volcano, minStaLoc, VpVs, 'proximal')
    timings['loc2'] = time.time() - start

    if distal_stations and distal_stations[0] != '':
        # 10. Buscar P/S en red distal usando origen NLL
        start = time.time()
        searchExtended(ini, fin, volcano, estaDfDist, minPLoc1, Vp, VpVs, VsError,
                        freqMinAmp, freqMaxAmp, estaDfProx, maxtimeExtendedP, blacklist_amp)
        timings['searchExtended'] = time.time() - start
        # 11. Relocalizar con red extendida
        start = time.time()
        loc2(ini, fin, volcano, minStaLoc, VpVs, 'extended')
        timings['loc3'] = time.time() - start

    # 12. Eliminar eventos duplicados en el periodo
    start = time.time()
    removeDuplicates(ini, fin, volcano)
    timings['removeDuplicates'] = time.time() - start

    # Figuras por evento
    if make_figures:
        from lib.utils import get_eventos
        evs_result, evs_names = get_eventos(ini, fin, volcano)
        for nev in evs_names:
            fig_event(nev, volcano, estaDfAll)

    # 13. Eliminar trazas antiguas para ahorrar espacio
    start = time.time()
    eliminar_waves_antiguos(ini, volcano)
    timings['clearWaves'] = time.time() - start

#%%
# --- Resumen de tiempos ---
print("\nResumen parcial de tiempos:")
total = 0
for etapa, duracion in timings.items():
    print(f" - {etapa:20s}: {duracion:.2f} segundos")
    total += duracion

print(f"\nTiempo total:           {total:.2f} segundos")
