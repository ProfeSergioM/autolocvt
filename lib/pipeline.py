#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Pipeline de deteccion y localizacion para un volcan y una ventana de tiempo.

La configuracion se recibe en dos objetos, volcan y globales, que arma
lib/config.py a partir de .env. Los resultados quedan en archivos bajo
data/<volcano>/evs/ (lecturas en .pkl, localizaciones en QuakeML).
"""
import os
import shutil
import time
import warnings

# Avisos que tapan la salida: ObsPy avisa en
# cada escritura de mseed que cambia el encoding, y pandas el SettingWithCopy
# de lib/clustering.py. No afectan el resultado.
warnings.filterwarnings('ignore', message='The encoding specified in trace.stats.mseed.encoding')
warnings.filterwarnings('ignore', category=FutureWarning)
try:
    from pandas.errors import SettingWithCopyWarning
    warnings.filterwarnings('ignore', category=SettingWithCopyWarning)
except ImportError:
    pass
from datetime import datetime

from lib.data_from_json import get_sta_df
from lib.utils import (
    clearMseedFolder, removeDuplicates, eliminar_waves_antiguos, get_eventos,
)
from lib.get_waves import getWaves
from lib.run_phasenet import runPhaseNet, filter_picks
from lib.clustering import association1, searchProximalS, searchExtended
from lib.save_ev_1 import saveEv1
from lib.locs import loc1, loc2
from lib.make_figures import fig_raw_waveforms, fig_phasenet_picks, fig_clustering, fig_event
from lib.paths import volcano_dir, volcano_lock
from lib.params import effective
from lib.magnitud import config_desde as config_ml


def _ensure_nllbin_on_path(global_settings):
    # NLLBIN es global (no por volcan). El chequeo "ya esta" evita acumular
    # el mismo directorio en cada llamada; si dos threads lo agregan a la vez
    # en el peor caso queda duplicado en PATH, inofensivo.
    nllbin = global_settings.nllbin or ''
    if nllbin and nllbin not in os.environ.get('PATH', ''):
        os.environ['PATH'] += os.pathsep + nllbin


def _proximales_con_traza(volcano, cods, ini, fin):
    """Estaciones proximales con datos dentro de [ini, fin] en data/<v>/mseed/
    (se mira el rango y no solo que exista el archivo: con clear_mseed apagado
    pueden quedar archivos de una ventana anterior)."""
    from obspy import read, UTCDateTime
    t0, t1 = UTCDateTime(ini), UTCDateTime(fin)
    out = []
    for cod in cods:
        path = os.path.join(volcano_dir(volcano, 'mseed'), cod + '.mseed')
        if not os.path.isfile(path):
            continue
        try:
            st = read(path, headonly=True)
        except Exception:
            continue
        if any(tr.stats.npts > 0 and tr.stats.endtime > t0 and tr.stats.starttime < t1 for tr in st):
            out.append(cod)
    return out


def run_pipeline(volcano_row, global_settings, ini, fin, lock_timeout=180, waveforms_dir=None):
    """Corre el pipeline completo de deteccion/localizacion para un volcan.

    volcano_row, global_settings: configuracion (lib/config.load_config)
    ini, fin: str ISO 'YYYY-MM-DDTHH:MM:SS' (ventana a procesar)
    waveforms_dir: carpeta con <estacion>.mseed; si se indica, las trazas se
        copian de ahi en vez de descargarse del servidor.

    Devuelve un dict con tiempos, conteos y estaciones con datos. Toma un lock
    exclusivo por volcan durante toda la corrida.
    """
    with volcano_lock(volcano_row.nombre_db, timeout=lock_timeout):
        return _run_pipeline_locked(volcano_row, global_settings, ini, fin, waveforms_dir)


def _run_pipeline_locked(volcano_row, global_settings, ini, fin, waveforms_dir=None):
    _ensure_nllbin_on_path(global_settings)

    volcano = volcano_row.nombre_db
    debug = bool(global_settings.debug)
    make_figures = bool(volcano_row.make_figures)
    channel_override = volcano_row.channel_override or None
    proximal_stations = (volcano_row.proximal_stations or '').split(',')
    distal_stations = (volcano_row.distal_stations or '').split(',')
    blacklist_amp = (volcano_row.blacklist_amp or '').split(',')
    clear_mseed = bool(global_settings.clear_mseed)
    port = global_settings.port
    max_workers = global_settings.max_workers

    # Defaults del registro para campos NULL y reglas automaticas
    # (MINPEV/MINSTA = 0) resueltas -- ver lib/params.effective.
    prm = effective(volcano_row, volcano_row.proximal_stations)
    clusterSecs = prm['clustersecs']
    minPEv = prm['minpev']
    minPLoc1 = prm['minploc1']
    minSta = prm['minsta']
    minStaLoc = prm['minstaloc']
    VpVs = prm['vpvs']
    VsError = prm['vserror']
    Vp = prm['vp']
    freqMinAmp = prm['freqminamp']
    freqMaxAmp = prm['freqmaxamp']
    t_trim_antes = prm['t_trim_antes']
    t_trim_desp = prm['t_trim_desp']
    post_event_time = prm['post_event_time']
    maxtimeExtendedP = prm['maxtimeextendedp']
    maxSP = prm['max_sp_secs']
    ml_cfg = config_ml(global_settings)  # escala y regla de promediado de la ML

    timings = {}
    print(volcano, ini, fin)

    start = time.time()
    clearMseedFolder(clear_mseed or waveforms_dir is not None, volcano)
    timings['clearMseedFolder'] = time.time() - start

    start = time.time()
    estaDfProx, estaDfDist, estaDfAll = get_sta_df(proximal_stations, distal_stations)
    timings['getStaDf'] = time.time() - start

    start = time.time()
    if waveforms_dir is not None:
        for cod in estaDfAll.cod.unique():
            src = os.path.join(waveforms_dir, cod + '.mseed')
            if os.path.isfile(src):
                shutil.copy(src, volcano_dir(volcano, 'mseed'))
    else:
        getWaves(ini, fin, estaDfAll, port, max_workers, debug, volcano, channel_override,
                 timeout=global_settings.waveform_timeout_secs or 15)
    timings['getWaves'] = time.time() - start

    # MINPEV/MINSTA automaticos: segun las proximales que trajeron traza en
    # esta ventana (una estacion caida no debe volver imposible la deteccion).
    prox_con_traza = _proximales_con_traza(volcano, estaDfProx.cod.unique(), ini, fin)
    prm = effective(volcano_row, volcano_row.proximal_stations, n_con_traza=len(prox_con_traza))
    minPEv, minSta = prm['minpev'], prm['minsta']
    print(f'Proximales con traza: {len(prox_con_traza)} ({",".join(prox_con_traza)}) '
          f'-> MINPEV={minPEv} MINSTA={minSta}')

    start = time.time()
    runPhaseNet(volcano, global_settings.python_exec, channel_override,
                use_server=bool(global_settings.phasenet_server),
                timeout=global_settings.phasenet_timeout_secs or 120)
    filter_picks(volcano, prm['min_p_prob'], prm['min_s_prob'])
    timings['runPhaseNet'] = time.time() - start

    if debug and make_figures:
        fig_raw_waveforms(ini, fin, volcano)
        fig_phasenet_picks(ini, fin, estaDfAll, volcano)

    start = time.time()
    detect = association1(estaDfProx, clusterSecs, minPEv, volcano)
    timings['association1'] = time.time() - start

    if detect:
        if make_figures:
            fig_clustering(volcano)

        start = time.time()
        saveEv1(minSta, t_trim_antes, t_trim_desp, post_event_time, volcano, freqMinAmp, freqMaxAmp)
        timings['saveEv1'] = time.time() - start

        start = time.time()
        loc1(ini, fin, volcano, minPLoc1, VpVs, minStaLoc, ml_cfg)
        timings['loc1'] = time.time() - start

        start = time.time()
        searchProximalS(volcano, ini, fin, minPLoc1, VpVs, VsError, freqMinAmp, freqMaxAmp, maxSP)
        timings['searchProximalS'] = time.time() - start

        start = time.time()
        loc2(ini, fin, volcano, minStaLoc, VpVs, 'proximal', ml_cfg)
        timings['loc2'] = time.time() - start

        if distal_stations and distal_stations[0] != '':
            start = time.time()
            searchExtended(ini, fin, volcano, estaDfDist, minPLoc1, Vp, VpVs, VsError,
                            freqMinAmp, freqMaxAmp, estaDfProx, maxtimeExtendedP, blacklist_amp,
                            proximal_stations)
            timings['searchExtended'] = time.time() - start

            start = time.time()
            loc2(ini, fin, volcano, minStaLoc, VpVs, 'extended', ml_cfg)
            timings['loc3'] = time.time() - start

        start = time.time()
        removeDuplicates(ini, fin, volcano)
        timings['removeDuplicates'] = time.time() - start

        if make_figures:
            evs_result, evs_names = get_eventos(ini, fin, volcano)
            for nev in evs_names:
                fig_event(nev, volcano, estaDfAll)

        start = time.time()
        eliminar_waves_antiguos(ini, volcano)
        timings['clearWaves'] = time.time() - start

    total = sum(timings.values())
    print("\nResumen parcial de tiempos:")
    for etapa, duracion in timings.items():
        print(f" - {etapa:20s}: {duracion:.2f} segundos")
    print(f"\nTiempo total:           {total:.2f} segundos")

    evs_result, evs_names = get_eventos(ini, fin, volcano)
    n_events_detected = len(evs_names)
    n_located = 0
    for nev in evs_names:
        year = nev.split('_')[1][:4]
        month = nev.split('_')[1][5:7]
        qml_path = os.path.join('data', volcano, 'evs', 'evs_quakeml', year, month, nev + '.qml')
        if os.path.isfile(qml_path):
            n_located += 1

    return {
        'timings': timings,
        'total_seconds': total,
        'n_events_detected': n_events_detected,
        'n_located': n_located,
        'efectivos': {'proximales_con_traza': prox_con_traza, 'minpev': minPEv, 'minsta': minSta},
    }
