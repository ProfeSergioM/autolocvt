#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue May  6 12:09:17 2025

@author: sistemas
"""

from obspy.clients.earthworm import Client
from obspy import UTCDateTime, Stream
from concurrent.futures import ThreadPoolExecutor

def download_waveform_for_station(staCod, dfSta, ini, fin, port, debug, channel_override=None):
    """
    Descarga y guarda las trazas para una estación específica.
    """
    st = Stream()
    for _, row in dfSta.iterrows():
        try:
            if debug:
                ip = row.historico
            else:
                ip = row.server
            channel = channel_override if channel_override else row.channel
            client = Client(ip, port)
            traza = client.get_waveforms('TC', row.station, row.location, channel,
                                         UTCDateTime(ini), UTCDateTime(fin))
            for tr in traza:
                tr.stats.station = staCod
                st.append(tr)
        except Exception as e:
            print(f"[{staCod}] Error en descarga: {e}")
    if len(st) > 0:
        try:
            st.write(f'mseed/{staCod}.mseed')
            print(f"[{staCod}] Guardado con éxito.")
        except Exception as e:
            print(f"[{staCod}] Error al guardar archivo: {e}")
    else:
        print(f"[{staCod}] Sin trazas válidas.")

def getWaves(ini, fin, estaDf, port, max_workers, debug, channel_override=None):
    max_workers=4
    """
    Descarga las trazas para todas las estaciones usando hilos paralelos.
    """
    print(f"⏳ Descargando {len(estaDf.cod.unique())} estaciones con {max_workers} hilos...")
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        for staCod in estaDf.cod.unique():
            dfSta = estaDf[estaDf.cod == staCod]
            executor.submit(download_waveform_for_station, staCod, dfSta, ini, fin, port, debug, channel_override)
