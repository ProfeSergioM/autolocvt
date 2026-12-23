#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue May  6 12:09:17 2025

@author: Sergio Morales Méndez
"""

import numpy as np
from obspy.clients.earthworm import Client
from obspy import UTCDateTime, Stream
from concurrent.futures import ThreadPoolExecutor

from lib.paths import volcano_file

# obspy.clients.earthworm.Client no pone timeout por defecto (timeout=None):
# si el servidor no es alcanzable (red distinta, firewall que dropea en vez
# de rechazar), el socket se cuelga indefinidamente en vez de fallar rapido,
# y una vez colgado ni SIGTERM lo interrumpe (Python reintenta la syscall
# automaticamente -- PEP 475). Con timeout explicito, como mucho tarda esto
# por estacion antes de tirar una excepcion que el caller ya sabe manejar.
# Ajustable en .env (WAVEFORM_TIMEOUT_SECS),
# no hardcodeado: la latencia de red varia entre despliegues.
DEFAULT_CLIENT_TIMEOUT = 15  # segundos, si no se pasa nada explicito


def _get_waveforms_from(ip, port, row, channel, ini, fin, staCod, timeout):
    client = Client(ip, port, timeout=timeout)
    pedir = lambda **k: client.get_waveforms('TC', row.station, row.location, channel,
                                             UTCDateTime(ini), UTCDateTime(fin), **k)
    traza = pedir()
    if bytes_mezclados(traza):
        traza = pedir(cleanup=False)  # un trozo por paquete, cada uno con su orden de bytes
    return traza


def limpiar(st):
    """
    Deja cada canal en tramos continuos sin repetir muestras: iguala el orden de bytes (merge rechaza
    mezclas >i4 / <i4), une los paquetes solapados del wave server (hasta 1523 trozos por
    hora) y conserva los cortes reales. Sobre trazas ya continuas no cambia nada.
    """
    for tr in st:
        tr.data = np.ascontiguousarray(tr.data, dtype=tr.data.dtype.newbyteorder('='))
    return st.merge(method=1).split()


def bytes_mezclados(st):
    """
    ObsPy une los paquetes contiguos decodificandolos todos con el orden de bytes del primero: si el
    servidor mezcla >i4 e <i4, parte de la traza sale con los bytes invertidos (valores > 2**24,
    imposibles en un digitalizador de 24 bits).
    """
    enteros = [tr.data for tr in st if tr.data.dtype.kind == 'i' and len(tr.data)]
    return len({d.dtype.str for d in enteros}) > 1 or any(np.abs(d.astype('i8')).max() > 2**24 for d in enteros)


def download_waveform_for_station(staCod, dfSta, ini, fin, port, debug, volcano,
                                   channel_override=None, timeout=DEFAULT_CLIENT_TIMEOUT):
    """
    Descarga y guarda las trazas para una estación específica.
    debug=True: intenta historico primero, si no hay datos cae al live.
    debug=False: siempre live.
    """
    st = Stream()
    for _, row in dfSta.iterrows():
        channel = channel_override if channel_override else row.channel
        traza = Stream()
        if debug:
            try:
                traza = _get_waveforms_from(row.historico, port, row, channel, ini, fin, staCod, timeout)
            except Exception:
                pass
            if len(traza) == 0:
                try:
                    traza = _get_waveforms_from(row.server, port, row, channel, ini, fin, staCod, timeout)
                except Exception as e:
                    print(f"[{staCod}] Error en descarga: {e}")
        else:
            try:
                traza = _get_waveforms_from(row.server, port, row, channel, ini, fin, staCod, timeout)
            except Exception as e:
                print(f"[{staCod}] Error en descarga: {e}")
        for tr in traza:
            tr.stats.station = staCod
            st.append(tr)
    if len(st) > 0:
        ruta = volcano_file(volcano, 'mseed', f'{staCod}.mseed')
        try:
            st = limpiar(st)
            if len(st) == 0:
                print(f"[{staCod}] Sin trazas válidas.")
                return
            st.write(ruta)
            print(f"[{staCod}] Guardado con éxito.")
        except Exception as e:
            print(f"[{staCod}] Error al guardar archivo: {e}")
    else:
        print(f"[{staCod}] Sin trazas válidas.")

def getWaves(ini, fin, estaDf, port, max_workers, debug, volcano, channel_override=None,
             timeout=DEFAULT_CLIENT_TIMEOUT):
    """
    Descarga las trazas para todas las estaciones usando hilos paralelos.
    """
    print(f"⏳ Descargando {len(estaDf.cod.unique())} estaciones con {max_workers} hilos...")
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        for staCod in estaDf.cod.unique():
            dfSta = estaDf[estaDf.cod == staCod]
            executor.submit(download_waveform_for_station, staCod, dfSta, ini, fin, port, debug, volcano,
                             channel_override, timeout)
