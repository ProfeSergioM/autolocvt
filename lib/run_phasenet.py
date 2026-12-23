#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed May  7 08:00:42 2025

@author: Sergio Morales Méndez
"""
import contextlib
import fcntl
import subprocess
import time
from os import remove, listdir, replace, stat
from os.path import getmtime, isfile, join

from lib.paths import (
    volcano_dir, volcano_file, PHASENET_LOCKFILE, PHASENET_HEARTBEAT, PHASENET_HEARTBEAT_STALE_SECS,
)
from lib.constants import PHASENET_MODEL_DIR, PHASENET_PISO_P_PROB, PHASENET_PISO_S_PROB

TRIGGER  = 'phasenet.trigger'
DONE     = 'phasenet.done'
DEFAULT_TIMEOUT = 120  # segundos, si no se pasa nada explicito (ajustable en .env)

# El servidor PhaseNet compartido procesa un trigger a la vez (un solo modelo
# cargado en memoria). El trigger/done es un archivo global compartido por
# TODOS los volcanes -- hay que serializar el tramo que lo toca para no pisar
# el pedido de otro volcan.
#
# Es un lock de archivo (fcntl), como lib/paths.py:volcano_lock, y sirve
# tanto entre threads como entre procesos.
#
# La espera del lock no es infinita: mientras se espera se mira el latido del
# servidor, y si esta muerto se falla enseguida.
LOCK_TIMEOUT = 600  # segundos; tope de seguridad, la cola normal es mucho menor
POLL_SECS = 0.02
# Un servidor viejo (sin el thread de latido de phasenet_server.py) no late
# mientras predice; 60 s cubre una prediccion larga de reprocesamiento sin
# confundirla con un servidor muerto.
HEARTBEAT_STALE_SECS = max(PHASENET_HEARTBEAT_STALE_SECS, 60)


def _check_server_alive():
    try:
        with open(PHASENET_HEARTBEAT) as f:
            latido = float(f.read().strip())
    except FileNotFoundError:
        raise RuntimeError('El servidor PhaseNet no esta corriendo (no hay heartbeat)')
    except ValueError:
        latido = getmtime(PHASENET_HEARTBEAT)  # leido justo mientras se escribia
    edad = time.time() - latido
    if edad > HEARTBEAT_STALE_SECS:
        raise RuntimeError(f'El servidor PhaseNet no responde (ultimo latido hace {edad:.0f} s)')


@contextlib.contextmanager
def _server_lock(timeout=LOCK_TIMEOUT):
    with open(PHASENET_LOCKFILE, 'w') as f:
        t0 = time.time()
        ultimo_chequeo = 0.0
        while True:
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                ahora = time.time()
                if ahora - t0 > timeout:
                    raise TimeoutError(f'No se obtuvo el turno del servidor PhaseNet en {timeout} s')
                if ahora - ultimo_chequeo > 1:
                    _check_server_alive()
                    ultimo_chequeo = ahora
                time.sleep(POLL_SECS)
        try:
            yield
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)


def _pedir_al_servidor(volcano, timeout):
    """Un pedido al servidor (con el lock ya tomado). Ver el protocolo en
    phasenet_server.py: trigger atomico y DONE con la identidad del pedido."""
    _check_server_alive()
    # Eliminar done previo para evitar falso positivo
    if isfile(DONE):
        remove(DONE)
    # El contenido del trigger le dice al servidor compartido que volcan
    # procesar (data_dir/data_list/result_dir), ya que ahora son por volcan.
    tmp = TRIGGER + '.tmp'
    with open(tmp, 'w') as fp:
        fp.write(volcano)
    st = stat(tmp)
    token = f'{st.st_ino}:{st.st_mtime_ns}'  # os.replace conserva inodo y mtime
    replace(tmp, TRIGGER)

    t0 = time.time()
    ultimo_chequeo = t0
    while True:
        if isfile(DONE):
            try:
                with open(DONE) as fp:
                    lineas = fp.read().splitlines()
            except FileNotFoundError:
                lineas = None
            if lineas is not None:
                # Sin contenido: servidor anterior a este protocolo (no
                # identifica el pedido), se acepta como antes.
                if not lineas:
                    return
                if lineas[0] == token:
                    if len(lineas) > 1 and lineas[1].startswith('ERROR'):
                        raise RuntimeError(f'PhaseNet fallo para {volcano}: {lineas[1][6:]}')
                    return
                # DONE de un pedido anterior (que ya habia vencido): se ignora.
        ahora = time.time()
        if ahora - t0 > timeout:
            raise TimeoutError('PhaseNet server no respondió en tiempo')
        if ahora - ultimo_chequeo > 1:
            _check_server_alive()
            ultimo_chequeo = ahora
        time.sleep(POLL_SECS)


def runPhaseNet(volcano, python_exec, channel_override=None, use_server=False, timeout=DEFAULT_TIMEOUT):
    if not python_exec:
        raise RuntimeError("python_exec no fue provisto (PYTHON_EXEC en .env)")

    picks_path = volcano_file(volcano, 'results', 'picks.csv')
    if isfile(picks_path):
        remove(picks_path)

    mseed_dir = volcano_dir(volcano, 'mseed')
    onlyfiles = [f for f in listdir(mseed_dir) if isfile(join(mseed_dir, f))]

    if len(onlyfiles) == 0:
        print('Sin trazas para el periodo')
        return False

    if channel_override:
        band = channel_override[:2]  # ej. 'BH' de 'BHZ'
        ch_Z, ch_N, ch_E = band+'Z', band+'N', band+'E'
    else:
        ch_Z, ch_N, ch_E = 'HHZ', 'HHN', 'HHE'

    fname_csv = volcano_file(volcano, 'fname.csv')
    with open(fname_csv, 'w') as fp:
        fp.write('fname,Z,N,E\n')
        for file in onlyfiles:
            fp.write(f'{file},{ch_Z},{ch_N},{ch_E}\n')

    if use_server:
        with _server_lock():
            _pedir_al_servidor(volcano, timeout)
    else:
        subprocess.run([
            python_exec, 'PhaseNet/phasenet/predict.py',
            f'--model={PHASENET_MODEL_DIR}',
            f'--min_p_prob={PHASENET_PISO_P_PROB}',
            f'--min_s_prob={PHASENET_PISO_S_PROB}',
            f'--data_list={fname_csv}',
            f'--data_dir={mseed_dir}',
            f'--result_dir={volcano_dir(volcano, "results")}',
            '--format=mseed',
            '--batch_size=1',
            #'--plot_figure'
        ])

    return True

def filter_picks(volcano, min_p_prob, min_s_prob):
    """Deja en results/picks.csv solo los picks que pasan el umbral de este
    volcan. PhaseNet entrega todo lo que supera el piso comun
    (lib/constants.PHASENET_PISO_*); el umbral real es por volcan."""
    import pandas as pd

    picks_path = volcano_file(volcano, 'results', 'picks.csv')
    if not isfile(picks_path):
        return
    picks = pd.read_csv(picks_path)
    if picks.empty:
        return
    umbral = picks.phase_type.map({'P': min_p_prob, 'S': min_s_prob})
    picks[picks.phase_score >= umbral].to_csv(picks_path, index=False)
