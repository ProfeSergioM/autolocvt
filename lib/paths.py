#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Rutas de trabajo namespaced por volcan.

Antes cada carpeta de trabajo (model/, time/, inputs/, mseed/, obs/, loc/,
gmt/, results/, resultados/) vivia en la raiz del proyecto y asumia un unico
volcan activo. Ahora todo vive bajo data/<volcano>/... para poder procesar
varios volcanes desde la misma carpeta sin pisarse.

`invs/` (inventarios de estacion) sigue siendo global: no es dato por volcan.
"""
import contextlib
import os
import time

DATA_ROOT = 'data'

# Archivos de control del servicio PhaseNet compartido (ver phasenet_server.py
# y lib/run_phasenet.py).
PHASENET_HEARTBEAT = 'phasenet_server.heartbeat'
PHASENET_PIDFILE = 'phasenet_server.pid'
PHASENET_HEARTBEAT_STALE_SECS = 15
PHASENET_LOCKFILE = 'phasenet_server.lock'


def volcano_dir(volcano, *parts):
    """Devuelve (creando si hace falta) un directorio bajo data/<volcano>/<parts>."""
    path = os.path.join(DATA_ROOT, volcano, *parts)
    os.makedirs(path, exist_ok=True)
    return path


def volcano_file(volcano, *parts):
    """Devuelve la ruta de un archivo bajo data/<volcano>/<parts>, creando el directorio contenedor."""
    path = os.path.join(DATA_ROOT, volcano, *parts)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    return path


class LockTimeout(Exception):
    pass


@contextlib.contextmanager
def volcano_lock(volcano, timeout=180):
    """Lock exclusivo por volcan, a nivel de archivo, entre procesos. Evita
    que dos corridas pisen a la vez data/<volcano>/ (mseed, picks.csv,
    etc, que son por-volcan pero no por-corrida).
    """
    import fcntl  # solo disponible/necesario en linux; el pipeline no corre en otro OS

    path = volcano_file(volcano, '.pipeline.lock')
    f = open(path, 'w')
    t0 = time.time()
    try:
        while True:
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                if time.time() - t0 > timeout:
                    raise LockTimeout(
                        f'No se pudo tomar el lock de {volcano} despues de {timeout}s '
                        '(hay otra corrida en curso para este volcan)'
                    )
                time.sleep(0.5)
        yield
    finally:
        fcntl.flock(f, fcntl.LOCK_UN)
        f.close()
