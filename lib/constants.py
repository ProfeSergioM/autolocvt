#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Umbrales del algoritmo que no se configuran en .env. process_period.py los
registra en la base junto con la configuracion de cada corrida.

Ojo: phasenet_server.py es un proceso aparte que lee PHASENET_* al arrancar.
Si se editan aca hay que reiniciarlo, si no el snapshot registra un valor
que el servidor todavia no esta usando.
"""

# Picking PhaseNet (phasenet_server.py / extract_picks). Es un piso comun a
# todos los volcanes: el servidor es uno solo, asi que entrega todo pick con
# probabilidad >= piso y cada volcan filtra despues con su propio umbral
# (Volcano.min_p_prob / min_s_prob, lib/run_phasenet.filter_picks). Filtrar
# despues da los mismos picks que pedirlos con ese umbral directamente.
PHASENET_MODEL_DIR = 'PhaseNet/model/190703-214543'
PHASENET_PISO_P_PROB = 0.1
PHASENET_PISO_S_PROB = 0.1

# Duracion de coda por STA/LTA sobre la componente Z (lib/save_ev_1.py)
STA_LTA_STA_SECS = 1
STA_LTA_LTA_SECS = 3
STA_LTA_ON = 1.6
STA_LTA_OFF = 0.5

# Ventana de amplitud para ML = N * S-P, para no agarrar un evento posterior (lib/locs.py)
AMP_WINDOW_SP_MULT = 3


def as_dict():
    return {k: v for k, v in globals().items() if k.isupper()}
