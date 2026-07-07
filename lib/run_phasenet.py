#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed May  7 08:00:42 2025

@author: sistemas
"""
import subprocess
import time
from os import remove, listdir, getenv
from os.path import isfile, join
from dotenv import load_dotenv

# Cargar variables desde .env
load_dotenv()

TRIGGER  = 'phasenet.trigger'
DONE     = 'phasenet.done'
TIMEOUT  = 120  # segundos máximos esperando respuesta del servidor


def runPhaseNet(use_server=False):
    python_exec = getenv('PYTHON_EXEC')
    if python_exec is None:
        raise RuntimeError("La variable PYTHON_EXEC no está definida en el .env")

    if isfile('results/picks.csv'):
        remove('results/picks.csv')

    onlyfiles = [f for f in listdir('mseed') if isfile(join('mseed', f))]

    if len(onlyfiles) == 0:
        print('Sin trazas para el periodo')
        return False

    channel_override = getenv('CHANNEL_OVERRIDE')
    if channel_override:
        band = channel_override[:2]  # ej. 'BH' de 'BHZ'
        ch_Z, ch_N, ch_E = band+'Z', band+'N', band+'E'
    else:
        ch_Z, ch_N, ch_E = 'HHZ', 'HHN', 'HHE'

    with open('fname.csv', 'w') as fp:
        fp.write('fname,Z,N,E\n')
        for file in onlyfiles:
            fp.write(f'{file},{ch_Z},{ch_N},{ch_E}\n')

    if use_server:
        # Eliminar done previo para evitar falso positivo
        if isfile(DONE):
            remove(DONE)
        open(TRIGGER, 'w').close()
        t0 = time.time()
        while not isfile(DONE):
            if time.time() - t0 > TIMEOUT:
                raise TimeoutError('PhaseNet server no respondió en tiempo')
            time.sleep(0.1)
    else:
        subprocess.run([
            python_exec, 'PhaseNet/phasenet/predict.py',
            '--model=PhaseNet/model/190703-214543',
            '--data_list=fname.csv',
            '--data_dir=mseed',
            '--format=mseed',
            '--batch_size=1',
            #'--plot_figure'
        ])

    return True