"""Configuration read from .env.

Every parameter in lib/params.py is read from the variable with the same name
in capital letters. An empty or missing variable takes the default of
lib/params.py, except the grid parameters, which must be present.
"""
import os
import sys
from types import SimpleNamespace

import pandas as pd
from dotenv import load_dotenv

from lib.params import PARAMS, STATION_FIELDS

VOLCANOES = 'static/volcanes.json'


def _bool(name, default):
    value = os.getenv(name, '').strip().lower()
    return default if value == '' else value in ('1', 'true', 'yes')


def _num(name, type_, default=None):
    value = os.getenv(name, '').strip()
    return default if value == '' else type_(value)


def load_config(path='.env'):
    """Returns (volcano, settings), the two objects used by lib/pipeline.py."""
    if not os.path.isfile(path):
        sys.exit(f'{path} not found. Run: cp .env.example .env')
    load_dotenv(path, override=True)
    name = os.getenv('VOLCANO', '').strip()
    table = pd.read_json(VOLCANOES)
    if name not in set(table.nombre_db):
        sys.exit(f"VOLCANO='{name}' is not in {VOLCANOES} (field nombre_db)")
    row = table[table.nombre_db == name].iloc[0]
    volcano = SimpleNamespace(
        nombre_db=name, latitud=float(row.latitud), longitud=float(row.longitud), altitud=float(row.altitud),
        nref=float(row.nref),
        make_figures=_bool('MAKE_FIGURES', False),
        **{f: os.getenv(f.upper(), '').replace(' ', '') for f in STATION_FIELDS},
        **{p.name: _num(p.name.upper(), p.type) for p in PARAMS})
    if not volcano.proximal_stations:
        sys.exit('PROXIMAL_STATIONS is empty')
    settings = SimpleNamespace(
        debug=_bool('DEBUG', True), clear_mseed=_bool('CLEAR_MSEED', True),
        port=_num('PORT', int), max_workers=_num('MAX_WORKERS', int, 4),
        nllbin=os.path.expanduser(os.getenv('NLLBIN', '').strip()),
        python_exec=os.getenv('PYTHON_EXEC', '').strip() or sys.executable,
        phasenet_server=_bool('PHASENET_SERVER', False),
        phasenet_timeout_secs=_num('PHASENET_TIMEOUT_SECS', int, 120),
        waveform_timeout_secs=_num('WAVEFORM_TIMEOUT_SECS', int, 15),
        ml_escala_json=os.getenv('ML_ESCALA_JSON', '') or None, ml_regla=os.getenv('ML_REGLA', '') or None,
        ml_regla_param=_num('ML_REGLA_PARAM', float), ml_min_estaciones=_num('ML_MIN_ESTACIONES', int))
    return volcano, settings


def snapshot(volcano, settings, **extra):
    """Configuration stored with each run. Paths and the server port are left out."""
    from lib import constants
    skip = {'nllbin', 'python_exec', 'port'}
    return {'volcano': vars(volcano), 'settings': {k: v for k, v in vars(settings).items() if k not in skip},
            'constants': constants.as_dict(), **extra}
