#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Registro unico de los parametros por volcan. De aca salen las variables que
lee lib/config.py desde .env (el nombre en mayusculas) y las opciones de main.py.
"""
from dataclasses import dataclass


@dataclass(frozen=True)
class Param:
    name: str            # nombre del parametro (en .env, en mayusculas)
    label: str
    type: type           # int | float
    unit: str
    group: str
    help: str = ''
    min: float = None
    max: float = None
    step: float = None
    default: float = None  # sugerido para un volcan sin calibrar (valores tipicos de la red)
    afecta_grilla: bool = False  # cambiarlo exige regenerar las grillas NLL


DETECCION = 'Detección y asociación'
FASES = 'Búsqueda de fases'
FORMA_ONDA = 'Forma de onda y amplitud'
LOCALIZACION = 'Localización'
SELECCION = 'Criterios de selección del catálogo'
GRILLA = 'Grilla NLL'

PARAMS = [
    Param('clustersecs', 'CLUSTERSECS', int, 's', DETECCION, min=1, max=60, step=1, default=4, help=(
        'Ancho (bandwidth del MeanShift) para agrupar picks P de la red proximal en un mismo evento. '
        'Si es muy chico un evento se parte en varios; muy grande junta eventos seguidos. '
        'Primer borrador para un volcán nuevo: distancia máxima entre estaciones proximales / 4 km/s.')),
    Param('minpev', 'MINPEV', int, 'estaciones', DETECCION, min=0, max=20, step=1, default=1, help=(
        'Mínimo de estaciones proximales con P para declarar un evento en la asociación. '
        'También es el mínimo de fases para guardar la CLA. '
        '0 = automático en cada ventana, según las estaciones proximales que tengan traza: '
        '1 si son 2 o menos, 50%+1 si son 3 o más.')),
    Param('minsta', 'MINSTA', int, 'estaciones', DETECCION, min=0, max=20, step=1, default=1, help=(
        'Mínimo de estaciones con P para guardar el evento detectado (pkl + waves). '
        '0 = automático: igual a MINPEV efectivo.')),
    Param('min_p_prob', 'PROB. MÍN. P', float, '', DETECCION, min=0.1, max=0.99, step=0.05, default=0.5, help=(
        'Probabilidad mínima de PhaseNet para aceptar un pick P de este volcán. '
        'Más bajo detecta eventos más chicos pero con más picks falsos.')),
    Param('min_s_prob', 'PROB. MÍN. S', float, '', DETECCION, min=0.1, max=0.99, step=0.05, default=0.5, help=(
        'Probabilidad mínima de PhaseNet para aceptar un pick S de este volcán.')),

    Param('minploc1', 'MINPLOC1', int, 'fases P', FASES, min=1, max=99, step=1, default=2, help=(
        'Con al menos estas P proximales se estima un origen y se buscan S y P distales con tiempos '
        'teóricos; con menos, se busca la S justo después de la P (evento visto en pocas estaciones). '
        'Un valor alto (ej. 99) fuerza siempre la segunda rama.')),
    Param('vpvs', 'VPVS', float, '', FASES, min=1.4, max=2.2, step=0.01, default=1.76, afecta_grilla=True, help=(
        'Razón Vp/Vs. Define la ventana teórica de búsqueda de S y la velocidad S de la grilla NLL '
        '(hay que regenerar las grillas al cambiarla).')),
    Param('vserror', 'VSERROR', float, 'fracción', FASES, min=0.0, max=1.0, step=0.05, default=0.5, help=(
        'Tolerancia relativa de la ventana de búsqueda de S: deltaP·VpVs·(1 ± VSERROR).')),
    Param('vp', 'VP', float, 'km/s', FASES, min=1.0, max=8.0, step=0.1, default=4.0, help=(
        'Velocidad P usada para predecir arribos en estaciones distales (búsqueda extendida).')),
    Param('max_sp_secs', 'S-P MÁX', float, 's', FASES, min=1.0, max=60.0, step=0.5, default=10.0, help=(
        'Con pocas P (sin origen estimado) la S se busca hasta este tiempo después de la P.')),
    Param('maxtimeextendedp', 'MAXTIMEEXTENDEDP', float, 's', FASES, min=0.0, max=120.0, step=0.5, default=13.0, help=(
        'Tiempo máximo después de la P de referencia en que se busca la P en estaciones distales. '
        'Primer borrador para un volcán nuevo: distancia máxima volcán–estación distal / 4 km/s.')),

    Param('t_trim_antes', 'T_TRIM_ANTES', int, 's', FORMA_ONDA, min=0, max=60, step=1, default=2, help=(
        'Segundos antes de la primera P que se guardan en el waves del evento.')),
    Param('t_trim_desp', 'T_TRIM_DESP', int, 's', FORMA_ONDA, min=10, max=600, step=5, default=120, help=(
        'Segundos después de la primera P que se guardan en el waves del evento '
        '(debe cubrir la S y la coda; también limita la ventana de amplitud para ML).')),
    Param('post_event_time', 'POST_EVENT_TIME', int, 's', FORMA_ONDA, min=0, max=120, step=1, default=10, help=(
        'Margen que se suma al fin de coda estimado por STA/LTA.')),
    Param('freqminamp', 'FREQMINAMP', float, 'Hz', FORMA_ONDA, min=0.01, max=49.0, step=0.1, default=0.5, help=(
        'Corte inferior del pasabanda aplicado a las waves guardadas, a ampHF y a las amplitudes para ML.')),
    Param('freqmaxamp', 'FREQMAXAMP', float, 'Hz', FORMA_ONDA, min=0.1, max=49.0, step=0.5, default=15.0, help=(
        'Corte superior del pasabanda (debe ser mayor que FREQMINAMP).')),

    Param('minstaloc', 'MINSTALOC', int, 'estaciones', LOCALIZACION, min=1, max=30, step=1, default=3, help=(
        'Mínimo de estaciones usadas por NonLinLoc para aceptar una localización.')),

    Param('maxerh', 'MAXERH', float, 'km', SELECCION, min=0.0, max=100.0, step=0.5, default=15.0, help=(
        'Error horizontal máximo del catálogo (select_catalog.py).')),
    Param('maxerz', 'MAXERZ', float, 'km', SELECCION, min=0.0, max=100.0, step=0.5, default=15.0, help=(
        'Error vertical máximo del catálogo (select_catalog.py).')),
    Param('maxgap', 'MAXGAP', float, '°', SELECCION, min=0.0, max=360.0, step=5.0, default=310.0, help=(
        'Gap azimutal máximo del catálogo (select_catalog.py).')),

    Param('ynum', 'YNUM', int, 'nodos', GRILLA, min=10, max=10000, step=10, default=2000, afecta_grilla=True, help=(
        'Nodos horizontales de la grilla 2D de NLL (Vel2Grid).')),
    Param('znum', 'ZNUM', int, 'nodos', GRILLA, min=10, max=10000, step=10, default=1050, afecta_grilla=True, help=(
        'Nodos en profundidad de la grilla 2D de NLL.')),
    Param('gridsize', 'GRIDSIZE', float, 'km', GRILLA, min=0.01, max=5.0, step=0.01, default=0.1, afecta_grilla=True, help=(
        'Tamaño de celda de la grilla NLL.')),
    Param('ro', 'RO', float, 'g/cm³', GRILLA, min=1.0, max=4.0, step=0.1, default=2.7, afecta_grilla=True, help=(
        'Densidad de las capas del modelo de velocidad (Vel2Grid).')),
]

BY_NAME = {p.name: p for p in PARAMS}
GROUPS = list(dict.fromkeys(p.group for p in PARAMS))

# Overrides de una corrida de prueba (main.py / Test-Tuning): todo menos la
# grilla, que no se puede cambiar sin regenerar los tiempos de viaje. VPVS si
# (define la ventana de busqueda de S), aunque NLL siga con la grilla vieja.
OVERRIDABLE = [p for p in PARAMS if p.group != GRILLA]

# Campos de texto de Volcano que tambien son configuracion (no numericos).
STATION_FIELDS = ['proximal_stations', 'distal_stations', 'blacklist_amp', 'channel_override']


# Parametros donde 0 (o NULL) significa "calcular con la regla automatica".
AUTO_ZERO = {'minpev', 'minsta'}


def minpev_auto(n_proximales):
    """Regla por defecto de MINPEV: 1 estacion si hay 2 o menos estaciones
    proximales, mayoria simple (50%+1) si hay 3 o mas. En el pipeline
    n_proximales son las que tienen traza en la ventana, no las configuradas."""
    return 1 if n_proximales <= 2 else n_proximales // 2 + 1


def n_proximales(proximal_stations):
    return len([s for s in (proximal_stations or '').split(',') if s.strip()])


def effective(values, proximal_stations, n_con_traza=None):
    """Valores con que corre el pipeline: default del registro si el campo es
    NULL (volcan sin calibrar) y reglas automaticas resueltas (MINPEV/MINSTA=0).
    values: dict name -> valor (o un objeto Volcano).
    n_con_traza: estaciones proximales con datos en la ventana (pipeline); sin
    eso la regla usa las configuradas."""
    get = values.get if isinstance(values, dict) else (lambda k: getattr(values, k, None))
    out = {}
    for p in PARAMS:
        v = get(p.name)
        out[p.name] = p.default if v is None else v
    if not out['minpev']:
        n = n_proximales(proximal_stations) if n_con_traza is None else n_con_traza
        out['minpev'] = minpev_auto(n)
    if not out['minsta']:
        out['minsta'] = out['minpev']
    return out


def describe_auto(name, value, proximal_stations):
    """Texto que explica MINPEV/MINSTA cuando estan en automatico, o None."""
    if name not in AUTO_ZERO or value:
        return None
    if name == 'minsta':
        return 'automático → igual a MINPEV efectivo'
    n = n_proximales(proximal_stations)
    return (f'automático según estaciones proximales con traza en cada ventana '
            f'(con las {n} configuradas: {minpev_auto(n)})')


def validate(values, proximal_stations=None):
    """Errores de consistencia entre parametros (dict name -> valor).
    Devuelve una lista de mensajes; vacia si todo esta bien."""
    errores = []
    if proximal_stations is not None:
        n = n_proximales(proximal_stations)
        eff = effective(values, proximal_stations)
        if n and eff['minpev'] > n:
            errores.append(f'MINPEV efectivo = {eff["minpev"]} es mayor que las {n} estaciones proximales: '
                           'nunca se detectaría un evento.')
    for name, v in values.items():
        p = BY_NAME.get(name)
        if p is None or v is None:
            continue
        if p.min is not None and v < p.min:
            errores.append(f'{p.label} = {v} es menor que el mínimo {p.min:g} {p.unit}'.strip())
        if p.max is not None and v > p.max:
            errores.append(f'{p.label} = {v} es mayor que el máximo {p.max:g} {p.unit}'.strip())
    fmin, fmax = values.get('freqminamp'), values.get('freqmaxamp')
    if fmin is not None and fmax is not None and fmin >= fmax:
        errores.append('FREQMINAMP debe ser menor que FREQMAXAMP.')
    return errores
