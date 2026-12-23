#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Magnitud local (ML): escala de atenuación y regla para combinar las ML de
cada estación en la ML del evento. Antes la tabla estaba escrita a mano dos
veces en lib/locs.py (loc1 y loc2) y la ML del evento era siempre la media.

La configuración viene de .env (ML_ESCALA_JSON, ML_REGLA, ML_REGLA_PARAM,
ML_MIN_ESTACIONES). Vacía, usa la tabla de Richter (1958) y la media.

ML_estación = log10(A_WA) + (-log A0)(distancia)
  A_WA: amplitud Wood-Anderson cero-pico en mm (máximo entre N y E),
        estimada con la respuesta del instrumento.
  -log A0: interpolada linealmente en la tabla, al km entero (como antes).
"""
import json

import numpy as np

# Tabla -log A0 de Richter (1958) por distancia epicentral (km): la que usaba
# lib/locs.py desde el principio.
ESCALA_DEFECTO = {
    'nombre': 'Richter (1958), tabla −log A0',
    'distancia': 'epicentral',
    'distancias_km': [0, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 65, 75, 80, 90, 100, 115, 135, 155,
                      175, 195, 210, 235, 255, 275, 295, 315, 335, 355, 385, 410, 445, 485, 530, 575,
                      600, 700, 800, 900, 1000],
    'log_a0': [1.4, 1.5, 1.6, 1.7, 1.9, 2.1, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.8, 2.9, 3.0, 3.0, 3.1, 3.2,
               3.3, 3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.1, 4.2, 4.3, 4.4, 4.5, 4.6, 4.7, 4.8, 4.9,
               5.1, 5.2, 5.4, 5.5, 5.7],
}

# Reglas para la ML del evento. param: significado según la regla.
REGLAS = {
    'media': ('Media', None,
              'Promedio simple de todas las estaciones (criterio original).'),
    'mediana': ('Mediana', None,
                'Valor central: no se mueve con una estación fuera de rango.'),
    'media_recortada': ('Media recortada', 'Fracción recortada en cada extremo (0–0.4)',
                        'Ordena las ML y descarta esa fracción en cada extremo antes de promediar '
                        '(con 0.2 y 5 estaciones, se va la más baja y la más alta).'),
    'media_sin_atipicos': ('Media sin atípicos (MAD)', 'k (veces la desviación robusta)',
                           'Descarta las estaciones que se alejan de la mediana más de k·1.4826·MAD '
                           'y promedia el resto. Con k = 2.5 es un criterio habitual.'),
}
REGLA_DEFECTO = 'media'
PARAM_DEFECTO = {'media_recortada': 0.2, 'media_sin_atipicos': 2.5}


def cargar_escala(texto_json):
    """Escala desde ML_ESCALA_JSON (None o inválida -> la de defecto)."""
    if not texto_json:
        return ESCALA_DEFECTO
    try:
        esc = json.loads(texto_json)
        validar_escala(esc)
        return esc
    except (ValueError, TypeError, KeyError):
        return ESCALA_DEFECTO


def validar_escala(esc):
    """Lanza ValueError si la tabla no sirve para interpolar."""
    d, a = esc['distancias_km'], esc['log_a0']
    if len(d) != len(a) or len(d) < 2:
        raise ValueError('La tabla necesita al menos 2 filas y el mismo número de distancias y valores.')
    if any(np.diff(d) <= 0):
        raise ValueError('Las distancias deben ser estrictamente crecientes.')
    if d[0] > 0:
        raise ValueError('La tabla debe empezar en 0 km.')


def menos_log_a0(dist_km, escala):
    """-log A0 interpolado al km entero (mismo criterio que la tabla original
    con interp1d sobre np.arange); fuera de la tabla se usa el último valor."""
    d = np.asarray(escala['distancias_km'], dtype=float)
    a = np.asarray(escala['log_a0'], dtype=float)
    km = min(max(int(dist_km), 0), d[-1])
    return float(np.interp(km, d, a))


def ml_estacion(wa_mm, dist_km, escala):
    """ML de una estación, truncada a un decimal (como antes). None si la
    amplitud no sirve."""
    if wa_mm is None or not np.isfinite(wa_mm) or wa_mm <= 0:
        return None
    ml = np.log10(wa_mm) + menos_log_a0(dist_km, escala)
    return float(np.trunc(ml * 10) / 10)


def ml_evento(valores, regla=REGLA_DEFECTO, param=None, min_estaciones=1):
    """Combina las ML por estación.

    Devuelve (ml, usadas) con ml redondeada a un decimal (None si hay menos
    de min_estaciones) y usadas = lista de bool, una por valor, que dice qué
    estaciones entraron al cálculo (las demás quedan con peso 0 en el QuakeML).
    """
    x = np.asarray(valores, dtype=float)
    n = len(x)
    usadas = np.ones(n, dtype=bool)
    if n == 0 or n < (min_estaciones or 1):
        return None, usadas.tolist()
    regla = regla if regla in REGLAS else REGLA_DEFECTO
    if param is None:
        param = PARAM_DEFECTO.get(regla)

    if regla == 'mediana':
        ml = float(np.median(x))
    elif regla == 'media_recortada':
        k = int(np.floor(n * min(max(param, 0.0), 0.4)))
        if k > 0 and n - 2 * k >= 1:
            orden = np.argsort(x, kind='stable')
            usadas[:] = False
            usadas[orden[k:n - k]] = True
        ml = float(x[usadas].mean())
    elif regla == 'media_sin_atipicos':
        med = np.median(x)
        mad = 1.4826 * np.median(np.abs(x - med))
        if n >= 3 and mad > 0:
            usadas = np.abs(x - med) <= param * mad
        ml = float(x[usadas].mean())
    else:
        ml = float(x.mean())
    return float(np.round(ml, 1)), usadas.tolist()


def config_desde(global_settings):
    """dict con la configuración de ML a partir de la configuración global."""
    gs = global_settings
    return {
        'escala': cargar_escala(getattr(gs, 'ml_escala_json', None)),
        'regla': getattr(gs, 'ml_regla', None) or REGLA_DEFECTO,
        'param': getattr(gs, 'ml_regla_param', None),
        'min_estaciones': getattr(gs, 'ml_min_estaciones', None) or 1,
    }


CONFIG_DEFECTO = {'escala': ESCALA_DEFECTO, 'regla': REGLA_DEFECTO, 'param': None, 'min_estaciones': 1}
