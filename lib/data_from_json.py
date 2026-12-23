#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue May  6 11:52:48 2025

@author: Sergio Morales Méndez
"""

import pandas as pd
import json

def get_sta_df(proximal_list, distal_list, json_path='static/estaciones-scnl.json'):
    """
    Carga las estaciones desde un archivo JSON estático y filtra por listas de códigos de estación.
    
    Args:
        proximal_list (list): Lista de códigos de estación (sin 'Z') para red proximal.
        distal_list (list): Lista de códigos de estación (sin 'Z') para red distal.
        json_path (str): Ruta al archivo JSON con metadatos de estaciones.

    Returns:
        (pd.DataFrame, pd.DataFrame): DataFrames para red proximal y distal.
    """
    # Agregar "Z" al final de cada código de estación
    proximal_stations = ['S'+sta for sta in proximal_list]
    distal_stations = ['S'+sta for sta in distal_list]

    # Leer archivo JSON
    try:
        with open(json_path, 'r', encoding='utf-8') as f:
            data = json.load(f)
        df = pd.DataFrame(data)
    except Exception as e:
        raise RuntimeError(f"❌ Error cargando el JSON: {e}")
    df = df[df.tipo=='SISMOLOGICA']
    # Filtrar por estación
    df_prox = df[df['station'].str[:-1].isin([x[1:] for x in proximal_stations])].copy()
    df_dist = df[df['station'].str[:-1].isin([x[1:] for x in distal_stations])].copy()
    df_all = pd.concat([df_prox , df_dist])
    # Mostrar advertencias si faltan estaciones
    missing_prox = set([x[1:] for x in proximal_stations]) - set(df['station'].str[:-1])
    missing_dist = set([x[1:] for x in distal_stations]) - set(df['station'].str[:-1])

    if missing_prox:
        print(f"⚠️  Estaciones proximales no encontradas: {missing_prox}")
    if missing_dist:
        print(f"⚠️  Estaciones distales no encontradas: {missing_dist}")

    return df_prox, df_dist, df_all