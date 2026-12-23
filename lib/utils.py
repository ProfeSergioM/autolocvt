#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import os
import numpy as np
from sklearn.cluster import MeanShift
from scipy import fft
from os import listdir
from os.path import isfile, join
from datetime import datetime,timedelta
from obspy.signal.invsim import estimate_magnitude
import pandas as pd
import shutil
from lib.paths import volcano_dir





def filtrar_por_fecha(df, col_fecha, fecha_ini, fecha_fin):
    """
    Filtra un DataFrame entre dos fechas, asegurando tipos compatibles.

    Parámetros:
    - df: DataFrame de entrada
    - col_fecha: nombre de la columna con fechas
    - fecha_ini: fecha inicial (datetime o string)
    - fecha_fin: fecha final (datetime o string)

    Retorna:
    - DataFrame filtrado entre [fecha_ini, fecha_fin)
    """
    # Convertir la columna a datetime64[ns] (si no lo es ya)
    df = df.copy()
    df[col_fecha] = pd.to_datetime(df[col_fecha], errors='coerce')

    # Convertir fechas de entrada a Timestamps
    fecha_ini = pd.Timestamp(fecha_ini)
    fecha_fin = pd.Timestamp(fecha_fin)

    # Filtrar entre fechas
    df_filtrado = df[(df[col_fecha] >= fecha_ini) & (df[col_fecha] < fecha_fin)]

    return df_filtrado

def convert_to_sql_safe(val):
    if pd.isna(val) or val is None:
        return None
    elif isinstance(val, float) or isinstance(val, np.floating):
        return float(val)
    elif isinstance(val, int) or isinstance(val, np.integer):
        return int(val)
    elif isinstance(val, str):
        return val
    else:
        return str(val)  # fallback

def match_order(sta, ref_list):
    # Elimina la primera letra (por ejemplo, 'S') si existe
    cod = sta[1:] if len(sta) > 1 else sta
    try:
        return ref_list.index(cod)
    except ValueError:
        return len(ref_list)

def direccionGeo(bearing):
    bearing = bearing % 360  # Normaliza el ángulo
    direcciones = [
        'N', 'NNE', 'NE', 'ENE',
        'E', 'ESE', 'SE', 'SSE',
        'S', 'SSO', 'SO', 'OSO',
        'O', 'ONO', 'NO', 'NNO'
    ]
    idx = int((bearing + 11.25) // 22.5) % 16
    return direcciones[idx]

def estimate_ml_from_waveform(stream, inv, dist_km, prof_km, freqdom):

    ampN = stream.select(component='N').merge()[0].data
    ampE = stream.select(component='E').merge()[0].data
    ampN = abs(ampN.min()) + ampN.max()
    ampE = abs(ampE.min()) + ampE.max()
    dist_hipo = np.sqrt(dist_km**2 + prof_km**2)
    ml = estimate_magnitude([inv[0][0][0].response, inv[0][0][0].response],
                            [ampN, ampE], 1 / freqdom, dist_hipo)
    return np.round(ml, 1)

def clear_folder(path):
    """
    Crea la carpeta si no existe y borra todo su contenido si existe.
    """
    os.makedirs(path, exist_ok=True)
    for nombre in os.listdir(path):
        ruta = os.path.join(path, nombre)
        if os.path.isfile(ruta) or os.path.islink(ruta):
            os.remove(ruta)
        elif os.path.isdir(ruta):
            shutil.rmtree(ruta)
            
def get_freqdom(data,sps=100):
    data.filter(type='highpass',freq=0.3)
    wave2fft = data.select(component='Z').merge()
    wave2fft = wave2fft[0].data
    FFT = abs(fft.rfft(wave2fft))
    samp=len(wave2fft)
    T=1/sps
    xf = fft.rfftfreq(samp, T)
    freqdom = xf[np.argmax(FFT)]
    return freqdom


def get_eventos(inicio,fin,volcan):
    save_folder = volcano_dir(volcan, 'evs')
    ininew = datetime.strptime(inicio,'%Y-%m-%dT%H:%M:%S').replace(day=1)
    finnew = datetime.strptime(fin,'%Y-%m-%dT%H:%M:%S').replace(day=1)
    finnew=finnew+timedelta(days=32)
    datelist = (pd.date_range(start=ininew,end=finnew,freq='ME')).values
    folders = [save_folder+'/evs_detect/'+str(x)[:4]+'/'+str(x)[5:7] for x in datelist]
    # El nombre del .pkl lleva el tiempo del primer pick P del evento
    # (<volcan>_YYYY-MM-DDTHH-MM-SS.ffffff.pkl, ver clustering.association1):
    # se usa para descartar sin abrirlos los eventos lejos de la ventana. Sin
    # esto cada llamada leia TODOS los .pkl del mes (y se llama ~8 veces por
    # ventana), lo que con enjambres se comia minutos por corrida. El margen
    # cubre picks P de estaciones lejanas posteriores al primero; el filtro
    # real por tiempoP de abajo sigue siendo el que decide.
    margen = timedelta(hours=1)
    ini_dt = datetime.strptime(inicio,'%Y-%m-%dT%H:%M:%S') - margen
    fin_dt = datetime.strptime(fin,'%Y-%m-%dT%H:%M:%S') + margen
    evs_result=[]
    fns =[]
    for evpath in folders:
        if os.path.isdir(evpath):
            evfile = [f for f in listdir(evpath) if isfile(join(evpath, f))]
            for ev in evfile:
                if ev.split('_')[0]==volcan:
                    try:
                        t_nombre = datetime.strptime(ev[len(volcan)+1:][:19].replace(' ','T'),
                                                     '%Y-%m-%dT%H-%M-%S')
                        if not (ini_dt <= t_nombre <= fin_dt):
                            continue
                    except ValueError:
                        pass  # nombre con otro formato: leerlo igual, como antes

                    # .pkl huerfano: eliminar_waves_antiguos ya borro su
                    # waveform (el .pkl se conserva DETECTION_RETENTION_DAYS).
                    # Pasa al reprocesar una ventana vieja: el evento ya se
                    # proceso y guardo en su momento, y sin waves ninguna etapa
                    # (searchExtended, searchProximalS, loc1/loc2) puede
                    # trabajarlo -- antes tiraba FileNotFoundError y abortaba
                    # la corrida entera. La re-deteccion de esta corrida crea
                    # su propio .pkl + waves y es la que se procesa.
                    waves_path = join(evpath.replace('/evs_detect/', '/evs_waves/'), ev[:-4] + '_waves.mseed')
                    if not isfile(waves_path):
                        continue

                    evdf = pd.read_pickle(evpath+'/'+ev)
                    evdf = evdf[(evdf.tiempoP>inicio)&(evdf.tiempoP<fin)]
                    if len(evdf)>0:
                        fns.append(ev[:-4])
                        evs_result.append(evdf)
    return evs_result,fns

def get_ev_clusters(df,bandwith):
    df['phase_time_dt'] = pd.to_datetime(df['phase_time'])
    df['phase_time_ms'] = (df['phase_time_dt'].astype('int64') // 10**6).astype(int)
    X = np.reshape(df.phase_time_ms.values, (-1, 1))
    X_scaled = X - X.min()
    ms = MeanShift(bandwidth=bandwith)
    ms.fit(X_scaled)
    labels = ms.labels_    
    return labels+1

RETENTION_MARGIN_HOURS = 6


def eliminar_waves_antiguos(ini, volcano):
    """Borra waves de eventos mas viejos que `ini` (el inicio de la ventana
    que se acaba de procesar) para no acumular disco.

    El corte nunca es mas reciente que "ahora - RETENTION_MARGIN_HOURS",
    aunque el `ini` del llamador este mas cerca de ahora (como en tiempo
    real, donde ini ~= ahora - 10min).
    """
    from pathlib import Path
    from obspy import UTCDateTime

    cutoff = min(UTCDateTime(ini), UTCDateTime.now() - RETENTION_MARGIN_HOURS * 3600)

    folder = Path(volcano_dir(volcano, 'evs')) / 'evs_waves'
    if not folder.exists():
        return
    for year_dir in folder.iterdir():
        if not year_dir.is_dir():
            continue
        for month_dir in year_dir.iterdir():
            if not month_dir.is_dir():
                continue
            for f in month_dir.glob("*.mseed"):
                try:
                    # Extraer fecha del nombre del archivo
                    name = f.name.split('_waves')[0]
                    fecha_str = name.split('_')[1]  # '240102_155925'
                    fecha_evento = UTCDateTime(fecha_str)
                    if fecha_evento < cutoff:
                        f.unlink()  # eliminar archivo
                        print(f"🗑️  Archivo eliminado por antigüedad: {f}")
                except Exception as e:
                    print(f"⚠️  No se pudo evaluar/eliminar {f.name}: {e}")

def clearMseedFolder(clear_mseed, volcano):
    if clear_mseed:
        folder = volcano_dir(volcano, 'mseed')

        # Limpiar los archivos dentro de la carpeta
        for filename in os.listdir(folder):
            file_path = os.path.join(folder, filename)
            try:
                if os.path.isfile(file_path) or os.path.islink(file_path):
                    os.unlink(file_path)
            except Exception as e:
                print(f'Failed to delete {file_path}. Reason: {e}')
                
                
def removeDuplicates(ini,fin,volcano):

    save_folder = volcano_dir(volcano, 'evs')
    endday = (datetime.strptime(ini,'%Y-%m-%dT%H:%M:%S')).replace(minute=59,second=59,hour=23)
    
    #inicio=prevday.strftime('%Y-%m-%dT%H:%M:%S')
    fin=endday.strftime('%Y-%m-%dT%H:%M:%S')
    evs,fns = get_eventos(ini,fin,volcano)
    
    fns2 = [datetime.strptime(x.split('_')[1][:-4],'%Y-%m-%dT%H-%M-%S').timestamp() for x in fns]
    fns2 = [x - min(fns2) for x in fns2]
    
    if len(evs)>0:
        X = np.reshape(fns2, (-1, 1))
        ms = MeanShift(bandwidth=1) #x segundos
        ms.fit(X)
        labels = ms.labels_
        
        df_evs = pd.DataFrame([labels,[len(ev) for ev in evs],fns]).T
        keep_i = df_evs.sort_values(by=[0,1]).drop_duplicates(subset=[0],keep='last').index
        to_delete = df_evs[~df_evs.index.isin(keep_i)]
        
        for remove in to_delete[2].values:
            yearev = remove.split('_')[1][:4]
            monthev = remove.split('_')[1][5:7]
            for paths in [save_folder+'/evs_detect/'+yearev+'/'+monthev+'/'+remove+'.pkl',
                          save_folder+'/evs_waves/'+yearev+'/'+monthev+'/'+remove+'_waves.mseed',
                          save_folder+'/evs_fig/'+yearev+'/'+monthev+'/'+remove+'.png',
                          save_folder+'/evs_scat/'+yearev+'/'+monthev+'/'+remove+'.scat',
                          save_folder+'/evs_quakeml/'+yearev+'/'+monthev+'/'+remove+'.qml'
                     ]:
            
            
    
                if os.path.isfile(paths):
                    os.remove(paths)