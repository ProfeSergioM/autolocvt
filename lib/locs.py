#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May  8 15:12:13 2025
@author: Sergio Morales Méndez
"""

# === Estándar de Python ===
import os
import subprocess
from pathlib import Path
from datetime import datetime

# === Bibliotecas científicas ===
import numpy as np
import pandas as pd
import math
from scipy import signal,interpolate
# === ObsPy ===
from obspy.geodetics import degrees2kilometers
from obspy import read_events, read, UTCDateTime
from obspy.core.inventory import read_inventory
from obspy.core.event import Magnitude, read_events
from obspy.core.event.base import WaveformStreamID
from obspy.core.event.magnitude import (
    StationMagnitude,
    StationMagnitudeContribution
)
from obspy.signal.invsim import estimate_wood_anderson_amplitude_using_response

# === Librerías del proyecto ===
from lib.utils import get_eventos, clear_folder,get_freqdom, estimate_ml_from_waveform
from lib.create_NLL_inputs import create_obs_input, create_nll_input
from lib.paths import volcano_dir, volcano_file

from lib.constants import AMP_WINDOW_SP_MULT  # noqa: E402  (ver lib/constants.py)
from lib.magnitud import CONFIG_DEFECTO as ML_CONFIG_DEFECTO, ml_estacion, ml_evento  # noqa: E402

# Tope por llamada a NLLoc/LocSum/Grid2GMT (normalmente ~30-40 ms). Sin el, un
# binario colgado deja colgada la corrida;
# con el, la corrida falla con TimeoutExpired y se reintenta en la proxima vuelta.
NLL_TIMEOUT_SECS = 120


def _sp_por_estacion(evqml):
    """S-P por estacion (en segundos) a partir de los arribos P/S del QuakeML,
    mas el promedio entre las estaciones que sí tienen ambas fases.

    Se usa para acotar la ventana de amplitud del calculo de ML a la señal
    propia del evento: el _waves.mseed guardado por saveEv1() puede llegar a
    t_trim_desp segundos despues del onset (120s tipico), tiempo de sobra
    para que entre un evento distinto (mas grande) que ocurra poco despues
    del que se esta magnitudeando.

    Devuelve (sp_por_estacion: dict station_code->segundos, promedio: float|None).
    """
    fases = {}
    for ar in evqml[0].origins[0].arrivals:
        if ar.phase not in ('P', 'S'):
            continue
        for pi in evqml[0].picks:
            if pi.resource_id == ar.pick_id:
                fases.setdefault(pi.waveform_id.station_code, {})[ar.phase] = pi.time
                break

    # Solo S-P > 0: con sismicidad alta un evento puede quedarse con la S de un
    # evento anterior (o la P de uno posterior) en la misma estacion, y un S-P
    # <= 0 haria que st.trim(P, P+N*(S-P)) reviente con "startime is larger
    # than endtime". Esas estaciones caen al promedio de las validas.
    sp = {sta: t['S'] - t['P'] for sta, t in fases.items()
          if 'P' in t and 'S' in t and t['S'] > t['P']}
    promedio = (sum(sp.values()) / len(sp)) if sp else None
    return sp, promedio



def ml_estacion_desde_ondas(st, inv, station_code, pick_time, sp_sta, dist_km, escala):
    """ML de una estacion a partir del _waves.mseed del evento (lo usan
    loc1 y loc2, asi el calculo es uno solo).

    st: stream del evento (todas las estaciones, ya filtrado como en saveEv1).
    station_code: codigo NLL de la estacion ('SLAS'). sp_sta: S-P de la
    estacion (o el promedio del evento) para acotar la ventana de amplitud a
    P .. P + AMP_WINDOW_SP_MULT*(S-P): el _waves.mseed puede llegar hasta
    t_trim_desp segundos despues del onset y agarrar un evento distinto (mas
    grande) que venga poco despues. Devuelve la ML o None si no se puede
    (sin N/E, sin frecuencia dominante, distancia 0 o fuera de rango)."""
    st = st.select(station='S' + station_code[1:])
    if sp_sta is not None:
        st = st.trim(starttime=pick_time, endtime=pick_time + AMP_WINDOW_SP_MULT * sp_sta)
    if not (len(st.select(component='N')) > 0 and len(st.select(component='E')) > 0
            and len(st.select(component='Z')) > 0):  # sin Z no hay frecuencia dominante
        return None
    # amplitud pico a pico en cuentas
    ampN_ctas = st.select(component='N').merge(fill_value=0)[0].data
    ampE_ctas = st.select(component='E').merge(fill_value=0)[0].data
    ampN_ctas = abs(ampN_ctas.min()) + ampN_ctas.max()
    ampE_ctas = abs(ampE_ctas.min()) + ampE_ctas.max()
    freqdom = get_freqdom(st)  # FRECUENCIA DOMINANTE
    if not (freqdom > 0 and dist_km > 0):
        return None
    resp_N = inv.select(station=station_code[1:] + 'N')[0][0][0].response
    maxwa_N = estimate_wood_anderson_amplitude_using_response(resp_N, ampN_ctas, 1 / freqdom)
    resp_E = inv.select(station=station_code[1:] + 'E')[0][0][0].response
    maxwa_E = estimate_wood_anderson_amplitude_using_response(resp_E, ampE_ctas, 1 / freqdom)
    # Escala -log A0 configurable (lib/magnitud.py)
    ml = ml_estacion(max(maxwa_N, maxwa_E), dist_km, escala)
    return ml if ml is not None and -10 < ml < 10 else None

def loc1(ini,fin,volcano,minPLoc1,VpVs,minStaLoc,ml_cfg=None):
    ml_cfg = ml_cfg or ML_CONFIG_DEFECTO
    #from obspy import read_events
    save_folder = volcano_dir(volcano, 'evs')
    evs = get_eventos(ini,fin,volcano)
    picks=pd.read_csv(volcano_file(volcano, 'resultados', '4_clusterP.csv'))
    print('Localizar solo con P')
    obs_dir = volcano_dir(volcano, 'obs')
    loc_dir = volcano_dir(volcano, 'loc')
    gmt_dir = volcano_dir(volcano, 'gmt')
    for nev in evs[1]:
        loc=False
        clear_folder(obs_dir)
        clear_folder(loc_dir)
        clear_folder(gmt_dir)
        picks_ev = picks[picks.ev_name==nev]
        if len(picks_ev)>=minPLoc1: #si hay eventos con mas de "minPLoc1 P en red proximal (clasificados)
            create_obs_input(nev,volcano)
            ##create NLL input

            outdir_NLLoc_input = create_nll_input(volcano,nev,VpVs)
            subprocess.run(['NLLoc',os.getcwd()+'/'+outdir_NLLoc_input], timeout=NLL_TIMEOUT_SECS)
            #LocSum
            subprocess.run(['LocSum',loc_dir+'/'+nev+'.sum.grid0.loc','1',loc_dir+'/'+nev,loc_dir+'/'+nev+'.*.*.grid0.loc'], timeout=NLL_TIMEOUT_SECS)
            #Grid2GMT
            subprocess.run(['Grid2GMT',os.getcwd()+'/'+volcano_file(volcano, 'inputs', '1_Vel2Grid_input_'+volcano),loc_dir+'/'+nev,gmt_dir+'/','L','S'], timeout=NLL_TIMEOUT_SECS)

            if os.path.isfile(loc_dir+'/last.hyp'):
                try:
                    evcat = read_events(loc_dir+"/last.hyp")[0]
                    if (evcat.origins[0].quality.used_station_count>=minStaLoc):
                        filename=loc_dir+'/'+nev+'.hyp'
                        with open(filename) as file:
                            lines = file.readlines()
                            lines = [line.rstrip() for line in lines]
                            if len(lines)>0:
                                scatter=[]
                                go=False
                                for line in lines:
                                    if line[0:7]=='SCATTER':
                                        go=True
                                    if go==True:
                                        scatter.append(line)
                                scatter2=scatter[1:-3]

                                PDF=[]

                                for line in scatter2:
                                    PDF.append(float(line.split()[3]))

                                #PDF_VALS = np.array(PDF)
                                PDF_XY = pd.read_csv(loc_dir+'/'+nev+'.scat.lonlat.XY',header=None,sep=' ')
                                PDF_ZY = pd.read_csv(loc_dir+'/'+nev+'.scat.lonlat.ZY',header=None,sep=' ')
                                df_PDF = pd.DataFrame([PDF_XY[0],PDF_XY[1],PDF_ZY[0]]).T
                                df_PDF['PDF']=PDF
                                year = nev.split('_')[1][:4]
                                month = nev.split('_')[1][5:7]
                                Path(save_folder+"/evs_quakeml/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
                                filename=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+nev+'.qml'
                                if os.path.isfile(filename):
                                    oldev = read_events(filename)
                                    olderror=oldev[0].origins[0].origin_uncertainty.max_horizontal_uncertainty
                                    newerror=evcat.origins[0].origin_uncertainty.max_horizontal_uncertainty

                                    print(olderror,newerror)
                                    if newerror<=olderror*1.5:
                                        evcat.write(filename,format='QUAKEML')
                                        Path(save_folder+"/evs_scat/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
                                        df_PDF.to_csv(save_folder+'/evs_scat/'+year+'/'+month+'/'+nev+'.scat')
                                        loc=True
                                    else:
                                        loc=True
                                else:
                                    evcat.write(filename,format='QUAKEML')
                                    Path(save_folder+"/evs_scat/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
                                    df_PDF.to_csv(save_folder+'/evs_scat/'+year+'/'+month+'/'+nev+'.scat')
                                    loc=True
                except ValueError as e:
                    if "time_weight" in str(e):
                        print(f"⏭ Evento {nev} saltado: Arrival.time_weight contiene 'nan'")
                        loc=False
                        continue  # pasa al siguiente evento en el for
                    else:
                        loc=False
                        raise  # otros errores los muestra normalmente
        else:
            loc=False

                
                
                
                
                
                
                

        if loc==True:

            mls,ml_contribs=[],[]
            ml_prom=[]

            year=nev.split('_')[1][:4]
            month=nev.split('_')[1][5:7]
            fpath_qml=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+nev+'.qml'
            evqml = read_events(fpath_qml)
            sp_por_estacion, sp_promedio = _sp_por_estacion(evqml)
            for ar in evqml[0].origins[0].arrivals:
                for pi in evqml[0].picks:
                    if pi.resource_id == ar.pick_id:
                        if os.path.isfile('invs/'+pi.waveform_id.station_code[1:]+'.xml'):
                            if ar.phase=='P':
                                inv = read_inventory('invs/'+pi.waveform_id.station_code[1:]+'.xml')
                                #staplots.append([pi.waveform_id.station_code,
                                #                 ar.distance,pi.time,pi.phase_hint])
                                dist_deg = ar.distance #DISTANCIA
                                dist_km=degrees2kilometers(dist_deg)
                                prof_km = evqml[0].origins[0].depth/1000
                                #FALTA SUMA LA PROFUINDIDAD, AR.DISTANCE ES DISTANCIA EPICENTRAL
                                #st = read('mseed/'+pi.waveform_id.station_code+'.mseed')
                                fpath_waves = save_folder+'/evs_waves/'+year+'/'+month+'/'+nev+'_waves.mseed'
                                if not os.path.isfile(fpath_waves):
                                    # eliminar_waves_antiguos() poda el waveform crudo de eventos
                                    # viejos pero deja el .pkl/.qml para siempre (ver lib/utils.py) --
                                    # es un estado esperado al reprocesar rangos amplios/antiguos, no
                                    # un error: sin waveform no se puede estimar ML para este arribo.
                                    continue
                                st = read(fpath_waves)  # ML: ver ml_estacion_desde_ondas
                                sp_sta = sp_por_estacion.get(pi.waveform_id.station_code, sp_promedio)
                                ml = ml_estacion_desde_ondas(st, inv, pi.waveform_id.station_code, pi.time,
                                                             sp_sta, dist_km, ml_cfg['escala'])
                                if ml is not None:
                                    ml_sta = StationMagnitude(mag=ml,origin_id=evqml[0].origins[0].resource_id,
                                                                waveform_id=WaveformStreamID(station_code=pi.waveform_id.station_code),
                                                                station_magnitude_type='ML')
                                    mls.append(ml_sta)
                                    ml_contrib = StationMagnitudeContribution(station_magnitude_id=ml_sta.resource_id)
                                    ml_contribs.append(ml_contrib)
                                    ml_prom.append(ml)
                    evqml[0].station_magnitudes = mls
            # ML del evento segun la regla configurada; las estaciones que la
            # regla descarta quedan con peso 0 en el QuakeML (trazabilidad).
            mlrep, usadas = ml_evento(ml_prom, ml_cfg['regla'], ml_cfg['param'], ml_cfg['min_estaciones'])
            for contrib, usada in zip(ml_contribs, usadas):
                contrib.weight = 1.0 if usada else 0.0
            if mlrep is not None and mlrep>-1:
                evqml[0].magnitudes = [Magnitude(station_magnitude_contributions=ml_contribs,mag=mlrep)]
                year = nev.split('_')[1][:4]
                month = nev.split('_')[1][5:7]
                filename=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+nev+'.qml'
                evqml[0].write(filename,format='QUAKEML')
                #if os.path.isfile(filename):
                #    oldev = read_events(filename)
                #    olderror=oldev[0].origins[0].quality.standard_error
                #    newerror=evqml[0].origins[0].quality.standard_error
                #    if newerror<=olderror:
                #        evqml[0].write(filename,format='QUAKEML')





def loc2(ini,fin,volcano,minStaLoc,VpVs,step,ml_cfg=None):
    ml_cfg = ml_cfg or ML_CONFIG_DEFECTO
 #%% 2nd Loc -> now with S phases
    save_folder = volcano_dir(volcano, 'evs')
    evs = get_eventos(ini,fin,volcano)
    obs_dir = volcano_dir(volcano, 'obs')
    loc_dir = volcano_dir(volcano, 'loc')
    gmt_dir = volcano_dir(volcano, 'gmt')
    for nev in evs[1]:
        loc=False
        clear_folder(obs_dir)
        clear_folder(loc_dir)
        clear_folder(gmt_dir)
        year=nev.split('_')[1][:4]
        month=nev.split('_')[1][5:7]
        fpath_qml=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+nev+'.qml'
        picks_ev = pd.read_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+nev+'.pkl')
        n_fases = len(picks_ev) + picks_ev.tiempoS.notna().sum()
        if picks_ev.tiempoS.notna().any() and n_fases >= minStaLoc:
            print('Localizable '+step)
            create_obs_input(nev,volcano)
            outdir_NLLoc_input = create_nll_input(volcano,nev,VpVs)
            subprocess.run(['NLLoc',os.getcwd()+'/'+outdir_NLLoc_input], timeout=NLL_TIMEOUT_SECS)
            #LocSum
            subprocess.run(['LocSum',loc_dir+'/'+nev+'.sum.grid0.loc','1',loc_dir+'/'+nev,loc_dir+'/'+nev+'.*.*.grid0.loc'], timeout=NLL_TIMEOUT_SECS)
            #Grid2GMT
            subprocess.run(['Grid2GMT',os.getcwd()+'/'+volcano_file(volcano, 'inputs', '1_Vel2Grid_input_'+volcano),loc_dir+'/'+nev,gmt_dir+'/','L','S'], timeout=NLL_TIMEOUT_SECS)
            if os.path.isfile(loc_dir+'/last.hyp'):

                try:
                    evcat = read_events(loc_dir+"/last.hyp")[0]

                    if (evcat.origins[0].quality.used_station_count>=minStaLoc):
                        filename=loc_dir+'/'+nev+'.hyp'
                        with open(filename) as file:
                            lines = file.readlines()
                            lines = [line.rstrip() for line in lines]
                            if len(lines)>0:
                                scatter=[]
                                go=False
                                for line in lines:
                                    if line[0:7]=='SCATTER':
                                        go=True
                                    if go==True:
                                        scatter.append(line)
                                scatter2=scatter[1:-3]

                                PDF=[]

                                for line in scatter2:
                                    PDF.append(float(line.split()[3]))

                                #PDF_VALS = np.array(PDF)
                                PDF_XY = pd.read_csv(loc_dir+'/'+nev+'.scat.lonlat.XY',header=None,sep=' ')
                                PDF_ZY = pd.read_csv(loc_dir+'/'+nev+'.scat.lonlat.ZY',header=None,sep=' ')
                                df_PDF = pd.DataFrame([PDF_XY[0],PDF_XY[1],PDF_ZY[0]]).T
                                df_PDF['PDF']=PDF
                                year = nev.split('_')[1][:4]
                                month = nev.split('_')[1][5:7]
                                Path(save_folder+"/evs_quakeml/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
                                filename=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+nev+'.qml'                
                                if os.path.isfile(filename): #si tiene nueva localizacion
                                    loc=True
                                    if step=='proximal': #si es la localizacion proximal
                                        oldev = read_events(filename)
                                        old_nfases = oldev[0].origins[0].quality.used_phase_count
                                        new_nfases = evcat.origins[0].quality.used_phase_count
                                        if new_nfases>old_nfases: #si enl anueva localizacion hay mas fases usadsa
                                            evcat.write(filename,format='QUAKEML')
                                            Path(save_folder+"/evs_scat/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
                                            df_PDF.to_csv(save_folder+'/evs_scat/'+year+'/'+month+'/'+nev+'.scat')
                                            print('Guardada nueva localizacion de forma local, con fases proximales adicionales')
                                    elif step=='extended':
                                        oldev = read_events(filename)
                                        olderror=oldev[0].origins[0].origin_uncertainty.max_horizontal_uncertainty  
                                        newerror=evcat.origins[0].origin_uncertainty.max_horizontal_uncertainty    
                                        if newerror<=olderror*1.5:
                                            evcat.write(filename,format='QUAKEML')
                                            Path(save_folder+"/evs_scat/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
                                            df_PDF.to_csv(save_folder+'/evs_scat/'+year+'/'+month+'/'+nev+'.scat')
                                            loc=True
                                           
                                else: #si no estaba localizado antes
                                    evcat.write(filename,format='QUAKEML')
                                    Path(save_folder+"/evs_scat/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
                                    df_PDF.to_csv(save_folder+'/evs_scat/'+year+'/'+month+'/'+nev+'.scat')
                                    loc=True
                except ValueError as e:
                    if "time_weight" in str(e):
                        print(f"⏭ Evento {nev} saltado: Arrival.time_weight contiene 'nan'")
                        loc=False
                        continue  # pasa al siguiente evento en el for
                    else:
                        loc=False
                        raise  # otros errores los muestra normalmente
                                
            else:
                loc=False
        if loc==True:

            mls,ml_contribs=[],[]
            ml_prom=[]

            year=nev.split('_')[1][:4]
            month=nev.split('_')[1][5:7]
            fpath_qml=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+nev+'.qml'
            evqml = read_events(fpath_qml)
            sp_por_estacion, sp_promedio = _sp_por_estacion(evqml)
            for ar in evqml[0].origins[0].arrivals:
                for pi in evqml[0].picks:
                    if pi.resource_id == ar.pick_id:
                        if os.path.isfile('invs/'+pi.waveform_id.station_code[1:]+'.xml'):
                            if ar.phase=='P':
                                inv = read_inventory('invs/'+pi.waveform_id.station_code[1:]+'.xml')
                                #staplots.append([pi.waveform_id.station_code,
                                #                 ar.distance,pi.time,pi.phase_hint])
                                dist_deg = ar.distance #DISTANCIA
                                dist_km=degrees2kilometers(dist_deg)
                                prof_km = evqml[0].origins[0].depth/1000
                                #FALTA SUMA LA PROFUINDIDAD, AR.DISTANCE ES DISTANCIA EPICENTRAL
                                fpath_waves = save_folder+'/evs_waves/'+year+'/'+month+'/'+nev+'_waves.mseed'
                                if not os.path.isfile(fpath_waves):
                                    # ver comentario equivalente en loc1(): estado esperado al
                                    # reprocesar eventos viejos cuyo waveform crudo ya fue podado.
                                    continue
                                st = read(fpath_waves)  # ML: ver ml_estacion_desde_ondas
                                sp_sta = sp_por_estacion.get(pi.waveform_id.station_code, sp_promedio)
                                ml = ml_estacion_desde_ondas(st, inv, pi.waveform_id.station_code, pi.time,
                                                             sp_sta, dist_km, ml_cfg['escala'])
                                if ml is not None:
                                    ml_sta = StationMagnitude(mag=ml,origin_id=evqml[0].origins[0].resource_id,
                                                                waveform_id=WaveformStreamID(station_code=pi.waveform_id.station_code),
                                                                station_magnitude_type='ML')
                                    mls.append(ml_sta)
                                    ml_contrib = StationMagnitudeContribution(station_magnitude_id=ml_sta.resource_id)
                                    ml_contribs.append(ml_contrib)
                                    ml_prom.append(ml)
                    evqml[0].station_magnitudes = mls
            # ML del evento segun la regla configurada; las estaciones que la
            # regla descarta quedan con peso 0 en el QuakeML (trazabilidad).
            mlrep, usadas = ml_evento(ml_prom, ml_cfg['regla'], ml_cfg['param'], ml_cfg['min_estaciones'])
            for contrib, usada in zip(ml_contribs, usadas):
                contrib.weight = 1.0 if usada else 0.0
            if mlrep is not None and mlrep>-1:
                evqml[0].magnitudes = [Magnitude(station_magnitude_contributions=ml_contribs,mag=mlrep)]
                year = nev.split('_')[1][:4]
                month = nev.split('_')[1][5:7]
                filename=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+nev+'.qml'
                if os.path.isfile(filename):
                    oldev = read_events(filename)
                    #olderror=oldev[0].origins[0].quality.standard_error
                    #newerror=evqml[0].origins[0].quality.standard_error
                    olderror=oldev[0].origins[0].origin_uncertainty.max_horizontal_uncertainty
                    newerror=evqml[0].origins[0].origin_uncertainty.max_horizontal_uncertainty
                    if newerror<=olderror*1.5:
                        evqml[0].write(filename,format='QUAKEML')
                        print(evqml[0])