#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed May  7 12:24:35 2025

@author: Sergio Morales Méndez
"""
from functools import partial
import pandas as pd
import os
from lib.utils import get_ev_clusters
from lib.utils import get_eventos
from lib.utils import get_freqdom
from obspy.core import read
from obspy.core.event import read_events
import numpy as np
from obspy.core.inventory.inventory import read_inventory
from obspy import UTCDateTime
from obspy.geodetics.base import locations2degrees
from obspy.geodetics import degrees2kilometers
from datetime import datetime,timedelta
from lib.utils import match_order
from lib.paths import volcano_dir, volcano_file

def association1(estaDf,clusterSecs,minPev,volRef):
    #%% First Association -> Se realiza la asociacion de las fases P para red proximal
    #if volRef=='Villarrica':
    #    estaDf = estaDf[estaDf.nombresitio!='CVV']
    picks_path = volcano_file(volRef, 'results', 'picks.csv')
    if os.path.isfile(picks_path):
        picks_df = pd.read_csv(picks_path)
        picks_df = picks_df[picks_df.phase_index>1000]
        # clusterizar todas las P
        picks_P = picks_df[picks_df.phase_type=='P']
        #picks_P = picks_P[picks_P.phase_score>=0.5]
        picks_P['sta']=picks_P['file_name'].str[:4]
        
        picks_P = picks_P[picks_P.sta.isin(estaDf.cod)]
        if len(picks_P)>0:
            evs_label = get_ev_clusters(picks_P,clusterSecs*1000)
            picks_P['ev']=evs_label
        df_3a = []
        if len(picks_P) >0:
            for ev in picks_P.ev.unique():
                dfev = picks_P[picks_P.ev==ev]
                dfev = dfev.sort_values('phase_score', ascending=False).drop_duplicates('station_id').sort_index()
                dfev['ev_name']=dfev.sort_values(by='phase_time',ascending=True).head(1).phase_time.astype(str).values[0]    
                
                if len(dfev)>=minPev:
                    df_3a.append(dfev)
            if len(df_3a)>0:
                df_3a = pd.concat(df_3a)
                df_3a['ev_name']=volRef+'_'+df_3a['ev_name'].str.replace(':','-',regex=False)
                df_3a.to_csv(volcano_file(volRef, 'resultados', '4_clusterP.csv'))
                detect=True
            else:
                detect=False
        else:
            detect=False
    else:
        detect=False
    return detect



def searchExtended(ini,fin,volcano,estaDfDist,minPLoc1,Vp,VpVs,VsError,freqMinAmp,freqMaxAmp,estaDfProx,maxtimeExtendedP,blacklist_amp,proximal_stations):
    voldfs = pd.read_json('static/volcanes.json')
    voldf = voldfs[voldfs.nombre_db==volcano].iloc[0]
    
    save_folder = volcano_dir(volcano, 'evs')
    picks=pd.read_csv(volcano_file(volcano, 'results', 'picks.csv'))
    evs = get_eventos(ini,fin,volcano)
    picks['sta']=picks.file_name.str[:4]
    picks = picks[picks.sta.isin(estaDfDist.cod)]

    # La traza distal de la ventana completa es la misma para todos los eventos:
    # leerla y quitarle la respuesta una vez por estacion, no una vez por evento
    # (con enjambres y trazas con cortes eran minutos por bloque).
    cache = {}
    def distal(sta, sin_tendencia):
        if (sta, sin_tendencia) not in cache:
            st = read(volcano_file(volcano, 'mseed', sta+'.mseed'))
            if sin_tendencia:
                st = st.detrend()
            z = st.copy().select(station=sta, component='Z')
            freqdom = get_freqdom(z)  # filtra z en el lugar (pasa altos 0.3 Hz)
            try:
                for tr in z:
                    tr.stats.station = sta[1:]+'Z'
                z.remove_response(read_inventory('invs/'+sta[1:]+'.xml'))
            except Exception:
                z = None
            cache[(sta, sin_tendencia)] = (st, freqdom, z)
        st, freqdom, z = cache[(sta, sin_tendencia)]
        return st.copy(), freqdom, z

    def amplitud(corregida, t1, t2):
        if corregida is None:
            return np.nan
        try:
            z = corregida.slice(UTCDateTime(t1), UTCDateTime(t2)).copy()
            z.filter(type='bandpass',freqmin=freqMinAmp,freqmax=freqMaxAmp)
            return np.ptp(z.merge()[0].data)*1E6
        except Exception:
            return np.nan

    for i in range(len(evs[0])):
        picks_ev = evs[0][i]
        nev= evs[1][i]
        year=nev.split('_')[1][:4]
        month=nev.split('_')[1][5:7]
        ev = pd.read_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+nev+'.pkl')
        ev['file_name']=ev['sta']+'.mseed'  
        ev = ev.reset_index(drop=True)  
        if len(ev)>1:
            # minima entre las proximales; antes .iloc[0] tomaba la primera de la
            # lista, cuyo orden sale de listdir(). min() ignora las que no tienen
            # amplitud (sin inventario).
            minHF_amp=ev[~ev.sta.isin(blacklist_amp)].ampHF.min()
        else:
        
            minHF_amp = min(ev.ampHF)
        if len(picks_ev)>=minPLoc1:

             fpath_qml=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+nev+'.qml'        

             if os.path.isfile(fpath_qml):
                 
                 evloc = read_events(fpath_qml)
                 torigen = evloc[0].origins[0].time #tiempo origen
                 #rows=[]
                 st=[]
                 for sta in picks.sta.unique(): #para cada estacion que no sea del volcán principal
                    #distancia origen-sta
                    stalat = estaDfDist[estaDfDist.cod==sta].head(1).latitud.iloc[0]
                    stalon = estaDfDist[estaDfDist.cod==sta].head(1).longitud.iloc[0]
                    eqlat = evloc[0].origins[0].latitude
                    eqlon = evloc[0].origins[0].longitude
                    dist = locations2degrees(stalat,stalon,eqlat,eqlon)
                    dist_km=degrees2kilometers(dist)
                    deltaP = dist_km/Vp
                    searchP_ini = torigen.datetime+timedelta(seconds=deltaP*0.5)
                    searchP_fin = torigen.datetime+timedelta(seconds=deltaP*1.5)
                    P_match = picks[(pd.to_datetime(picks.phase_time)>searchP_ini) & (pd.to_datetime(picks.phase_time)<searchP_fin)
                                       & (picks.phase_type=='P')&(picks.sta==sta)].head(1)
                    if len(P_match)>0:
                        
                        P_time = P_match.phase_time.iloc[0]
                        P_score = P_match.phase_score.iloc[0]
                        
                        searchS_ini = torigen.datetime+timedelta(seconds=deltaP*(VpVs-(VsError*VpVs)))
                        searchS_fin = torigen.datetime+timedelta(seconds=deltaP*(VpVs+(VsError*VpVs)))
                        #searchS_ini no puede ser menor que P_time
                        if UTCDateTime(P_time)>searchS_ini:
                            searchS_ini = (UTCDateTime(P_time)+timedelta(seconds=0.1)).datetime
                            
                        S_match = picks[(pd.to_datetime(picks.phase_time)>searchS_ini) & 
                                           (pd.to_datetime(picks.phase_time)<searchS_fin) & 
                                           (picks.phase_type=='S') & (picks.sta==sta)].head(1)
                        if len(S_match)==1:
                            
                            S_time = S_match.phase_time.iloc[0]
                            S_score = S_match.phase_score.iloc[0]
                            
                            sta = P_match.sta.iloc[0]
    
                            st, freqdom, corregida = distal(sta, True)
                            amp_HF = amplitud(corregida, P_time, searchS_fin)
                            
                        else:
                            
                            S_time = np.nan
                            S_score = np.nan
                            
                            sta = P_match.sta.iloc[0]
    
                            st, freqdom, corregida = distal(sta, False)
                            amp_HF = amplitud(corregida, P_time, searchS_fin)
                            
                        if amp_HF < minHF_amp and sta not in ev['sta'].values:
                            row = [sta,P_time,S_time,P_score,S_score,np.nan,np.nan,
                                   deltaP,searchS_ini,searchS_fin,np.nan,np.nan,amp_HF,freqdom,sta+'.mseed']
                            ev.loc[len(ev)]=row
                    else:
                        st=[]
                 ev.to_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+nev+'.pkl')
                 fpath_waves=save_folder+'/evs_waves/'+year+'/'+month+'/'+nev+'_waves.mseed'
                 stream = read(fpath_waves)
                
                 if len(st)>0:
                    for tr in st:
                        stream.append(tr)
                    stream.write(save_folder+'/evs_waves/'+year+'/'+month+'/'+nev+'_waves.mseed')
             else:
                 if len(ev)<=2: #Si se vio en 1 sola estacion de la red proximal (se asume si está en 2, se localizó)

                    if len(ev)==2:
                        match_func = partial(match_order, ref_list=proximal_stations)
                        ev['orden'] = ev.iloc[:, 0].apply(match_func)
                        ev = ev.sort_values('orden').drop(columns='orden').reset_index(drop=True)

                    picks_p = picks[picks['phase_type']=='P']
                    picks_s = picks[picks['phase_type']=='S']

                    # Estimar T_origen desde S-P en estacion proximal
                    t_origin_est = None
                    proximal_row = ev.iloc[0]
                    if 'tiempoS' in ev.columns and not pd.isna(proximal_row.get('tiempoS', np.nan)):
                        t_sp = (pd.to_datetime(proximal_row.tiempoS) - pd.to_datetime(proximal_row.tiempoP)).total_seconds()
                        if t_sp > 0:
                            d_prox_km = t_sp * Vp / (VpVs - 1)
                            t_origin_est = pd.to_datetime(proximal_row.tiempoP) - timedelta(seconds=d_prox_km / Vp)

                    for sta in picks.sta.unique():
                        stalat = estaDfDist[estaDfDist.cod==sta].head(1).latitud.iloc[0]
                        stalon = estaDfDist[estaDfDist.cod==sta].head(1).longitud.iloc[0]

                        if t_origin_est is not None:
                            # Timing basado en S-P: usa coordenadas del volcan como epicentro aproximado
                            dist_km = degrees2kilometers(locations2degrees(stalat, stalon, voldf.latitud, voldf.longitud))
                            deltaP = dist_km / Vp
                            searchP_ini = t_origin_est + timedelta(seconds=deltaP * 0.5)
                            searchP_fin = t_origin_est + timedelta(seconds=deltaP * 1.5)
                        else:
                            # Fallback: ventana cruda desde P proximal
                            ref_time = pd.to_datetime(ev.tiempoP.iloc[0])
                            deltaP = np.nan
                            searchP_ini = ref_time
                            searchP_fin = ref_time + timedelta(seconds=maxtimeExtendedP)

                        picks_p_sta = picks_p[picks_p.sta==sta]
                        p_sta_ext = picks_p_sta[
                            (pd.to_datetime(picks_p_sta.phase_time) >= searchP_ini) &
                            (pd.to_datetime(picks_p_sta.phase_time) <= searchP_fin)
                        ].head(1)

                        if len(p_sta_ext)==1:
                            P_time = p_sta_ext.phase_time.iloc[0]
                            P_score = p_sta_ext.phase_score.iloc[0]
                            picks_s_sta = picks_s[picks_s.sta==sta]
                            s_sta_ext = picks_s_sta[pd.to_datetime(picks_s_sta.phase_time)>pd.to_datetime(P_time)].head(1)

                            if len(s_sta_ext)==1:
                                S_time = s_sta_ext.phase_time.iloc[0]
                                S_score = s_sta_ext.phase_score.iloc[0]
                                if (pd.to_datetime(S_time)-pd.to_datetime(P_time)).total_seconds()>10:
                                    S_time = np.nan
                                    S_score = np.nan
                            else:
                                S_time = np.nan
                                S_score = np.nan

                            st = read(volcano_file(volcano, 'mseed', sta+'.mseed'))
                            st = st.detrend()
                            fpath_waves = save_folder+'/evs_waves/'+year+'/'+month+'/'+nev+'_waves.mseed'
                            stream = read(fpath_waves)
                            for tr in st:
                                stream.append(tr)
                            stream.write(fpath_waves)

                            st2 = st.copy()
                            sta_stream = st2.select(station=sta, component='Z')
                            freqdom = get_freqdom(sta_stream)
                            sta_stream = sta_stream.merge()
                            sta_stream = sta_stream[0]
                            sta_stream.stats.station = sta[1:]+'Z'
                            try:
                                end_t = S_time if not pd.isna(S_time) else pd.to_datetime(P_time)+timedelta(seconds=10)
                                sta_inv = read_inventory('invs/'+sta[1:]+'.xml')
                                sta_stream.remove_response(sta_inv)
                                sta_trim = sta_stream.trim(starttime=UTCDateTime(P_time), endtime=UTCDateTime(end_t))
                                sta_trim.filter(type='bandpass', freqmin=freqMinAmp, freqmax=freqMaxAmp)
                                amp_HF = np.ptp(sta_trim.data)*1E6
                            except Exception:
                                amp_HF = np.nan

                            # Agregar si minHF_amp es indeterminado o amplitud esta dentro del rango esperado
                            amp_ok = np.isnan(minHF_amp) or (not np.isnan(amp_HF) and amp_HF < minHF_amp)
                            if amp_ok and sta not in ev['sta'].values:
                                row = [sta, P_time, S_time, P_score, S_score, np.nan, np.nan,
                                       deltaP, np.nan, np.nan, np.nan, np.nan, amp_HF, freqdom, sta+'.mseed']
                                ev.loc[len(ev)] = row

                    ev.to_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+nev+'.pkl')

        else:
            # len(picks_ev) < minPLoc1: evento visto en 1 sola estacion proximal.
            # Buscar P y S en distales usando S-P de la proximal para estimar T_origen.
            if len(ev) <= 2:
                if len(ev) == 2:
                    match_func = partial(match_order, ref_list=proximal_stations)
                    ev['orden'] = ev.iloc[:, 0].apply(match_func)
                    ev = ev.sort_values('orden').drop(columns='orden').reset_index(drop=True)

                picks_p = picks[picks['phase_type']=='P']
                picks_s = picks[picks['phase_type']=='S']

                t_origin_est = None
                proximal_row = ev.iloc[0]
                if 'tiempoS' in ev.columns and not pd.isna(proximal_row.get('tiempoS', np.nan)):
                    t_sp = (pd.to_datetime(proximal_row.tiempoS) - pd.to_datetime(proximal_row.tiempoP)).total_seconds()
                    if 0 < t_sp < 60:  # S-P razonable para VT local (rechaza falsos picks lejanos)
                        d_prox_km = t_sp * Vp / (VpVs - 1)
                        t_origin_est = pd.to_datetime(proximal_row.tiempoP) - timedelta(seconds=d_prox_km / Vp)

                for sta in picks.sta.unique():
                    stalat = estaDfDist[estaDfDist.cod==sta].head(1).latitud.iloc[0]
                    stalon = estaDfDist[estaDfDist.cod==sta].head(1).longitud.iloc[0]

                    if t_origin_est is not None:
                        dist_km = degrees2kilometers(locations2degrees(stalat, stalon, voldf.latitud, voldf.longitud))
                        deltaP = dist_km / Vp
                        searchP_ini = t_origin_est + timedelta(seconds=deltaP * 0.5)
                        searchP_fin = t_origin_est + timedelta(seconds=deltaP * 1.5)
                    else:
                        ref_time = pd.to_datetime(ev.tiempoP.iloc[0])
                        deltaP = np.nan
                        searchP_ini = ref_time
                        searchP_fin = ref_time + timedelta(seconds=maxtimeExtendedP)

                    picks_p_sta = picks_p[picks_p.sta==sta]
                    p_sta_ext = picks_p_sta[
                        (pd.to_datetime(picks_p_sta.phase_time) >= searchP_ini) &
                        (pd.to_datetime(picks_p_sta.phase_time) <= searchP_fin)
                    ].head(1)

                    if len(p_sta_ext) == 1:
                        P_time = p_sta_ext.phase_time.iloc[0]
                        P_score = p_sta_ext.phase_score.iloc[0]
                        picks_s_sta = picks_s[picks_s.sta==sta]
                        s_sta_ext = picks_s_sta[pd.to_datetime(picks_s_sta.phase_time) > pd.to_datetime(P_time)].head(1)

                        if len(s_sta_ext) == 1:
                            S_time = s_sta_ext.phase_time.iloc[0]
                            S_score = s_sta_ext.phase_score.iloc[0]
                            if (pd.to_datetime(S_time)-pd.to_datetime(P_time)).total_seconds() > 10:
                                S_time = np.nan
                                S_score = np.nan
                        else:
                            S_time = np.nan
                            S_score = np.nan

                        st = read(volcano_file(volcano, 'mseed', sta+'.mseed'))
                        st = st.detrend()
                        fpath_waves = save_folder+'/evs_waves/'+year+'/'+month+'/'+nev+'_waves.mseed'
                        stream = read(fpath_waves)
                        for tr in st:
                            stream.append(tr)
                        stream.write(fpath_waves)

                        st2 = st.copy()
                        sta_stream = st2.select(station=sta, component='Z')
                        freqdom = get_freqdom(sta_stream)
                        sta_stream = sta_stream.merge()
                        sta_stream = sta_stream[0]
                        sta_stream.stats.station = sta[1:] + 'Z'
                        try:
                            end_t = S_time if not pd.isna(S_time) else pd.to_datetime(P_time) + timedelta(seconds=10)
                            sta_inv = read_inventory('invs/'+sta[1:]+'.xml')
                            sta_stream.remove_response(sta_inv)
                            sta_trim = sta_stream.trim(starttime=UTCDateTime(P_time), endtime=UTCDateTime(end_t))
                            sta_trim.filter(type='bandpass', freqmin=freqMinAmp, freqmax=freqMaxAmp)
                            amp_HF = np.ptp(sta_trim.data) * 1E6
                        except Exception:
                            amp_HF = np.nan

                        amp_ok = np.isnan(minHF_amp) or (not np.isnan(amp_HF) and amp_HF < minHF_amp)
                        if amp_ok and sta not in ev['sta'].values:
                            row = [sta, P_time, S_time, P_score, S_score, np.nan, np.nan,
                                   deltaP, np.nan, np.nan, np.nan, np.nan, amp_HF, freqdom, sta+'.mseed']
                            ev.loc[len(ev)] = row

                ev.to_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+nev+'.pkl')



def searchProximalS(volcano,ini,fin,minPLoc1,VpVs,VsError,freqMinAmp,freqMaxAmp,maxSecAfterP=10):
    # maxSecAfterP: S-P maximo (Volcano.max_sp_secs) al buscar la S sin origen estimado
    
    picks=pd.read_csv(volcano_file(volcano, 'resultados', '4_clusterP.csv'))
    evs = get_eventos(ini,fin,volcano)
    save_folder = volcano_dir(volcano, 'evs')
    picks_df = pd.read_csv(volcano_file(volcano, 'results', 'picks.csv'))
    picks_df_s = picks_df[picks_df.phase_type=='S']
    #all_s=[]
    for nev in evs[1]:
        picks_ev = picks[picks.ev_name==nev]
        if len(picks_ev)>=minPLoc1: #si hay eventos con mas de "minPLoc1 P en red proximal (clasificados)
            evname=picks_ev.ev_name.head(1).values[0]
            year=evname.split('_')[1][:4]
            month=evname.split('_')[1][5:7]
            fpath_qml=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+nev+'.qml'
            
            ev = pd.read_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+nev+'.pkl')
            ev['file_name']=ev['sta']+'.mseed'        
            year=nev.split('_')[1][:4]
            month=nev.split('_')[1][5:7]
            fpath_waves=save_folder+'/evs_waves/'+year+'/'+month+'/'+nev+'_waves.mseed'
            if not os.path.isfile(fpath_waves):
                print(f"⚠️  Sin waves para {nev} (evento detectado sin archivo de forma de onda) -> se salta")
                continue
            stream = read(fpath_waves)
            if os.path.isfile(fpath_qml):
                evloc = read_events(fpath_qml)
                ev['deltaP']=pd.to_datetime(ev.tiempoP)-(evloc[0].origins[0].time).datetime #tiempo de viaje P
                ev = ev[ev.deltaP.dt.total_seconds()>0]
                ev['t1_S'] = ev['deltaP']*(VpVs-(VsError*VpVs))
                ev['t1_S'] = ev['t1_S']+evloc[0].origins[0].time.datetime #tiempo de viaje S minimo
                ev['t2_S'] = ev['deltaP']*(VpVs+(VsError*VpVs)) 
                ev['t2_S']= ev['t2_S']+evloc[0].origins[0].time.datetime #tiempo de viaje S maximo
                
                
                s_list = []
       
                for index,row in ev.iterrows():
                    s_sta = picks_df_s[picks_df_s.file_name.str[:4]==row.sta]
                    s_sta = s_sta[pd.to_datetime(s_sta.phase_time)>row.t1_S]
                    s_sta = s_sta[pd.to_datetime(s_sta.phase_time)<row.t2_S]
                    if len(s_sta)>0:
                        s_sta = s_sta.sort_values(by='phase_time')
                        s_list.append(s_sta.head(1))
                        #all_s.append(s_sta)
                if len(s_list)>0:
                    df_s = pd.concat(s_list)
                    df_s = df_s.set_index(df_s['file_name'].str[:4])
                    # Sin descartar por phase_index: dos estaciones pueden tener la S en la misma muestra.
                    df_s = df_s.sort_values(by='phase_index',ascending=True).set_index('phase_index').drop_duplicates(subset='file_name').set_index('file_name')
                    ev['tiempoS'] = ev['file_name'].map(df_s['phase_time'])
                    ev['S_phase_score'] = ev['file_name'].map(df_s['phase_score']) 
                else:
                    ev['tiempoS'] = np.nan
                    ev['S_phase_score'] = np.nan  
                    ev['deltaP']=np.nan 
                    ev['t1_S'] = np.nan 
                    ev['t2_S'] = np.nan 
            else:
                s_list = []
                print('Buscando S sin localizar, S a continuacion de P')
                for index,row in ev.iterrows():
                    s_sta = picks_df_s[picks_df_s.file_name.str[:4]==row.sta]
                    s_sta = s_sta[s_sta['phase_time']>row.tiempoP]
                    s_sta = s_sta[pd.to_datetime(s_sta['phase_time']) <= pd.to_datetime(row.tiempoP)+ timedelta(seconds=maxSecAfterP)]
                    if not s_sta.empty:
                        closest_s = s_sta.loc[s_sta['phase_time'].idxmin()]
                        s_list.append(closest_s)

                if len(s_list)>0:
                    df_s = pd.DataFrame(s_list)
                    ev['tiempoS'] = ev['file_name'].map(df_s.set_index('file_name')['phase_time'])
                    ev['S_phase_score'] = ev['file_name'].map(df_s.set_index('file_name')['phase_score'])
                    
                    delta = (pd.to_datetime(ev['tiempoS']) - pd.to_datetime(ev['tiempoP'])) / 2
                    ev['t1_S'] = pd.to_datetime(ev['tiempoS'])-delta
                    ev['t2_S'] = pd.to_datetime(ev['tiempoS'])+delta
                    
                    
            amps_HF =[]
            for index, row in ev.iterrows():
                # Verifica si el archivo de inventario existe
                inv_path = f'invs/{row.sta[1:]}.xml'
                if not os.path.isfile(inv_path) or not isinstance(row.t2_S, datetime):
                    amps_HF.append(np.nan)
                    continue
            
                # Filtrar stream por estación y componente
                sta_stream = stream.select(station=row.sta, component='Z')
                if len(sta_stream) == 0:
                    amps_HF.append(np.nan)
                    continue
            
                # Configurar metadata y eliminar respuesta
                sta_stream = sta_stream.merge()
                sta_stream = sta_stream[0]
                sta_stream.stats.station = row.sta[1:] + 'Z'
                try:
                    sta_inv = read_inventory(inv_path)
                    sta_stream.stats.location = sta_inv[0][0][0].location_code
                    sta_stream.remove_response(sta_inv)
                    # Recorte de ventana
                    if pd.isna(row.t2_S) == False:
                        sta_trim = sta_stream.trim(starttime=UTCDateTime(row.tiempoP), endtime=UTCDateTime(row.t2_S))
                        if len(sta_trim) == 0:
                            amps_HF.append(np.nan)
                        else:
                            sta_trim.filter(type='bandpass', freqmin=freqMinAmp, freqmax=freqMaxAmp)
                            amps_HF.append(np.ptp(sta_trim.data) * 1E6)
                    else:
                        amps_HF.append(np.nan)
                except Exception:
                    amps_HF.append(np.nan)



            amps_HF = np.array(amps_HF)  # asegura que sea un array NumPy para indexado booleano

            if 'ampHF' not in ev.columns:
                ev['ampHF'] = amps_HF
            else:
                # Solo actualizar donde el nuevo valor NO es NaN
                mask = ~np.isnan(amps_HF)
                ev.loc[mask, 'ampHF'] = amps_HF[mask]
            print(ev)
            ev.to_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+evname+'.pkl')
        else:  # len(picks_ev) < minPLoc1: pocas fases P, buscar S inmediatamente despues sin P intermedia
            year = nev.split('_')[1][:4]
            month = nev.split('_')[1][5:7]
            ev = pd.read_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+nev+'.pkl')
            ev['file_name'] = ev['sta'] + '.mseed'
            fpath_waves = save_folder+'/evs_waves/'+year+'/'+month+'/'+nev+'_waves.mseed'
            if not os.path.isfile(fpath_waves):
                print(f"⚠️  Sin waves para {nev} (evento detectado sin archivo de forma de onda) -> se salta")
                continue
            stream = read(fpath_waves)

            picks_p_all = picks_df[picks_df.phase_type == 'P']

            s_list = []
            print('Buscando S con pocas P, verificando que no haya P intermedia')
            for index, row in ev.iterrows():
                p_time = pd.to_datetime(row.tiempoP)

                # Limite de busqueda: la siguiente P de cualquier estacion, pero
                # nunca mas de maxSecAfterP -- sin ese tope, con una sola
                # estacion se tomaba la S del evento siguiente (S-P de 30-90 s,
                # que ademas lo clasificaba como RE).
                window_end = p_time + timedelta(seconds=maxSecAfterP)
                next_p = picks_p_all[pd.to_datetime(picks_p_all['phase_time']) > p_time]
                if not next_p.empty:
                    window_end = min(window_end, pd.to_datetime(next_p['phase_time'].min()))

                s_sta = picks_df_s[picks_df_s.file_name.str[:4] == row.sta]
                s_candidates = s_sta[
                    (pd.to_datetime(s_sta['phase_time']) > p_time) &
                    (pd.to_datetime(s_sta['phase_time']) <= window_end)
                ]

                if not s_candidates.empty:
                    closest_s = s_candidates.sort_values('phase_time').iloc[0]
                    s_time = pd.to_datetime(closest_s['phase_time'])

                    inter_p = picks_p_all[
                        (pd.to_datetime(picks_p_all['phase_time']) > p_time) &
                        (pd.to_datetime(picks_p_all['phase_time']) < s_time)
                    ]

                    if inter_p.empty:
                        s_list.append(closest_s)

            if len(s_list) > 0:
                df_s = pd.DataFrame(s_list)
                ev['tiempoS'] = ev['file_name'].map(df_s.set_index('file_name')['phase_time'])
                ev['S_phase_score'] = ev['file_name'].map(df_s.set_index('file_name')['phase_score'])
                delta = (pd.to_datetime(ev['tiempoS']) - pd.to_datetime(ev['tiempoP'])) / 2
                ev['t1_S'] = pd.to_datetime(ev['tiempoS']) - delta
                ev['t2_S'] = pd.to_datetime(ev['tiempoS']) + delta
            else:
                ev['tiempoS'] = np.nan
                ev['t1_S'] = np.nan
                ev['t2_S'] = np.nan

            amps_HF = []
            for index, row in ev.iterrows():
                inv_path = f'invs/{row.sta[1:]}.xml'
                if not os.path.isfile(inv_path) or not isinstance(row.t2_S, datetime):
                    amps_HF.append(np.nan)
                    continue
                sta_stream = stream.select(station=row.sta, component='Z')
                if len(sta_stream) == 0:
                    amps_HF.append(np.nan)
                    continue
                sta_stream = sta_stream.merge()
                sta_stream = sta_stream[0]
                sta_stream.stats.station = row.sta[1:] + 'Z'
                try:
                    sta_inv = read_inventory(inv_path)
                    sta_stream.stats.location = sta_inv[0][0][0].location_code
                    sta_stream.remove_response(sta_inv)
                    if pd.isna(row.t2_S) == False:
                        sta_trim = sta_stream.trim(starttime=UTCDateTime(row.tiempoP), endtime=UTCDateTime(row.t2_S))
                        if len(sta_trim) == 0:
                            amps_HF.append(np.nan)
                        else:
                            sta_trim.filter(type='bandpass', freqmin=freqMinAmp, freqmax=freqMaxAmp)
                            amps_HF.append(np.ptp(sta_trim.data) * 1E6)
                    else:
                        amps_HF.append(np.nan)
                except Exception:
                    amps_HF.append(np.nan)

            amps_HF = np.array(amps_HF)
            if 'ampHF' not in ev.columns:
                ev['ampHF'] = amps_HF
            else:
                mask = ~np.isnan(amps_HF)
                ev.loc[mask, 'ampHF'] = amps_HF[mask]
            print(ev)
            ev.to_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+nev+'.pkl')