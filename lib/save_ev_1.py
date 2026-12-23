#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr 28 09:16:52 2025

@author: Sergio Morales Méndez
"""
import pandas as pd
import os
import numpy as np
from obspy.core import read
from obspy import UTCDateTime
from pathlib import Path
from datetime import timedelta
from obspy.core import Stream
from obspy.signal.trigger import recursive_sta_lta,trigger_onset
from obspy.core.inventory import read_inventory
from lib.utils import get_freqdom
from lib.paths import volcano_dir, volcano_file
from lib.constants import STA_LTA_STA_SECS, STA_LTA_LTA_SECS, STA_LTA_ON, STA_LTA_OFF


def saveEv1(minsta,t_trim_antes,t_trim_desp,post_event_time,volcan,freqMinAmp,freqMaxAmp):
    save_folder = volcano_dir(volcan, 'evs')
    picks=pd.read_csv(volcano_file(volcan, 'resultados', '4_clusterP.csv'))
    for evname in picks.ev_name.unique():
        stas=[]
        df_stas_ev = picks[picks.ev_name==evname]
        if len(df_stas_ev)>=minsta:
            sts=[]
            for index2,row2 in df_stas_ev.iterrows():
                stacod=row2.file_name[:4]
                st = read(volcano_file(volcan, 'mseed', stacod+'.mseed'))
                st.filter(freqmin=freqMinAmp,freqmax=freqMaxAmp,type='bandpass')
                initrim = UTCDateTime(df_stas_ev.phase_time.min()[:-4])-timedelta(seconds=t_trim_antes)
                fintrim = UTCDateTime(df_stas_ev.phase_time.min()[:-4])+timedelta(seconds=t_trim_desp)
                st.trim(initrim,fintrim)
                st = st.merge(fill_value=0)
                if len(st)>0:
                    for i in range(len(st)):
                        sts.append(st[i])
                    #sts.append(st[0])  

                stz = st.select(component='Z')
                if len(stz)>0:
                    freqdom = get_freqdom(stz) #FRECUENCIA DOMINANTE
                    cft = recursive_sta_lta(stz.merge()[0].data,STA_LTA_STA_SECS*100,STA_LTA_LTA_SECS*100)
                    detect_onset = trigger_onset(cft,STA_LTA_ON,STA_LTA_OFF)
                    if len(detect_onset)>0:
                        detect_end=detect_onset[0][1]
                    else:
                        detect_end=0
                    tiempoP = row2.phase_time
                    sta=stacod
                    sample_end = detect_end*3
                    score=row2.phase_score
                    # Tiempo de una muestra = starttime + i*delta, lo mismo que
                    # devolvia times('utcdatetime')[i] pero sin crear un
                    # UTCDateTime por cada muestra de la traza (era ~77 % del
                    # tiempo de saveEv1). El indice -1 (detect_end=0) sigue
                    # siendo la ultima muestra, como al indexar el array.
                    npts = stz[0].stats.npts
                    if sample_end>=npts:
                        sample_end=npts
                        extra = 0
                    else:
                        extra = post_event_time
                    i_end = int(sample_end)-1
                    if i_end < 0:
                        i_end += npts
                    tiempoEnd = (stz[0].stats.starttime + i_end*stz[0].stats.delta
                                 + timedelta(seconds=extra))
                    #agregar amplitud en ums
                    rutainv='invs/'+stacod[1:]+'.xml'
                    amp_HF = np.nan
                    if os.path.isfile(rutainv):
                        try:
                            st_amp = stz.copy()
                            st_amp = st_amp.detrend()
                            st_amp = st_amp[0]
                            inv = read_inventory(rutainv)
                            st_amp.stats.location = inv[0][0][0].location_code
                            st_amp.stats.station = stacod[1:]+'Z'
                            st_amp.remove_response(inv)
                            st_amp.filter(type='bandpass',freqmin=freqMinAmp,freqmax=freqMaxAmp)
                            amp_HF = np.ptp(st_amp.data)*1E6
                        except Exception:
                            pass
                    #
                    dict_sta = {'sta':sta,
                                'tiempoP':tiempoP,
                                'tiempoS':np.nan,
                                'P_phase_score':score,
                                'S_phase_score':np.nan,
                                'P_time_weight':np.nan,
                                'S_time_weight':np.nan,
                                'deltaP':np.nan,
                                't1_S':np.nan,
                                't2_S':np.nan,
                                'tiempoEnd':str(tiempoEnd)[:-4],
                                'sample_end':detect_end,
                                'ampHF':amp_HF,
                                'freqdom':freqdom,
                                'file_name':sta+'.mseed'}
    
                    stas.append(dict_sta)
            
            df_ev = pd.DataFrame(stas) #acá esta definido un df_ev para un evento en particular
        if len(df_ev)>=minsta: #Solo eventos que tienen P 
            df_ev.replace(to_replace='',value=np.nan,inplace=True)
            yearev = evname.split('_')[1][:4]
            monthev = evname.split('_')[1][5:7]        
            Path(save_folder+"/evs_detect/"+yearev+'/'+monthev).mkdir(parents=True, exist_ok=True)
            Path(save_folder+"/evs_waves/"+yearev+'/'+monthev).mkdir(parents=True, exist_ok=True)
            sts = Stream(sts)
            if len(sts)>0:
                if os.path.isfile(save_folder+'/evs_detect/'+yearev+'/'+monthev+'/'+evname+'.pkl'):
                    old=pd.read_pickle(save_folder+'/evs_detect/'+yearev+'/'+monthev+'/'+evname+'.pkl')
                    old = old.drop_duplicates(subset='sta')
                    oldfases=len(old)
                    newfases=len(df_ev)
                    
                    # Un .pkl viejo sin waves (ya podado por eliminar_waves_antiguos)
                    # se reemplaza siempre: get_eventos lo ignora, asi que si no se
                    # pisa el evento re-detectado quedaria invisible.
                    old_sin_waves = not os.path.isfile(save_folder+'/evs_waves/'+yearev+'/'+monthev+'/'+evname+'_waves.mseed')
                    if newfases>=oldfases or old_sin_waves:
                        sts.write(save_folder+"/evs_waves/"+yearev+'/'+monthev+'/'+evname+'_waves.mseed')
                        df_ev.to_pickle(save_folder+"/evs_detect/"+yearev+'/'+monthev+'/'+evname+'.pkl')
                else:
                    sts.write(save_folder+"/evs_waves/"+yearev+'/'+monthev+'/'+evname+'_waves.mseed')
                    df_ev.to_pickle(save_folder+'/evs_detect/'+yearev+'/'+monthev+'/'+evname+'.pkl')  
