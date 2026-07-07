#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May  8 15:12:13 2025
@author: sistemas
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



def loc1(ini,fin,volcano,minPLoc1,VpVs,minStaLoc):
    #from obspy import read_events
    save_folder='evs/autoVT_'+volcano
    evs = get_eventos(ini,fin,volcano)
    picks=pd.read_csv('resultados/4_clusterP.csv')
    print('Localizar solo con P')
    for nev in evs[1]:
        loc=False
        os.makedirs('./obs',exist_ok=True)
        clear_folder('./obs')
        os.makedirs('./loc',exist_ok=True)
        clear_folder('./loc')
        os.makedirs('./gmt',exist_ok=True)
        clear_folder('./gmt')
        picks_ev = picks[picks.ev_name==nev]
        if len(picks_ev)>=minPLoc1: #si hay eventos con mas de "minPLoc1 P en red proximal (clasificados)
            create_obs_input(nev,volcano)   
            ##create NLL input
            
            outdir_NLLoc_input = create_nll_input(volcano,nev,VpVs)
            subprocess.run(['NLLoc',os.getcwd()+outdir_NLLoc_input[1:]])            
            #LocSum
            subprocess.run(['LocSum','./loc/'+nev+'.sum.grid0.loc','1','./loc/'+nev,'./loc/'+nev+'.*.*.grid0.loc'])
            #Grid2GMT
            subprocess.run(['Grid2GMT',os.getcwd()+'/inputs/1_Vel2Grid_input_'+volcano,'./loc/'+nev,'./gmt/','L','S'])
            
            if os.path.isfile('loc/last.hyp'):
                try:
                    evcat = read_events("loc/last.hyp")[0]
                    if (evcat.origins[0].quality.used_station_count>=minStaLoc):
                        filename='loc/'+nev+'.hyp'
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
                                PDF_XY = pd.read_csv('loc/'+nev+'.scat.lonlat.XY',header=None,sep=' ')
                                PDF_ZY = pd.read_csv('loc/'+nev+'.scat.lonlat.ZY',header=None,sep=' ')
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
                                st = read(save_folder+'/evs_waves/'+year+'/'+month+'/'+nev+'_waves.mseed')
                                st = st.select(station='S'+pi.waveform_id.station_code[1:])
                                if (len(st.select(component='N'))>0) & (len(st.select(component='E'))>0):
                                    sta_elev_km = inv[0][0][0].elevation/1000
                                    dist_prof_km = sta_elev_km+prof_km
                                    #dist_hipo = np.sqrt(dist_km**2+dist_prof_km**2)
                                    #amp en cuentas para ml
                                    ampZ_ctas = st.select(component='Z').merge(fill_value=0)[0].data
                                    ampN_ctas = st.select(component='N').merge(fill_value=0)[0].data
                                    ampE_ctas = st.select(component='E').merge(fill_value=0)[0].data
                                    ampZ_ctas = abs(ampZ_ctas.min())+ampZ_ctas.max()
                                    ampN_ctas = abs(ampN_ctas.min())+ampN_ctas.max()
                                    ampE_ctas = abs(ampE_ctas.min())+ampE_ctas.max()
                                    freqdom = get_freqdom(st) #FRECUENCIA DOMINANTE
                                    if freqdom>0:
                                        if dist_km>0:
                                            resp_N = inv.select(station=pi.waveform_id.station_code[1:]+'N')[0][0][0].response
                                            maxwa_N = estimate_wood_anderson_amplitude_using_response(resp_N,ampN_ctas,1/freqdom)
                                            resp_E = inv.select(station=pi.waveform_id.station_code[1:]+'E')[0][0][0].response
                                            maxwa_E = estimate_wood_anderson_amplitude_using_response(resp_E,ampE_ctas,1/freqdom)
                                            mld=[0,10,15,20,25,30,35,40,45,50,55,65,75,80,90,100,115,135,155,175,195,210,235,255,275,295,315,335,
                                            355,385,410,445,485,530,575,600,700,800,900,1000]
                                            loga=[1.4,1.5,1.6,1.7,1.9,2.1,2.3,2.4,2.5,2.6,2.7,2.8,2.8,2.9,3.0,3.0,3.1,3.2,3.3,3.4,3.5,3.6,
                                            3.7,3.8,3.9,4.0,4.1,4.2,4.3,4.4,4.5,4.6,4.7,4.8,4.9,5.1,5.2,5.4,5.5,5.7] 
                                            interp = interpolate.interp1d(mld,loga,'slinear')
                                            interp = interp(np.arange(0,1000,1))
                                            wamax=max(maxwa_N,maxwa_E)	
                                            print(wamax,dist_km)
                                            mlan=np.log10(wamax)+interp[int(dist_km)]
                                            ml = np.trunc(mlan*10**1)/(10**1)
                                            #ml = estimate_ml_from _waveform(st, inv, dist_km, dist_prof_km, freqdom)
                                            if ml>-10 and ml<10:
                                                ml_sta = StationMagnitude(mag=ml,origin_id=evqml[0].origins[0].resource_id,
                                                                            waveform_id=WaveformStreamID(station_code=pi.waveform_id.station_code),
                                                                            station_magnitude_type='ML')
                                                mls.append(ml_sta)
                                                ml_contrib = StationMagnitudeContribution(station_magnitude_id=ml_sta.resource_id)
                                                ml_contribs.append(ml_contrib)
                                                ml_prom.append(ml)
                    evqml[0].station_magnitudes = mls
            mlrep=np.round(np.mean(ml_prom),1)
            if mlrep>-1:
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





def loc2(ini,fin,volcano,minStaLoc,VpVs,step):
 #%% 2nd Loc -> now with S phases
    save_folder='evs/autoVT_'+volcano
    evs = get_eventos(ini,fin,volcano)
    for nev in evs[1]:
        loc=False
        os.makedirs('./obs',exist_ok=True)
        clear_folder('./obs')
        os.makedirs('./loc',exist_ok=True)
        clear_folder('./loc')
        os.makedirs('./gmt',exist_ok=True)
        clear_folder('./gmt')
        year=nev.split('_')[1][:4]
        month=nev.split('_')[1][5:7]
        fpath_qml=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+nev+'.qml'
        picks_ev = pd.read_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+nev+'.pkl')
        n_fases = len(picks_ev) + picks_ev.tiempoS.notna().sum()
        if picks_ev.tiempoS.notna().any() and n_fases >= minStaLoc:
            print('Localizable '+step)
            create_obs_input(nev,volcano)   
            outdir_NLLoc_input = create_nll_input(volcano,nev,VpVs)
            subprocess.run(['NLLoc',os.getcwd()+outdir_NLLoc_input[1:]])            
            #LocSum
            subprocess.run(['LocSum','./loc/'+nev+'.sum.grid0.loc','1','./loc/'+nev,'./loc/'+nev+'.*.*.grid0.loc'])
            #Grid2GMT
            subprocess.run(['Grid2GMT',os.getcwd()+'/inputs/1_Vel2Grid_input_'+volcano,'./loc/'+nev,'./gmt/','L','S'])            
            if os.path.isfile('loc/last.hyp'):

                try:
                    evcat = read_events("loc/last.hyp")[0]

                    if (evcat.origins[0].quality.used_station_count>=minStaLoc):
                        filename='loc/'+nev+'.hyp'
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
                                PDF_XY = pd.read_csv('loc/'+nev+'.scat.lonlat.XY',header=None,sep=' ')
                                PDF_ZY = pd.read_csv('loc/'+nev+'.scat.lonlat.ZY',header=None,sep=' ')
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
                                st = read(save_folder+'/evs_waves/'+year+'/'+month+'/'+nev+'_waves.mseed')
                                st = st.select(station='S'+pi.waveform_id.station_code[1:])
                                if (len(st.select(component='N'))>0) & (len(st.select(component='E'))>0):
                                    sta_elev_km = inv[0][0][0].elevation/1000
                                    dist_prof_km = sta_elev_km+prof_km
                                    #dist_hipo = np.sqrt(dist_km**2+dist_prof_km**2)
                                    #amp en cuentas para ml
                                    ampZ_ctas = st.select(component='Z').merge(fill_value=0)[0].data
                                    ampN_ctas = st.select(component='N').merge(fill_value=0)[0].data
                                    ampE_ctas = st.select(component='E').merge(fill_value=0)[0].data
                                    ampZ_ctas = abs(ampZ_ctas.min())+ampZ_ctas.max()
                                    ampN_ctas = abs(ampN_ctas.min())+ampN_ctas.max()
                                    ampE_ctas = abs(ampE_ctas.min())+ampE_ctas.max()
                                    freqdom = get_freqdom(st) #FRECUENCIA DOMINANTE
                                    if freqdom>0:
                                        if dist_km>0:
                                            resp_N = inv.select(station=pi.waveform_id.station_code[1:]+'N')[0][0][0].response
                                            maxwa_N = estimate_wood_anderson_amplitude_using_response(resp_N,ampN_ctas,1/freqdom)
                                            resp_E = inv.select(station=pi.waveform_id.station_code[1:]+'E')[0][0][0].response
                                            maxwa_E = estimate_wood_anderson_amplitude_using_response(resp_E,ampE_ctas,1/freqdom)
                                            mld=[0,10,15,20,25,30,35,40,45,50,55,65,75,80,90,100,115,135,155,175,195,210,235,255,275,295,315,335,
                                            355,385,410,445,485,530,575,600,700,800,900,1000]
                                            loga=[1.4,1.5,1.6,1.7,1.9,2.1,2.3,2.4,2.5,2.6,2.7,2.8,2.8,2.9,3.0,3.0,3.1,3.2,3.3,3.4,3.5,3.6,
                                            3.7,3.8,3.9,4.0,4.1,4.2,4.3,4.4,4.5,4.6,4.7,4.8,4.9,5.1,5.2,5.4,5.5,5.7] 
                                            interp = interpolate.interp1d(mld,loga,'slinear')
                                            interp = interp(np.arange(0,1000,1))
                                            wamax=max(maxwa_N,maxwa_E)	
                                            print(wamax,dist_km)
                                            mlan=np.log10(wamax)+interp[int(dist_km)]
                                            ml = np.trunc(mlan*10**1)/(10**1)
                                            #ml = estimate_ml_from _waveform(st, inv, dist_km, dist_prof_km, freqdom)
                                            if ml>-10 and ml<10:
                                                ml_sta = StationMagnitude(mag=ml,origin_id=evqml[0].origins[0].resource_id,
                                                                            waveform_id=WaveformStreamID(station_code=pi.waveform_id.station_code),
                                                                            station_magnitude_type='ML')
                                                mls.append(ml_sta)
                                                ml_contrib = StationMagnitudeContribution(station_magnitude_id=ml_sta.resource_id)
                                                ml_contribs.append(ml_contrib)
                                                ml_prom.append(ml)
                    evqml[0].station_magnitudes = mls
            mlrep=np.round(np.mean(ml_prom),1)
            if mlrep>-1:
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