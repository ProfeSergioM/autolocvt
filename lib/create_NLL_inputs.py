#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed May  7 15:33:41 2025

@author: sistemas
"""
from dotenv import load_dotenv
import os
import pandas as pd
from numpy import random
import numpy as np
from lib.data_from_json import get_sta_df

def create_generic_statemens(voldf):
    
    com_CONTROL = "CONTROL 3 "+str(random.randint(0,9999999))
    com_TRANS = "TRANS AZIMUTHAL_EQUIDIST WGS-84 "+str(float(voldf.latitud))+' '+str(float(voldf.longitud))+' 0'    
    return com_CONTROL, com_TRANS

def get_stas(stas,estadf):
    staline = []
    stacods =[]
    for sta in stas:
        stacod = sta
        stacods.append(stacod)
        #print(stacod)
        if len(estadf[estadf.cod=='S'+stacod])>0:
            stalat = str(estadf[estadf.cod=='S'+stacod].latitud.head(1).iloc[0])
            stalon = str(estadf[estadf.cod=='S'+stacod].longitud.head(1).iloc[0])
            stahei = str(estadf[estadf.cod=='S'+stacod].altitud.head(1).iloc[0]/1000)
            staline.append('GTSRCE '+'S'+stacod+' LATLON '+stalat+' '+stalon+' 0.0 '+stahei)
    return staline,stacods

#Vel2Grid input
def create_vel2grid(voldf,yNum,zNum,gridSize,VpVs,ro):
    maxZ = float(voldf.altitud/1000)*-1.5
    volcan=voldf.nombre_db
    com_CONTROL,com_TRANS = create_generic_statemens(voldf)
    com_VGOUT   = "VGOUT ./model/layer"
    com_VGTYPE  = "VGTYPE P"
    com_VGGRID  = ("VGGRID 2 "+str(yNum)+' '+str(zNum)+' 0.0 0.0 '+str(maxZ)+' ' 
               +str(gridSize)+' '+str(gridSize)+' '+str(gridSize)+' SLOW_LEN')
    
    lines = open('static/'+voldf.nombre_db+'_VelMod.txt').read().splitlines()[:-2]
    layers = []
    for line in lines:
        line = line.split(' ')
        prof = float(line[-1])-voldf.nref/1000
        linea='LAYER '+str(prof)+' '+line[2]+ ' 0.00 '+str(np.round(float(line[2])/VpVs,2))+' 0.0 '+str(ro)+ ' 0.0'
        layers.append(linea)
    lasttop=line[-1]
    outdir_VEL2Grid_input= './inputs/1_Vel2Grid_input_'+volcan   
    
    
    file = open(outdir_VEL2Grid_input, "w") 
    with open(outdir_VEL2Grid_input, "w", newline='\n') as the_file:
        the_file.write(com_CONTROL+'\n'+com_TRANS+'\n'+com_VGOUT+'\n'+com_VGTYPE+'\n'+com_VGGRID)
        for line in layers:
            the_file.write('\n'+line)
        file.close()
    return outdir_VEL2Grid_input,lasttop
        
def create_grid2time(proximal_stations,distal_stations,voldf):
    volcan=voldf.nombre_db
    com_CONTROL,com_TRANS = create_generic_statemens(voldf)
    estaDfProx, estaDfDist,estaDfAll = get_sta_df(proximal_stations, distal_stations)
    com_GTFILES = 'GTFILES  ./model/layer  ./time/layer P'
    com_GTMODE =  'GTMODE GRID2D ANGLES_YES'
    com_GT_PLFD = 'GT_PLFD  1.0e-3  0'
    com_GTSRCE,stacods = get_stas(proximal_stations+distal_stations,estaDfAll)
    outdir_Grid2Time_input= './inputs/2_Grid2Time_input_'+volcan
        
    file = open(outdir_Grid2Time_input, "w") 
    with open(outdir_Grid2Time_input, 'a') as the_file:
        the_file.write(com_CONTROL+'\n'+com_TRANS+'\n'+com_GTFILES+'\n'+com_GTMODE)
        for line in com_GTSRCE:
            the_file.write('\n'+line)
        the_file.write('\n'+com_GT_PLFD)
        file.close()         
    
def create_obs_input(evid,volcan):
    save_folder='evs/autoVT_'+volcan
    import pandas as pd
    outdir_obs_input = './obs/'+evid+'.obs'
    year = evid.split('_')[1][:4]
    month = evid.split('_')[1][5:7]
    
    fases = pd.read_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+evid+'.pkl')

    file = open(outdir_obs_input, "w")
    print(file)
    with open(outdir_obs_input, 'a') as the_file:
     
        for index,row in fases.iterrows():
             polaridad='?'
             tipoarribo='?'
             fila = (row.sta+' ? ? '+tipoarribo+' P '+polaridad+' '+str(row.tiempoP[:4])+str(row.tiempoP[5:7])+
                     str(row.tiempoP[8:10])+' '+str(row.tiempoP[11:13])+str(row.tiempoP[14:16])+' '+
                     str(row.tiempoP[17:19])+'.'+
                     str(row.tiempoP[20:23]).zfill(3)
                     +
                     " GAU 2.00e-02 "+
                    "-1.00e+00 -1.00e+00 -1.00e+00"
                    )
             the_file.write(fila+'\n')
            
             if 'S_phase_score' in row:
                 if (row.S_phase_score >0):
                     fila = (row.sta+' ? ? '+tipoarribo+' S '+polaridad+' '+str(row.tiempoS[:4])+str(row.tiempoS[5:7])+
                            str(row.tiempoS[8:10])+' '+str(row.tiempoS[11:13])+str(row.tiempoS[14:16])+' '+
                            str(row.tiempoS[17:19])+'.'+
                            str(int(row.tiempoS[20:23]))
                            +
                            " GAU 2.00e-02 "+
                           "-1.00e+00 -1.00e+00 -1.00e+00"
                           )   
                     the_file.write(fila+'\n')
            
        file.close() 
        
        
def create_nll_input(volcano,evname,VpVs):
    
    from lib.create_NLL_inputs import create_generic_statemens
    voldfs = pd.read_json('static/volcanes.json')
    voldf = voldfs[voldfs.nombre_db==volcano].iloc[0]
    volpeak = float(voldf.altitud/1000)*-1
    #year = evname.split('_')[1][:4]
    #month = evname.split('_')[1][5:7]           
    #fases = pd.read_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+evname+'.pkl')
    com_CONTROL,com_TRANS = create_generic_statemens(voldf)
    com_LOCMETH     = 'LOCMETH EDT_OT_WT 9999.0 3 -1 -1 '+str(VpVs)+' 6 -1.0 1'
    com_LOCGAU      = 'LOCGAU 0.2 0.0'
    com_LOCGAU2     = 'LOCGAU2 0.01 0.05 2.0'
    com_PHASEID1    = 'LOCPHASEID  P   P p G PN PG'
    com_PHASEID2    = 'LOCPHASEID  S   S s G SN SG'
    com_LOCQUAL2ERR = 'LOCQUAL2ERR 0.1 0.5 1.0 2.0 3.0 4.0 5.0 6.0 7.0 99999.9'
    com_LOCANGLES   = 'LOCANGLES ANGLES_YES 5'
    com_LOCMAG      = 'LOCMAG ML_HB 1.0 1.110 0.00189'
    com_LOCPHSTAT   = 'LOCPHSTAT 9999.0 -1 9999.0 1.0 1.0 9999.9 -9999.9 9999.9'
    com_LOCHYPOUT   = 'LOCHYPOUT SAVE_NLLOC_ALL  SAVE_HYPOINV_SUM'
    com_LOCSEARCH   = 'LOCSEARCH  OCT 10 10 10 0.001 50000 5000 0 1'
    com_LOCSIG      = 'LOCSIG AutoOvdas'          
    com_LOCSTAWT    = 'LOCSTAWT 1 -1'
    com_LOCCOM      = 'LOCCOM Localizacion de evento id:'+evname
    com_LOCFILES    = 'LOCFILES ./obs/'+evname+'.obs NLLOC_OBS ./time/layer  ./loc/'+evname
    com_LOCGRID     = 'LOCGRID  101 101 101  -50.0 -50.0 '+str(volpeak)+'  1 1 1   PROB_DENSITY  SAVE'
    com_LOCTOPO_SURFACE = 'LOCTOPO_SURFACE ./static/'+volcano+'.grd.asc 0'
    
    outdir_NLLoc_input = './inputs/4_NLLoc_input_'+volcano
    
    file = open(outdir_NLLoc_input, "w") 
    with open(outdir_NLLoc_input, 'a') as the_file:
        the_file.write(com_CONTROL+'\n'+com_TRANS+'\n'+com_LOCSIG+'\n'+com_LOCCOM+'\n'+com_LOCFILES+'\n'+com_LOCHYPOUT+'\n'+com_LOCSEARCH+'\n'+com_LOCGRID+'\n'+
                       com_LOCMETH+'\n'+com_LOCGAU+'\n'+com_LOCGAU2+'\n'+com_PHASEID1+'\n'+com_PHASEID2+'\n'+com_LOCQUAL2ERR+'\n'+com_LOCANGLES+'\n'+
                       #com_LOCMAG+'\n'+com_LOCPHSTAT+'\n'+com_LOCTOPO_SURFACE+'\n'+com_LOCSTAWT)
                       com_LOCMAG+'\n'+com_LOCPHSTAT+'\n'+com_LOCSTAWT)
        file.close()  

    return outdir_NLLoc_input
