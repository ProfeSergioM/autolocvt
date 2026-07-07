#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Feb  1 13:18:54 2024

@author: sergio.morales
"""
def prepare_folders(lista_carpetas,limpiar_carpetas):
    import shutil
    import os
    for folder in lista_carpetas:
        if not os.path.exists(folder):
            os.makedirs(folder)
        else:
            if limpiar_carpetas==True:
                shutil.rmtree(folder)
                os.makedirs(folder)
                

    

        





def get_stas(stas,estadf):
    staline = []
    stacods =[]
    for sta in stas:
        stacod = sta
        stacods.append(stacod)
        print(stacod)
        if len(estadf[estadf.cod==stacod])>0:
            stalat = str(estadf[estadf.cod==stacod].latitud.head(1).iloc[0])
            stalon = str(estadf[estadf.cod==stacod].longitud.head(1).iloc[0])
            stahei = str(estadf[estadf.cod==stacod].altitud.head(1).iloc[0]/1000)
            staline.append('GTSRCE '+stacod+' LATLON '+stalat+' '+stalon+' 0.0 '+stahei)
    return staline,stacods

def create_Grid2Time_input(sta_plot,evid,voldf,estadf): 

    com_GTFILES = 'GTFILES  ./model/layer  ./time/layer P'
    com_GTMODE =  'GTMODE GRID2D ANGLES_YES'
    com_GT_PLFD = 'GT_PLFD  1.0e-3  0'
    com_CONTROL, com_TRANS = create_common_variables(voldf,evid)

    outdir_Grid2Time_input= './inputs/2_Grid2Time_input_'+voldf.nombre_db.iloc[0]
           
    com_GTSRCE,stacods = get_stas(sta_plot,estadf)

        
    file = open(outdir_Grid2Time_input, "w") 
    with open(outdir_Grid2Time_input, 'a') as the_file:
        the_file.write(com_CONTROL+'\n'+com_TRANS+'\n'+com_GTFILES+'\n'+com_GTMODE)
        for line in com_GTSRCE:
            the_file.write('\n'+line)
        the_file.write('\n'+com_GT_PLFD)
        file.close()           
    return outdir_Grid2Time_input,stacods

def create_obs_input(evid,evname,faseloc,ev,save_folder):
    import pandas as pd
    outdir_obs_input = './obs/'+evid+'.obs'
    year = evname.split('_')[1][:4]
    month = evname.split('_')[1][5:7]
    
    if faseloc==0:
        fases = pd.read_pickle(save_folder+'/evs_detect/'+year+'/'+month+'/'+evname+'.pkl')
    else:
        fases = ev
    file = open(outdir_obs_input, "w")

    with open(outdir_obs_input, 'a') as the_file:
     
        for index,row in fases.iterrows():
             polaridad='?'
             tipoarribo='?'
             
             fila = (row.sta+' ? ? '+tipoarribo+' P '+polaridad+' '+str(row.tiempoP[:4])+str(row.tiempoP[5:7])+
                     str(row.tiempoP[8:10])+' '+str(row.tiempoP[11:13])+str(row.tiempoP[14:16])+' '+
                     str(row.tiempoP[17:19])+'.'+
                     str(int(row.tiempoP[20:23]))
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





#import pandas as pd
def locate_NLL(estaDfProx,ev,evname,faseloc,yNum=2000,zNum=1050,gridsize=0.1,VpVs=1.78,ro=2.7,signature='Sergi'):
    print(estaDfProx)
    evid=evname
    
    '''
    
    from obspy import read_events
    from pathlib import Path
    import os
    if os.path.isfile('loc/last.hyp'):
        evcat = read_events("loc/last.hyp")[0]
        
        #errZ = evcat.origins[0].depth_errors.uncertainty
        
        if (evcat.origins[0].quality.used_station_count>=minstaloc): #m a km
            #PDF
            filename='loc/'+evid+'.hyp'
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
                PDF_XY = pd.read_csv('loc/'+evid+'.scat.lonlat.XY',header=None,sep=' ')
                PDF_ZY = pd.read_csv('loc/'+evid+'.scat.lonlat.ZY',header=None,sep=' ')
                df_PDF = pd.DataFrame([PDF_XY[0],PDF_XY[1],PDF_ZY[0]]).T
                df_PDF['PDF']=PDF
                
                #from obspy.core.event.magnitude import StationMagnitude
                
                
                year = evname.split('_')[1][:4]
                month = evname.split('_')[1][5:7]
            
                Path(save_folder+"/evs_quakeml/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
                filename=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+evname+'.qml'
                if os.path.isfile(filename):
                    oldev = read_events(filename)
                    #olderror=oldev[0].origins[0].quality.standard_error
                    olderror=oldev[0].origins[0].origin_uncertainty.max_horizontal_uncertainty
                    
                    #newerror=evcat.origins[0].quality.standard_error
                    newerror=evcat.origins[0].origin_uncertainty.max_horizontal_uncertainty
                    
                    
                    print(filename)
                    print(olderror,newerror)
                    
                    
                    if newerror<=olderror:
                        evcat.write(filename,format='QUAKEML')

                        Path(save_folder+"/evs_scat/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
                        df_PDF.to_csv(save_folder+'/evs_scat/'+year+'/'+month+'/'+evid+'.scat')
                        loc=True
                    else:
                        loc=True
                else:
                    evcat.write(filename,format='QUAKEML')
                    Path(save_folder+"/evs_scat/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
                    df_PDF.to_csv(save_folder+'/evs_scat/'+year+'/'+month+'/'+evid+'.scat')
                  
                    
                    loc=True
            else:
                loc=False
        else:
            loc=False
        import os
        os.remove('gmt'+evname+'.LS.gmt')
        os.remove('gmt'+evname+'.LS.ps')
    else:
        loc=False

    return loc
    '''

    
def plot_loc(evname,mapextent,maxdistplot,maxzplot,save_folder):
    
    year=evname.split('_')[1][:4]
    month=evname.split('_')[1][5:7]
    
    
    import os.path
    fpath_qml=save_folder+'/evs_quakeml/'+year+'/'+month+'/'+evname+'.qml'
    fpath_scat=save_folder+'/evs_scat/'+year+'/'+month+'/'+evname+'.scat'
    fpath_wave=save_folder+'/evs_waves/'+year+'/'+month+'/'+evname+'_waves.mseed'
    isqml = os.path.isfile(fpath_qml)
    isscat = os.path.isfile(fpath_scat)
    iswave = os.path.isfile(fpath_wave)
    if isqml:
        from obspy.core.event import read_events
        evqml = read_events(fpath_qml)[0]
        if (len(evqml)>0):
            has_ml=True
        else:
            has_ml=False
    else:
        has_ml=False
    if isscat:
        import pandas as pd
        evscat = pd.read_csv(fpath_scat).rename(columns={'0':'lon','1':'lat','0.1':'prof'})

        
        
    #%%
    if has_ml==True:
        erlonN =evqml.origins[0].longitude_errors.uncertainty
        erlatN =evqml.origins[0].latitude_errors.uncertainty
        erproN = evqml.origins[0].depth_errors.uncertainty/1000
        
        import matplotlib.pyplot as plt
        import matplotlib.gridspec as gridspec
        import cartopy.crs as ccrs
        import cartopy.io.img_tiles as cimgt
        request = cimgt.GoogleTiles(style='satellite')
        fig = plt.figure(figsize=(16,9),dpi=120)
        grilla_externa = fig.add_gridspec(1,2, wspace=0.0, hspace=0.0)
        grilla_externa.update(left=0.05,right=0.9,top=0.85,bottom=0.05,wspace=0.3,hspace=0.09)
        mapaax = fig.add_subplot(grilla_externa[0])
        mapaax.axis('off')
        mapaloc = gridspec.GridSpecFromSubplotSpec(2,2,subplot_spec=mapaax, wspace=0.0, hspace=0.0,width_ratios=[5,9],height_ratios=[9,5])
        mapa1 = fig.add_subplot(mapaloc[1],projection=ccrs.PlateCarree())
        mapa1.set_title('PRELIMINAR - AUTO VT OVDAS - Localización NonLinLoc (NLL)',fontsize=12)
        mapa1.set_extent(mapextent)  
        mapa1.set_adjustable('datalim')
        mapa1.add_image(request, 10,alpha=0.5)
        mapa1.errorbar(evqml.origins[0].longitude,evqml.origins[0].latitude,
                       yerr=erlatN,xerr=erlonN,
                       marker='*',color='C2',ecolor='k',ms=0,alpha=1,lw=0,elinewidth=1,zorder=998)
        mapa1.plot(evqml.origins[0].longitude,evqml.origins[0].latitude,'*',zorder=999,mfc='y',mec='k')
        mapa1.scatter(evscat['lon'],evscat['lat'],s=1,c=evscat['PDF']) 
        
        
        mapa1_proflat = fig.add_subplot(mapaloc[0])
        mapa1_proflat.grid(True,linestyle='--',alpha=0.5,linewidth=0.5,color='black')
        plt.draw()
        mapa1_proflat.set_ylim(mapa1.get_ylim())   
        mapa1_proflat.set_xlim(maxzplot,-3.9) 
        mapa1_proflat.plot(evqml.origins[0].depth/1000,evqml.origins[0].latitude,'*',zorder=999,mfc='y',mec='k')
        mapa1_proflat.errorbar(evqml.origins[0].depth/1000,
                               evqml.origins[0].latitude,
                       yerr=erlatN,xerr=erproN,
                       marker='*',color='C2',ecolor='k',ms=0,alpha=1,lw=0,elinewidth=1,zorder=998)
        mapa1_proflat.scatter(evscat['prof'],evscat['lat'],s=1,c=evscat['PDF']) 
        
        mapa1_proflon = fig.add_subplot(mapaloc[3])
        mapa1_proflon.set_xlim(mapa1.get_xlim())
        mapa1_proflon.set_ylim(maxzplot,-3.9)
        mapa1_proflon.grid(True,linestyle='--',alpha=0.5,linewidth=0.5,color='black')
        mapa1_proflon.plot(evqml.origins[0].longitude,evqml.origins[0].depth/1000,'*',zorder=999,mfc='y',mec='k')
        mapa1_proflon.errorbar(evqml.origins[0].longitude,
                               evqml.origins[0].depth/1000,
                               
                               yerr=erproN,xerr=erlonN,
                       marker='*',color='C2',ecolor='k',ms=0,alpha=1,lw=0,elinewidth=1,zorder=998)
        mapa1_proflon.scatter(evscat['lon'],evscat['prof'],s=1,c=evscat['PDF']) 
        
        
        trazaax = fig.add_subplot(grilla_externa[1])
        from obspy.geodetics import degrees2kilometers
        from matplotlib.dates import date2num
        from obspy.core import read
        from datetime import timedelta
        staplots=[]
        for ar in evqml.origins[0].arrivals:
            for pi in evqml.picks:
                if pi.resource_id == ar.pick_id:
                    staplots.append([pi.waveform_id.station_code,
                                     ar.distance,pi.time,pi.phase_hint])
                    print(ar)
                    
        dfplot=pd.DataFrame(staplots).set_index(0).rename(columns={1:'dist'})
        
        dfplot['distkm']=degrees2kilometers(dfplot['dist'])
        #props = dict(boxstyle='round', facecolor='wheat', alpha=1)
        
        #
        for index,row in dfplot.iterrows():
            
            dist = ((evqml.origins[0].depth/1000)**2+row.distkm**2)**(0.5)
            if row[3]=='P':
                waves = read('mseed/'+index+'.mseed')
                waves.trim(evqml.origins[0].time,evqml.origins[0].time+timedelta(seconds=60))
                waves = waves.filter(type='bandpass',freqmin=3,freqmax=25)
                waves = waves.taper(0.1)
                if len(waves.select(station=index))>0:
                    amps=(waves.select(station=index))[0].data
                    amps=2*amps/abs(max(amps,key=abs))
                    amps=amps+dist
                    times=(waves.select(station=index))[0].times('matplotlib')
                    trazaax.plot(amps,times,label=index)
                    trazaax.hlines(date2num(row[2]),-1+dist,1+dist,color='k',lw=5,zorder=999)
                    #trazaax.text(row.distkm,times[int(len(times)/3)],index,ha='center',rotation=90, bbox=props)
            if row[3]=='S':
                trazaax.hlines(date2num(row[2]),-1+dist,1+dist,color='0.5',lw=5,zorder=999)
        
        trazaax.legend(loc=1)
        trazaax.set_xlabel('Distancia al origen (km)')
        trazaax.set_ylabel('Tiempo (HH:MM:SS)')
        
        halft=int(len(times)/3)
        import matplotlib.dates as md
        import numpy as np
        from pathlib import Path
        yfmt = md.DateFormatter('%H:%M:%S')
        trazaax.yaxis.set_major_formatter(yfmt) 
        trazaax.set_ylim(date2num(evqml.origins[0].time),times[halft])
        trazaax.set_xlim(0,maxdistplot)
        
        mapa1_datos = fig.add_subplot(mapaloc[2])
        mapa1_datos.axis('off')
        try:
            mapa1_datos.text(0.05,0.8,'ML reportada: '+str(evqml.magnitudes[0].mag),ha='left')
        except:
            ()
        i=0.72
        for sta in evqml.station_magnitudes:
            mapa1_datos.text(0.05,i,'ML '+sta.waveform_id.station_code+' '+str(sta.mag))
            i=i-0.05
            
        mapa1_datos.text(0.2,0.3,'Lat :',ha='right')
        mapa1_datos.text(0.22,0.3,str(np.round(evqml.origins[0].latitude,3))+'°')
        mapa1_datos.text(0.2,0.25,'Lon :',ha='right')
        mapa1_datos.text(0.22,0.25,str(np.round(evqml.origins[0].longitude,3))+'°')
        mapa1_datos.text(0.2,0.2,'Prof :',ha='right')
        mapa1_datos.text(0.22,0.2,str(np.round(evqml.origins[0].depth/1000,2))+' km')
        
        fig.suptitle(evname)
        year = evname.split('_')[1][:4]
        month = evname.split('_')[1][5:7]
        Path(save_folder+"/evs_fig/"+year+'/'+month).mkdir(parents=True, exist_ok=True)
        plt.savefig(save_folder+"/evs_fig/"+year+'/'+month+'/'+evname+'.png')
        if evqml.origins[0].depth_errors.uncertainty/1000<=8:
            plt.savefig(save_folder+"/last.png")
        plt.close('all')
        plt.clf()