from lib.create_NLL_inputs import create_vel2grid
from lib.create_NLL_inputs import create_grid2time
from dotenv import load_dotenv
import os
import pandas as pd
import subprocess
#variables comunes para todos los archivos inputs
load_dotenv(override=True)
volcan= os.getenv('VOLCANO')
yNum= os.getenv('YNUM')
zNum= os.getenv('ZNUM')
gridSize= os.getenv('GRIDSIZE')
VpVs = float(os.getenv('VPVS'))
ro = os.getenv('RO')
voldfs = pd.read_json('static/volcanes.json')
voldf = voldfs[voldfs.nombre_db==volcan].iloc[0]
proximal_stations = os.getenv('PROXIMAL_STATIONS').split(',')
distal_stations = os.getenv('DISTAL_STATIONS').split(',')
nllbin = os.getenv('NLLBIN', '')
if nllbin:
    os.environ["PATH"] += os.pathsep + nllbin #PATH to NLL bin


#%%
#directorio de salida para los archivos input y de proceso interno de NLL
os.makedirs('./inputs', exist_ok=True)
os.makedirs('./model',exist_ok=True)
os.makedirs('./time',exist_ok=True)
#crear inputs
outdir_vel2grid, lasttop = create_vel2grid(voldf, yNum, zNum, gridSize, VpVs, ro) #crear input de Vel2Grid
create_grid2time(proximal_stations,distal_stations,voldf) #crear input deGrid2Time
#ejecutar vel2grid y grid2time
subprocess.run(['Vel2Grid',os.getcwd()+'/inputs/1_Vel2Grid_input_'+volcan])
subprocess.run(['Grid2Time',os.getcwd()+'/inputs/2_Grid2Time_input_'+volcan])