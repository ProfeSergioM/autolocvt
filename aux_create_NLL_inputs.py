#!/usr/bin/env python3
"""Builds the NonLinLoc travel-time grids of the volcano set in .env (run once).

Grids are written to data/<volcano>/{model,time}. Run it again after changing
stations, velocity model, VPVS or grid size.
"""
import os
import subprocess

from lib.config import load_config
from lib.create_NLL_inputs import create_grid2time, create_vel2grid
from lib.paths import volcano_file


def main():
    volcano, settings = load_config()
    if settings.nllbin:
        os.environ['PATH'] += os.pathsep + settings.nllbin
    create_vel2grid(volcano, volcano.ynum, volcano.znum, volcano.gridsize, volcano.vpvs, volcano.ro)
    distal = [s for s in volcano.distal_stations.split(',') if s]
    create_grid2time(volcano.proximal_stations.split(','), distal, volcano)
    for program, name in (('Vel2Grid', '1_Vel2Grid_input_'), ('Grid2Time', '2_Grid2Time_input_')):
        subprocess.run([program, os.path.abspath(volcano_file(volcano.nombre_db, 'inputs', name + volcano.nombre_db))],
                       check=True)


if __name__ == '__main__':
    main()
