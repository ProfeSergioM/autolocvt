#!/usr/bin/env python3
"""End-to-end example: 30 minutes of real waveforms, Villarrica volcano, 2023-02-28.

Run from the repository root:
    cp .env.example .env               # set NLLBIN
    python aux_create_NLL_inputs.py    # travel-time grids, once
    python examples/run_example.py
"""
import os
import sys
from glob import glob

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.chdir(ROOT)

from obspy import UTCDateTime, read_events
from obspy.geodetics import gps2dist_azimuth

from lib.config import load_config
from lib.pipeline import run_pipeline

INI, FIN = '2023-02-28T16:10:00', '2023-02-28T16:40:00'
# Automatic location obtained by the operational version at OVDAS (id 524486634)
REF = dict(time=UTCDateTime('2023-02-28T16:23:52.57'), lat=-39.423327, lon=-71.881055, depth=2.46)

volcano, settings = load_config()
if not glob(f'data/{volcano.nombre_db}/time/layer.P.*.time.buf'):
    sys.exit('Travel-time grids not found. Run: python aux_create_NLL_inputs.py')
result = run_pipeline(volcano, settings, INI, FIN, waveforms_dir='examples/waveform_30min')

print(f"\nDetected events: {result['n_events_detected']}   located: {result['n_located']}")
events = []
for f in sorted(glob(f'data/{volcano.nombre_db}/evs/evs_quakeml/2023/02/*.qml')):
    e = read_events(f)[0]
    o, ml = e.origins[0], e.magnitudes[0].mag if e.magnitudes else float('nan')
    events.append(o)
    print(f'  {str(o.time)[:22]}  lat {o.latitude:.4f}  lon {o.longitude:.4f}  depth {o.depth / 1000:.2f} km bsl  '
          f'ML {ml:.1f}  phases {o.quality.used_phase_count}  gap {o.quality.azimuthal_gap:.0f}')
near = [o for o in events if abs(o.time - REF['time']) < 2]
print(f"\nReference:      {str(REF['time'])[:22]}  lat {REF['lat']:.4f}  lon {REF['lon']:.4f}  depth {REF['depth']:.2f} km")
if not near:
    sys.exit('The reference event was not located.')
o = min(near, key=lambda o: abs(o.time - REF['time']))
print(f"Difference: {o.time - REF['time']:+.2f} s, {gps2dist_azimuth(o.latitude, o.longitude, REF['lat'], REF['lon'])[0] / 1000:.2f} km "
      f"in epicenter, {o.depth / 1000 - REF['depth']:+.2f} km in depth")
