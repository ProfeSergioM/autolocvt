#!/usr/bin/env python3
"""Applies the selection criteria of the paper to a run and writes the catalog as CSV.

An event is kept if it has at least 3 P arrivals and 1 S arrival, an azimuthal
gap up to 270 degrees, and horizontal and vertical errors below 5 km. The
horizontal error is the mean of the two axes of the NonLinLoc error ellipse.

    python select_catalog.py --label run1 --out catalog.csv
    python select_catalog.py --label run1 --max-gap 360     # without the gap limit
"""
import argparse
import sqlite3

import pandas as pd


def read_run(db, label):
    c = sqlite3.connect(f'file:{db}?mode=ro', uri=True)
    d = pd.read_sql('select e.* from evento e join corrida c on c.id=e.corrida_id where c.etiqueta=? '
                    'order by primera_p', c, params=(label,))
    d['erh_km'] = (d.erh_max_km + d.erh_min_km) / 2
    return d


def selection(d, min_p=3, min_s=1, max_gap=270., max_erh=5., max_erz=5.):
    return (d.n_p >= min_p) & (d.n_s >= min_s) & (d.gap <= max_gap) & (d.erh_km < max_erh) & (d.erz_km < max_erz)


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('--db', default='results.sqlite')
    a.add_argument('--label', required=True)
    a.add_argument('--out')
    a.add_argument('--max-gap', type=float, default=270.)
    a.add_argument('--max-erh', type=float, default=5.)
    a.add_argument('--max-erz', type=float, default=5.)
    a = a.parse_args()
    d = read_run(a.db, a.label)
    s = d[selection(d, max_gap=a.max_gap, max_erh=a.max_erh, max_erz=a.max_erz)]
    print(f'detections {len(d)}, located {d.lat.notna().sum()}, selected {len(s)}')
    if a.out:
        cols = {'origen': 'origin_time_utc', 'lat': 'latitude', 'lon': 'longitude', 'prof_km': 'depth_km_bsl',
                'erh_km': 'erh_km', 'erz_km': 'erz_km', 'gap': 'gap_deg', 'rms': 'rms_s', 'n_est': 'n_stations',
                'n_p': 'n_p', 'n_s': 'n_s', 'ml': 'ml', 'n_ml': 'n_stations_ml'}
        whole = ['n_est', 'n_p', 'n_s', 'n_ml']
        s = s.assign(**{x: s[x].astype('Int64') for x in whole})
        s[list(cols)].rename(columns=cols).to_csv(a.out, index=False, float_format='%.5f')
        print('written', a.out)
