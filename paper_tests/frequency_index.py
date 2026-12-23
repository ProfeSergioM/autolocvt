#!/usr/bin/env python3
"""Frequency index of a list of events (Buurman and West, 2010).

The index is log10 of the ratio between the mean spectral amplitude at 10-20 Hz
and at 1-5 Hz, in the vertical component, from the reference P arrival to 6 s
after it. The spectrum of the noise (8 to 2 s before the P arrival) is
subtracted. Stations with a signal-to-noise ratio below 2 (1-20 Hz) are left
out, and the value of the event is the median over the stations. The paper used
the stations STRA, SPCH and SPLG.

    python paper_tests/frequency_index.py --events events.csv --waveforms folder --stations STRA,SPCH,SPLG

events.csv has the columns id and p_time (ISO, UTC). The folder has <station>.mseed files.
"""
import argparse
import os

import numpy as np
import pandas as pd
from obspy import UTCDateTime, read


def station_index(stream, t):
    """(signal-to-noise ratio, frequency index), or None if the data are not usable."""
    st = stream.select(component='Z').slice(t - 12, t + 12).copy().merge(fill_value=None)
    if len(st) != 1 or np.ma.is_masked(st[0].data):
        return None
    tr = st.detrend('demean')[0]
    fs = tr.stats.sampling_rate
    noise, signal = (tr.slice(t + a, t + b).data.astype(float) for a, b in ((-8, -2), (0, 6)))
    k = min(len(noise), len(signal))
    if k < 5.8 * fs:
        return None
    f = np.fft.rfftfreq(k, 1 / fs)
    N, S = (np.abs(np.fft.rfft((d[:k] - d[:k].mean()) * np.hanning(k))) ** 2 for d in (noise, signal))
    band = (f >= 1) & (f <= 20)
    clean = np.clip(S - N, 0, None)
    amp = lambda a, b: np.sqrt(clean[(f >= a) & (f < b)].mean())
    return np.sqrt(S[band].sum() / N[band].sum()), np.log10((amp(10, 20) + 1e-9) / (amp(1, 5) + 1e-9))


def event_index(streams, t, min_snr=2.):
    r = [x for x in (station_index(st, t) for st in streams) if x and x[0] >= min_snr]
    return len(r), float(np.median([x[1] for x in r])) if r else np.nan


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('--events', required=True)
    a.add_argument('--waveforms', required=True)
    a.add_argument('--stations', default='STRA,SPCH,SPLG')
    a.add_argument('--threshold', type=float, default=-0.91, help='value fitted in the paper with VT and LP events of OVDAS')
    a = a.parse_args()
    files = [f'{a.waveforms}/{s}.mseed' for s in a.stations.split(',')]
    streams = [read(f) for f in files if os.path.isfile(f)]
    print('id,n_stations,frequency_index,above_threshold')
    for e in pd.read_csv(a.events).itertuples():
        n, fi = event_index(streams, UTCDateTime(e.p_time))
        print(f'{e.id},{n},{fi:.3f},{int(fi >= a.threshold) if n else ""}')
