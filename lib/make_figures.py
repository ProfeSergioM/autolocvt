#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import os
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import numpy as np
import pandas as pd

from obspy import read, UTCDateTime
from obspy.core.event import read_events

from lib.paths import volcano_dir, volcano_file


def _norm(data):
    m = np.max(np.abs(data))
    return data / m if m > 0 else data


# ──────────────────────────────────────────────────────────────────────────────
# Fig 1: Sismogramas brutos del bloque completo
# ──────────────────────────────────────────────────────────────────────────────
def fig_raw_waveforms(ini, fin, volcano, out_dir=None):
    out_dir = out_dir or volcano_dir(volcano, 'figs')
    mseed_dir = volcano_dir(volcano, 'mseed')
    mseed_files = sorted(f for f in os.listdir(mseed_dir) if f.endswith('.mseed'))
    if not mseed_files:
        print('[fig] Sin archivos mseed para fig_raw_waveforms.')
        return

    Path(out_dir).mkdir(exist_ok=True)
    t_ini, t_fin = UTCDateTime(ini), UTCDateTime(fin)

    traces = []
    for fname in mseed_files:
        stacod = fname.replace('.mseed', '')
        try:
            st = read(os.path.join(mseed_dir, fname)).select(component='Z')
            if not st:
                continue
            st.trim(t_ini, t_fin).merge(fill_value=0)
            tr = st[0]
            tr.stats.station = stacod
            traces.append(tr)
        except Exception as e:
            print(f'[fig_raw_waveforms] {stacod}: {e}')

    if not traces:
        return

    traces.sort(key=lambda t: t.stats.station)
    fig, ax = plt.subplots(figsize=(14, max(4, len(traces) * 0.9)))

    for i, tr in enumerate(traces):
        dt = 1.0 / tr.stats.sampling_rate
        times = [tr.stats.starttime.datetime + pd.Timedelta(seconds=j * dt)
                 for j in range(len(tr.data))]
        ax.plot(times, _norm(tr.data) * 0.45 + i, 'k', lw=0.4)
        ax.text(t_ini.datetime, i, tr.stats.station, fontsize=7, va='center', ha='right',
                color='#333333')

    ax.set_xlabel('Tiempo UTC')
    ax.set_yticks(range(len(traces)))
    ax.set_yticklabels([])
    ax.set_title(f'{volcano}  –  Sismogramas brutos (componente Z)\n{ini}  →  {fin}', fontsize=10)
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M:%S'))
    fig.autofmt_xdate()
    plt.tight_layout()
    out = f'{out_dir}/fig_01_raw_waveforms.png'
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f'[fig] {out}')


# ──────────────────────────────────────────────────────────────────────────────
# Fig 2: Picks de PhaseNet sobre sismogramas
# ──────────────────────────────────────────────────────────────────────────────
def fig_phasenet_picks(ini, fin, estaDfAll, volcano, out_dir=None):
    out_dir = out_dir or volcano_dir(volcano, 'figs')
    picks_path = volcano_file(volcano, 'results', 'picks.csv')
    if not os.path.isfile(picks_path):
        print('[fig] Sin results/picks.csv para fig_phasenet_picks.')
        return

    picks = pd.read_csv(picks_path)
    picks = picks[picks.phase_index > 1000]

    mseed_dir = volcano_dir(volcano, 'mseed')
    mseed_files = sorted(f for f in os.listdir(mseed_dir) if f.endswith('.mseed'))
    if not mseed_files:
        return

    Path(out_dir).mkdir(exist_ok=True)
    t_ini, t_fin = UTCDateTime(ini), UTCDateTime(fin)

    traces = []
    for fname in mseed_files:
        stacod = fname.replace('.mseed', '')
        if stacod not in estaDfAll.cod.values:
            continue
        try:
            st = read(os.path.join(mseed_dir, fname)).select(component='Z')
            if not st:
                continue
            st.trim(t_ini, t_fin).merge(fill_value=0)
            tr = st[0]
            tr.stats.station = stacod
            traces.append(tr)
        except Exception as e:
            print(f'[fig_phasenet_picks] {stacod}: {e}')

    if not traces:
        return

    traces.sort(key=lambda t: t.stats.station)
    sta_y = {tr.stats.station: i for i, tr in enumerate(traces)}
    n = len(traces)

    fig, ax = plt.subplots(figsize=(14, max(4, n * 0.9)))

    for sta, i in sta_y.items():
        tr = next(t for t in traces if t.stats.station == sta)
        dt = 1.0 / tr.stats.sampling_rate
        times = [tr.stats.starttime.datetime + pd.Timedelta(seconds=j * dt)
                 for j in range(len(tr.data))]
        ax.plot(times, _norm(tr.data) * 0.45 + i, 'k', lw=0.4, alpha=0.7)
        ax.text(t_ini.datetime, i, sta, fontsize=7, va='center', ha='right', color='#333333')

    for _, row in picks.iterrows():
        sta_pick = row.file_name[:4]
        if sta_pick not in sta_y:
            continue
        i = sta_y[sta_pick]
        pick_t = pd.to_datetime(row.phase_time)
        color = '#d62728' if row.phase_type == 'P' else '#1f77b4'
        ax.vlines(pick_t, i - 0.4, i + 0.4, color=color, lw=1.2, alpha=min(row.phase_score + 0.3, 1.0))

    ax.legend(handles=[Line2D([0], [0], color='#d62728', lw=1.5, label='P'),
                       Line2D([0], [0], color='#1f77b4', lw=1.5, label='S')],
              loc='upper right', fontsize=8)
    ax.set_xlabel('Tiempo UTC')
    ax.set_yticks(range(n))
    ax.set_yticklabels([])
    ax.set_title(f'{volcano}  –  Picks PhaseNet  (P rojo, S azul)\n{ini}  →  {fin}', fontsize=10)
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M:%S'))
    fig.autofmt_xdate()
    plt.tight_layout()
    out = f'{out_dir}/fig_02_phasenet_picks.png'
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f'[fig] {out}')


# ──────────────────────────────────────────────────────────────────────────────
# Fig 3: Clustering / asociación de fases P en eventos
# ──────────────────────────────────────────────────────────────────────────────
def fig_clustering(volcano, out_dir=None):
    out_dir = out_dir or volcano_dir(volcano, 'figs')
    cluster_path = volcano_file(volcano, 'resultados', '4_clusterP.csv')
    if not os.path.isfile(cluster_path):
        print('[fig] Sin resultados/4_clusterP.csv para fig_clustering.')
        return

    Path(out_dir).mkdir(exist_ok=True)
    df = pd.read_csv(cluster_path)
    df['phase_time'] = pd.to_datetime(df['phase_time'])
    df['sta'] = df['file_name'].str[:4]

    unique_evs = df['ev'].unique()
    cmap = plt.cm.get_cmap('tab10', max(len(unique_evs), 1))
    ev_color = {ev: cmap(i) for i, ev in enumerate(unique_evs)}

    unique_stas = sorted(df['sta'].unique())
    sta_y = {sta: i for i, sta in enumerate(unique_stas)}

    fig, ax = plt.subplots(figsize=(14, max(3, len(unique_stas) * 0.7 + 1)))

    for _, row in df.iterrows():
        ax.scatter(row.phase_time, sta_y[row.sta],
                   s=row.phase_score * 80,
                   color=ev_color[row.ev],
                   edgecolors='k', linewidths=0.3, zorder=3)

    ax.set_yticks(range(len(unique_stas)))
    ax.set_yticklabels(unique_stas, fontsize=8)
    ax.set_xlabel('Tiempo UTC')
    ax.set_title(f'{volcano}  –  Asociación P  →  {len(unique_evs)} evento(s)', fontsize=10)
    ax.grid(axis='x', alpha=0.3)
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M:%S'))

    legend_patches = []
    for idx, ev in enumerate(unique_evs):
        ev_name_part = df[df.ev == ev].ev_name.iloc[0]
        time_part = ev_name_part.split('_')[1].replace('-', ':') if '_' in ev_name_part else str(ev)
        legend_patches.append(Patch(facecolor=ev_color[ev], edgecolor='k', lw=0.5,
                                    label=f'Ev {idx + 1}  {time_part}'))
    ax.legend(handles=legend_patches, loc='upper right', fontsize=7)

    fig.autofmt_xdate()
    plt.tight_layout()
    out = f'{out_dir}/fig_03_clustering.png'
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f'[fig] {out}')


# ──────────────────────────────────────────────────────────────────────────────
# Fig 4: Figura compuesta por evento (sismogramas + mapa + sección)
# ──────────────────────────────────────────────────────────────────────────────
def fig_event(nev, volcano, estaDfAll):
    save_folder = volcano_dir(volcano, 'evs')
    year = nev.split('_')[1][:4]
    month = nev.split('_')[1][5:7]

    fpath_waves = f'{save_folder}/evs_waves/{year}/{month}/{nev}_waves.mseed'
    fpath_pkl   = f'{save_folder}/evs_detect/{year}/{month}/{nev}.pkl'
    fpath_qml   = f'{save_folder}/evs_quakeml/{year}/{month}/{nev}.qml'
    fpath_scat  = f'{save_folder}/evs_scat/{year}/{month}/{nev}.scat'

    if not os.path.isfile(fpath_waves) or not os.path.isfile(fpath_pkl):
        print(f'[fig_event] Faltan archivos base para {nev}')
        return

    ev = pd.read_pickle(fpath_pkl)
    st = read(fpath_waves)

    localizado = os.path.isfile(fpath_qml)
    has_scat   = os.path.isfile(fpath_scat)

    voldf = pd.read_json('static/volcanes.json')
    voldf = voldf[voldf.nombre_db == volcano].iloc[0]

    out_dir = f'{save_folder}/evs_fig/{year}/{month}'
    Path(out_dir).mkdir(parents=True, exist_ok=True)

    # ── Layout ──────────────────────────────────────────────────────────────
    if localizado:
        fig = plt.figure(figsize=(16, 8))
        gs = fig.add_gridspec(2, 2, width_ratios=[1.3, 1], hspace=0.45, wspace=0.38)
        ax_s = fig.add_subplot(gs[:, 0])
        ax_m = fig.add_subplot(gs[0, 1])
        ax_d = fig.add_subplot(gs[1, 1])
    else:
        fig, ax_s = plt.subplots(figsize=(10, 8))

    # ── Sismogramas ─────────────────────────────────────────────────────────
    traces_z = []
    for sta in ev.sta.values:
        sel = st.select(station=sta, component='Z')
        if sel:
            sel.merge(fill_value=0)
            traces_z.append((sta, sel[0]))

    if not traces_z:
        plt.close(fig)
        return

    t_ref = UTCDateTime(ev.tiempoP.min())

    for i, (sta, tr) in enumerate(traces_z):
        dt = 1.0 / tr.stats.sampling_rate
        t_rel = np.array([(tr.stats.starttime + j * dt) - t_ref for j in range(len(tr.data))])
        ax_s.plot(t_rel, _norm(tr.data) * 0.45 + i, 'k', lw=0.5)
        ax_s.text(-0.5, i, sta, fontsize=7, va='center', ha='right', color='#333333')

        row_ev = ev[ev.sta == sta].iloc[0]
        tp = UTCDateTime(row_ev.tiempoP) - t_ref
        ax_s.vlines(tp, i - 0.4, i + 0.4, color='#d62728', lw=1.3,
                    label='P' if i == 0 else None)
        if pd.notna(row_ev.tiempoS):
            ts = UTCDateTime(row_ev.tiempoS) - t_ref
            ax_s.vlines(ts, i - 0.4, i + 0.4, color='#1f77b4', lw=1.3,
                        label='S' if i == 0 else None)

    ml_str = ''
    if localizado:
        evqml = read_events(fpath_qml)
        orig  = evqml[0].origins[0]
        if evqml[0].magnitudes:
            ml_str = f'   ML {evqml[0].magnitudes[0].mag:.1f}'
        t_orig = orig.time - t_ref
        ax_s.axvline(t_orig, color='#2ca02c', lw=1.0, ls='--', label='Origen')

    leg_handles = [Line2D([0], [0], color='#d62728', lw=1.5, label='P'),
                   Line2D([0], [0], color='#1f77b4', lw=1.5, label='S')]
    if localizado:
        leg_handles.append(Line2D([0], [0], color='#2ca02c', lw=1.0, ls='--', label='Origen NLLoc'))
    ax_s.legend(handles=leg_handles, loc='upper right', fontsize=7)

    sp_str = ''
    row_ref = ev.dropna(subset=['tiempoS']).head(1)
    if len(row_ref) > 0:
        tp_ref = pd.to_datetime(row_ref.tiempoP.iloc[0])
        ts_ref = pd.to_datetime(row_ref.tiempoS.iloc[0])
        sp = (ts_ref - tp_ref).total_seconds()
        sp_str = f'   S-P={sp:.2f}s'

    amp_str = ''
    if ev.ampHF.notna().any():
        amp_str = f'   AmpHF={ev.ampHF.max():.1f} µm/s'

    ax_s.set_xlabel('Tiempo relativo al primer P (s)')
    ax_s.set_yticks(range(len(traces_z)))
    ax_s.set_yticklabels([])
    ax_s.grid(axis='x', alpha=0.2)
    ax_s.set_title(f'{nev}{ml_str}{sp_str}{amp_str}', fontsize=8)

    # ── Mapa ────────────────────────────────────────────────────────────────
    if localizado:
        eqlat   = orig.latitude
        eqlon   = orig.longitude
        eqdep_km = (orig.depth + voldf.nref) / 1000

        if has_scat:
            scat     = pd.read_csv(fpath_scat, index_col=0)
            sc_lon   = scat.iloc[:, 0].values
            sc_lat   = scat.iloc[:, 1].values
            sc_dep   = (scat.iloc[:, 2].values * 1000 + voldf.nref) / 1000
            sc_pdf   = scat['PDF'].values
            ax_m.scatter(sc_lon, sc_lat, c=sc_pdf, s=4, cmap='hot_r', alpha=0.5, rasterized=True,
                         vmin=0, label='PDF scatter')
            ax_d.scatter(sc_lat, sc_dep, c=sc_pdf, s=4, cmap='hot_r', alpha=0.5, rasterized=True,
                         vmin=0)

        stas_used = estaDfAll[estaDfAll.cod.isin(ev.sta.values)].drop_duplicates('cod')
        for _, sr in stas_used.iterrows():
            ax_m.scatter(sr.longitud, sr.latitud, c='#1f77b4', s=50, marker='v', zorder=4)
            ax_m.text(sr.longitud, sr.latitud + 0.006, sr.cod[1:], fontsize=6, ha='center')

        ax_m.scatter(voldf.longitud, voldf.latitud, c='#ff7f0e', s=120, marker='^',
                     zorder=5, label=volcano)
        ax_m.scatter(eqlon, eqlat, c='#d62728', s=150, marker='*', zorder=6, label='Epicentro')

        ax_m.set_xlabel('Longitud', fontsize=8)
        ax_m.set_ylabel('Latitud', fontsize=8)
        ax_m.tick_params(labelsize=7)
        ax_m.legend(fontsize=7)
        ax_m.grid(alpha=0.3)
        ax_m.set_title(f'Mapa  |  {eqlat:.3f}°N  {eqlon:.3f}°E', fontsize=8)

        ax_d.scatter(eqlat, eqdep_km, c='#d62728', s=150, marker='*', zorder=6)
        ax_d.axhline(0, color='gray', lw=0.7, ls='--', alpha=0.5, label='Nivel del mar')
        ax_d.set_xlabel('Latitud', fontsize=8)
        ax_d.set_ylabel('Prof. (km, nivel del mar)', fontsize=8)
        ax_d.tick_params(labelsize=7)
        ax_d.invert_yaxis()
        ax_d.grid(alpha=0.3)
        ax_d.set_title(f'Sección N–S  |  {eqdep_km:.1f} km prof.', fontsize=8)
        ax_d.legend(fontsize=7)

        if orig.quality:
            info = (f'Fases usadas: {orig.quality.used_phase_count}   '
                    f'GAP: {orig.quality.azimuthal_gap:.0f}°   '
                    f'RMS: {orig.quality.standard_error:.3f} s')
            fig.text(0.73, 0.01, info, fontsize=7, ha='center', color='#555555')

    plt.tight_layout()
    out = f'{out_dir}/{nev}.png'
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f'[fig] {out}')
