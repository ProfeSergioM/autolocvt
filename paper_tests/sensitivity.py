#!/usr/bin/env python3
"""Parameter sensitivity and comparison of pickers and associators (tests of the paper).

Each block is read once. PhaseNet and EQTransformer pick it once, and every
configuration repeats association, location, S search, distal search and
removal of duplicates with the functions of the workflow. Each configuration
is a run in the output database, so select_catalog.py and match_catalogs.py
can be used on it. Station magnitudes are computed as in the workflow.

Extra packages, in a separate environment: pip install seisbench==0.10.2 pyocto==0.1.9
Start phasenet_server.py first, in the main environment, from the repository root.

    python paper_tests/sensitivity.py --blocks blocks.txt --db tests.sqlite
    python paper_tests/sensitivity.py --blocks blocks.txt --db tests.sqlite --only base,p03

blocks.txt has the start of one block (ISO, UTC) per line.
"""
import argparse
import json
import os
import shutil
import sys
import time
from datetime import datetime, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.chdir(ROOT)

import numpy as np
import pandas as pd
from obspy import UTCDateTime, read

import lib.pipeline as P
from lib import base_local as B
from lib.config import load_config
from lib.magnitud import config_desde
from lib.params import effective
from lib.paths import volcano_dir, volcano_file
from lib.utils import get_eventos
from process_period import code_version

# picker: phasenet | eqt | shifted (PhaseNet with the block start moved 30 s)
CONFIGS = {
    'base': {}, 'p03': dict(threshold=.3), 'p05': dict(threshold=.5),
    'b2': dict(bandwidth=2), 'b4': dict(bandwidth=4), 'v30': dict(vserror=.3),
    'octo': dict(pyocto=True),
    'eqt01': dict(picker='eqt', threshold=.1), 'eqt03': dict(picker='eqt', threshold=.3),
    'corr30': dict(picker='shifted'),
}

volcano, settings = load_config()
settings.phasenet_server = True
V = volcano.nombre_db
P._ensure_nllbin_on_path(settings)
prm, ml = effective(volcano, volcano.proximal_stations), config_desde(settings)
proximal = volcano.proximal_stations.split(',')
distal = [s for s in volcano.distal_stations.split(',') if s]
DF_PROX, DF_DIST, DF_ALL = P.get_sta_df(proximal, distal)
PICKS = volcano_file(V, 'results', 'picks.csv')
CLUSTERS = volcano_file(V, 'resultados', '4_clusterP.csv')
MSEED, EVS = Path(volcano_dir(V, 'mseed')), volcano_dir(V, 'evs')


def pick_phasenet():
    P.runPhaseNet(V, settings.python_exec, None, use_server=True, timeout=settings.phasenet_timeout_secs)
    return pd.read_csv(PICKS) if os.path.isfile(PICKS) else pd.DataFrame()


def pick_eqt(model):
    rows = []
    for f in sorted(MSEED.glob('*.mseed')):
        st = read(str(f))
        t0 = min(t.stats.starttime for t in st)
        st.merge(fill_value=0)
        for p in model.classify(st, P_threshold=.1, S_threshold=.1, detection_threshold=.3).picks:
            rows.append((f.stem, t0.isoformat()[:23], round((p.peak_time - t0) * 100),
                         p.peak_time.datetime.isoformat(timespec='milliseconds'),
                         round(float(p.peak_value), 3), p.phase, f.name))
    cols = 'station_id begin_time phase_index phase_time phase_score phase_type file_name'.split()
    return pd.DataFrame(rows, columns=cols)


def pyocto_associator():
    import pyocto
    stations = pd.DataFrame({'id': DF_PROX.cod, 'latitude': DF_PROX.latitud.astype(float),
                             'longitude': DF_PROX.longitud.astype(float),
                             'elevation': DF_PROX.altitud.astype(float)}).drop_duplicates('id')
    model = pyocto.VelocityModel0D(p_velocity=4.0, s_velocity=4.0 / 1.78, tolerance=1.0,
                                   association_cutoff_distance=None)
    a = pyocto.OctoAssociator.from_area(lat=(-39.75, -39.10), lon=(-72.35, -71.50), zlim=(-3, 25), time_before=20,
                                        velocity_model=model, n_picks=3, n_p_picks=2, n_s_picks=0,
                                        n_p_and_s_picks=0)
    a.transform_stations(stations)
    return a, stations


def associate_pyocto(q, associator, stations):
    """Writes the P picks of each PyOcto event in the format of association1."""
    q = q[(q.phase_index > 1000) & q.file_name.str[:4].isin(DF_PROX.cod)].reset_index(drop=True)
    if len(q) < 3:
        return False
    x = pd.DataFrame({'station': q.file_name.str[:4], 'phase': q.phase_type,
                      'time': (pd.to_datetime(q.phase_time) - pd.Timestamp(0)).dt.total_seconds()})
    events, assignments = associator.associate(x, stations)
    rows = []
    for i, h in assignments.groupby('event_idx') if len(events) else []:
        z = q.loc[h.pick_idx]
        z = z[z.phase_type == 'P'].sort_values('phase_score', ascending=False).drop_duplicates('station_id').sort_index()
        if len(z) >= 2:
            rows.append(z.assign(sta=z.file_name.str[:4], ev=i,
                                 ev_name=V + '_' + str(z.phase_time.min()).replace(':', '-')))
    if rows:
        pd.concat(rows).to_csv(CLUSTERS)
    return bool(rows)


def run_chain(ini, fin, cfg, q, octo):
    """Association to removal of duplicates. Returns False if nothing was associated."""
    shutil.rmtree(EVS, ignore_errors=True)
    q = q[q.phase_score >= cfg.get('threshold', prm['min_p_prob'])] if len(q) else q
    if not len(q):
        return False
    q.to_csv(PICKS, index=False)
    if not (associate_pyocto(q, *octo) if cfg.get('pyocto')
            else P.association1(DF_PROX, cfg.get('bandwidth', prm['clustersecs']), prm['minpev'], V)):
        return False
    vserror, band = cfg.get('vserror', prm['vserror']), (prm['freqminamp'], prm['freqmaxamp'])
    P.saveEv1(prm['minsta'], prm['t_trim_antes'], prm['t_trim_desp'], prm['post_event_time'], V, *band)
    P.loc1(ini, fin, V, prm['minploc1'], prm['vpvs'], prm['minstaloc'], ml)
    P.searchProximalS(V, ini, fin, prm['minploc1'], prm['vpvs'], vserror, *band, prm['max_sp_secs'])
    P.loc2(ini, fin, V, prm['minstaloc'], prm['vpvs'], 'proximal', ml)
    if distal:
        P.searchExtended(ini, fin, V, DF_DIST, prm['minploc1'], prm['vp'], prm['vpvs'], vserror, *band, DF_PROX,
                         prm['maxtimeextendedp'], volcano.blacklist_amp.split(','), proximal)
        P.loc2(ini, fin, V, prm['minstaloc'], prm['vpvs'], 'extended', ml)
    P.removeDuplicates(ini, fin, V)
    return True


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('--blocks', required=True)
    a.add_argument('--db', default='tests.sqlite')
    a.add_argument('--only', default=','.join(CONFIGS), help='configurations to run, separated by commas')
    a.add_argument('--block-min', type=int, default=60)
    a.add_argument('--margin-s', type=int, default=64)
    a.add_argument('--waveforms', help='folder with <station>.mseed files')
    args = a.parse_args()
    configs = {k: CONFIGS[k] for k in args.only.split(',')}
    pickers = {c.get('picker', 'phasenet') for c in configs.values()}
    eqt = None
    if 'eqt' in pickers:
        import seisbench.models as sbm
        eqt = sbm.EQTransformer.from_pretrained('original')
        eqt.eval()
    octo = pyocto_associator() if any(c.get('pyocto') for c in configs.values()) else None

    c = B.abrir(args.db)
    runs = {k: B.corrida(c, k, code_version(), json.dumps(x)) for k, x in configs.items()}
    for i in open(args.blocks).read().split():
        done = {r[0] for r in c.execute("select corrida_id from bloque where ini=? and estado='ok'", (i,))}
        left = [k for k in configs if runs[k] not in done]
        if not left:
            continue
        t = datetime.fromisoformat(i)
        f = (t + timedelta(minutes=args.block_min)).isoformat()
        ini = (t - timedelta(seconds=args.margin_s)).isoformat()
        fin = (t + timedelta(minutes=args.block_min, seconds=args.margin_s)).isoformat()
        P.clearMseedFolder(True, V)
        if args.waveforms:
            for cod in DF_ALL.cod.unique():
                if os.path.isfile(f'{args.waveforms}/{cod}.mseed'):
                    shutil.copy(f'{args.waveforms}/{cod}.mseed', MSEED)
        else:
            P.getWaves(ini, fin, DF_ALL, settings.port, settings.max_workers, settings.debug, V, None,
                       timeout=settings.waveform_timeout_secs)
        picks = {'phasenet': pick_phasenet()}
        if eqt is not None:
            picks['eqt'] = pick_eqt(eqt)
        for k in sorted(left, key=lambda k: configs[k].get('picker') == 'shifted'):  # it changes the files: last
            cfg, clock = configs[k], time.time()
            if cfg.get('picker') == 'shifted':
                for m in MSEED.glob('*.mseed'):
                    st = read(str(m))
                    st.trim(UTCDateTime(ini) + 30)
                    if len(st):
                        st.write(str(m), format='MSEED')
                    else:
                        m.unlink()
                picks['shifted'] = pick_phasenet()
            names = []
            if run_chain(ini, fin, cfg, picks[cfg.get('picker', 'phasenet')], octo):
                first_p = lambda n: n.split('_')[1][:13] + ':' + n.split('_')[1][14:16] + ':' + n.split('_')[1][17:]
                names = [n for n in sorted(set(get_eventos(ini, fin, V)[1])) if i <= first_p(n) < f]
            located = sum(os.path.isfile(f"{EVS}/evs_quakeml/{n.split('_')[1][:4]}/{n.split('_')[1][5:7]}/{n}.qml")
                          for n in names)
            B.guardar_bloque(c, runs[k], dict(ini=i, fin=f, estado='ok', n_detectados=len(names), n_localizados=located,
                                              segundos=round(time.time() - clock, 1)), EVS, names, None)
            print('BLOCK', i, k, 'detected', len(names), 'located', located, flush=True)


if __name__ == '__main__':
    np.random.seed(0)
    main()
