#!/usr/bin/env python3
"""Processes a period in blocks and stores the results in a local SQLite file.

This is the program used for the catalog of the paper: 60-minute blocks with
64 s of extra data on each side. An event is kept only by the block that
contains its first P arrival. Finished blocks are skipped, so a run can be
stopped and started again with the same --label.

    python process_period.py --label run1 --ini 2023-01-01T00:00:00 --fin 2023-02-01T00:00:00

Use --waveforms to read <station>.mseed files from a folder instead of the server.
"""
import argparse
import hashlib
import json
import os
import shutil
import time
import traceback
from datetime import datetime, timedelta
from pathlib import Path

import pandas as pd

import lib.pipeline as P
from lib import base_local as B
from lib.config import load_config, snapshot
from lib.paths import volcano_dir, volcano_file
from lib.utils import get_eventos


def code_version():
    """SHA-1 of the program files, stored with the run to identify the code."""
    h = hashlib.sha1()
    for f in sorted(Path('lib').glob('*.py')) + [Path(__file__)]:
        h.update(f.read_bytes())
    return h.hexdigest()


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('--label', required=True, help='name of the run in the database')
    a.add_argument('--ini', required=True)
    a.add_argument('--fin', required=True)
    a.add_argument('--block-min', type=int, default=60)
    a.add_argument('--margin-s', type=int, default=64,
                   help='extra data on each side of the block; a multiple of 2.56 s, the PhaseNet subsampling step')
    a.add_argument('--part', default='0/1', help='k/n: processes only the days whose index %% n == k')
    a.add_argument('--db', default='results.sqlite')
    a.add_argument('--waveforms', help='folder with <station>.mseed files')
    args = a.parse_args()

    volcano, settings = load_config()
    V = volcano.nombre_db
    volcano.make_figures = False
    k, n = map(int, args.part.split('/'))
    margin = timedelta(seconds=args.margin_s)

    # Keeps the PhaseNet picks above the common floor (0.1), before the threshold is applied.
    raw_picks = volcano_file(V, 'results', 'picks_floor.csv')
    apply_threshold = P.filter_picks

    def filter_and_copy(name, p, s):
        src = volcano_file(name, 'results', 'picks.csv')
        if os.path.isfile(src):
            shutil.copy(src, raw_picks)
        apply_threshold(name, p, s)
    P.filter_picks = filter_and_copy

    c = B.abrir(args.db)
    config = json.dumps(snapshot(volcano, settings, block_min=args.block_min, margin_s=args.margin_s), sort_keys=True)
    run = B.corrida(c, args.label, code_version(), config)
    done = {r[0] for r in c.execute("select ini from bloque where corrida_id=? and estado='ok'", (run,))}
    evs = volcano_dir(V, 'evs')

    t, end = datetime.fromisoformat(args.ini), datetime.fromisoformat(args.fin)
    while t < end:
        t2 = min(t + timedelta(minutes=args.block_min), end)
        i, f, day = t.isoformat(), t2.isoformat(), t.toordinal()
        t0_b, t1_b = (t - margin).isoformat(), (t2 + margin).isoformat()
        t = t2
        if i in done or day % n != k:
            continue
        # Each block starts clean: final results are in SQLite, not in data/.
        shutil.rmtree(evs, ignore_errors=True)
        if os.path.isfile(raw_picks):
            os.remove(raw_picks)
        clock = time.time()
        names, picks = [], None
        try:
            r = P.run_pipeline(volcano, settings, t0_b, t1_b, waveforms_dir=args.waveforms)
            # The name of an event contains the time of its first proximal P arrival.
            first_p = lambda x: x.split('_')[1][:13] + ':' + x.split('_')[1][14:16] + ':' + x.split('_')[1][17:]
            names = [x for x in sorted(set(get_eventos(t0_b, t1_b, V)[1])) if i <= first_p(x) < f]
            located = [x for x in names if os.path.isfile(
                f"{evs}/evs_quakeml/{x.split('_')[1][:4]}/{x.split('_')[1][5:7]}/{x}.qml")]
            picks = pd.read_csv(raw_picks) if os.path.isfile(raw_picks) else None
            reg = dict(ini=i, fin=f, estado='ok', n_detectados=len(names), n_localizados=len(located),
                       proximales=','.join(r['efectivos']['proximales_con_traza']),
                       tiempos=json.dumps({x: round(y, 2) for x, y in r['timings'].items()}))
        except Exception as e:
            names, picks = [], None
            reg = dict(ini=i, fin=f, estado='error',
                       error=f'{type(e).__name__}: {e}\n{traceback.format_exc()[-1500:]}')
        reg['segundos'] = round(time.time() - clock, 1)
        B.guardar_bloque(c, run, reg, evs, names, picks)
        print('BLOCK', i, reg['estado'], 'detected', reg.get('n_detectados'), 'located', reg.get('n_localizados'),
              f"{reg['segundos']} s", (reg.get('error') or '')[:200], flush=True)


if __name__ == '__main__':
    main()
