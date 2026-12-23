"""Base SQLite local con los resultados de process_period.py.

corrida: una fila por configuración (umbral, estaciones, versión del código).
bloque:  una fila por ventana procesada.
evento:  cada evento detectado, localizado o no, sin filtros de calidad.
fase:    lecturas de fases asociadas a cada evento, con residuo y peso de NLL.
pick:    todas las detecciones de PhaseNet con probabilidad >= 0,1.
Profundidades en km bajo el nivel del mar; tiempos en UTC (ISO).
"""
import os, sqlite3
import pandas as pd
from obspy import read_events

ESQUEMA = """
create table if not exists corrida(id integer primary key, etiqueta text unique, creada text default current_timestamp,
  version text, config text);
create table if not exists bloque(corrida_id int, ini text, fin text, estado text, error text, segundos real,
  n_detectados int, n_localizados int, proximales text, tiempos text, primary key(corrida_id, ini));
create table if not exists evento(id integer primary key, corrida_id int, bloque_ini text, nombre text, primera_p text,
  origen text, lat real, lon real, prof_km real, erh_max_km real, erh_min_km real, erz_km real, gap real, rms real,
  n_est int, n_fases_usadas int, n_p int, n_s int, ml real, n_ml int, unique(corrida_id, nombre));
create table if not exists fase(evento_id int, estacion text, fase text, tiempo text, prob real, residuo real, peso real,
  dist_km real, ml_est real);
create table if not exists pick(corrida_id int, bloque_ini text, estacion text, fase text, tiempo text, prob real);
create index if not exists ix_fase on fase(evento_id);
create index if not exists ix_evento on evento(corrida_id, origen);
create index if not exists ix_pick on pick(corrida_id, bloque_ini);
"""

def abrir(ruta):
    c = sqlite3.connect(ruta, timeout=60)
    c.execute('pragma journal_mode=wal'); c.executescript(ESQUEMA); return c

def corrida(c, etiqueta, version, config):
    r = c.execute('select id, version, config from corrida where etiqueta=?', (etiqueta,)).fetchone()
    if r:
        if (r[1], r[2]) != (version, config):
            raise SystemExit(f'La corrida "{etiqueta}" ya existe con otra versión o configuración: usar otra etiqueta')
        return r[0]
    i = c.execute('insert into corrida(etiqueta,version,config) values(?,?,?)', (etiqueta, version, config)).lastrowid
    c.commit(); return i

def _n(x): return None if x is None or pd.isna(x) else float(x)
def _t(x): return None if x is None or pd.isna(x) else pd.Timestamp(x).tz_localize(None).isoformat(timespec='milliseconds')

def _evento(c, cid, ini, base, nombre):
    y, m = nombre.split('_')[1][:4], nombre.split('_')[1][5:7]
    d = pd.read_pickle(f'{base}/evs_detect/{y}/{m}/{nombre}.pkl')
    f = {'n_p': int(d.tiempoP.notna().sum()), 'n_s': int(d.tiempoS.notna().sum()), 'primera_p': _t(d.tiempoP.dropna().min())}
    arr, mls = {}, {}
    q = f'{base}/evs_quakeml/{y}/{m}/{nombre}.qml'
    if os.path.isfile(q):
        e = read_events(q)[0]; o = e.origins[0]; u, k = o.origin_uncertainty, o.quality
        f.update(origen=o.time.datetime.isoformat(timespec='milliseconds'), lat=o.latitude, lon=o.longitude, prof_km=o.depth / 1000,
                 erh_max_km=u.max_horizontal_uncertainty / 1000, erh_min_km=u.min_horizontal_uncertainty / 1000,
                 erz_km=o.depth_errors.uncertainty / 1000, gap=k.azimuthal_gap, rms=k.standard_error,
                 n_est=k.used_station_count, n_fases_usadas=k.used_phase_count)
        if e.magnitudes: f['ml'] = _n(e.magnitudes[0].mag)
        mls = {x.waveform_id.station_code: x.mag for x in e.station_magnitudes}; f['n_ml'] = len(mls)
        pk = {p.resource_id: p for p in e.picks}
        for a in o.arrivals:
            p = pk.get(a.pick_id)
            if p: arr[(p.waveform_id.station_code, a.phase[0])] = (_n(a.time_residual), _n(a.time_weight), _n(a.distance and a.distance * 111.195))
    f.update(corrida_id=cid, bloque_ini=ini, nombre=nombre)
    i = c.execute(f"insert into evento({','.join(f)}) values({','.join('?' * len(f))})", list(f.values())).lastrowid
    for _, r in d.iterrows():
        for fase, t, p in (('P', r.tiempoP, r.P_phase_score), ('S', r.tiempoS, r.S_phase_score)):
            if pd.notna(t):
                c.execute('insert into fase values(?,?,?,?,?,?,?,?,?)', (i, r.sta, fase, _t(t), _n(p), *arr.get((r.sta, fase), (None,) * 3), mls.get(r.sta)))

def guardar_bloque(c, cid, reg, base, nombres, picks):
    """Reemplaza el bloque completo en una sola transacción."""
    ini = reg['ini']
    with c:
        c.execute('delete from fase where evento_id in (select id from evento where corrida_id=? and bloque_ini=?)', (cid, ini))
        for t in ('evento', 'pick'): c.execute(f'delete from {t} where corrida_id=? and bloque_ini=?', (cid, ini))
        for n in nombres: _evento(c, cid, ini, base, n)
        if picks is not None and len(picks):
            picks = picks[(picks.phase_time.str[:23] >= ini) & (picks.phase_time.str[:23] < reg['fin'])]
            c.executemany('insert into pick values(?,?,?,?,?,?)',
                          [(cid, ini, r.file_name[:4], r.phase_type, r.phase_time[:23], float(r.phase_score)) for r in picks.itertuples()])
        c.execute('insert or replace into bloque values(?,?,?,?,?,?,?,?,?,?)',
                  [cid] + [reg.get(k) for k in ('ini', 'fin', 'estado', 'error', 'segundos', 'n_detectados', 'n_localizados', 'proximales', 'tiempos')])
