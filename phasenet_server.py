#!/usr/bin/env python3
"""
Servidor persistente de PhaseNet.
Carga el modelo una sola vez y responde a llamadas del pipeline via archivos trigger/done.

Protocolo (ver lib/run_phasenet.py, que es el otro extremo):
- El cliente escribe el nombre del volcan en phasenet.trigger.tmp y lo
  renombra a phasenet.trigger (os.replace, atomico): el servidor nunca ve un
  trigger a medio escribir. Antes el cliente lo creaba con open('w') y lo
  llenaba despues, y el servidor a veces lo leia vacio, fallaba y escribia el
  DONE igual -- el cliente lo tomaba como exito sin picks.
- El DONE lleva en la primera linea la identidad del trigger que lo origino
  (inodo:mtime_ns, que os.replace conserva) y, si la prediccion fallo, una
  segunda linea 'ERROR ...'. Asi el cliente descarta un DONE tardio de un
  pedido anterior y se entera de los errores en vez de seguir sin picks.
"""
import os
import sys
import threading
import time
import numpy as np
import pandas as pd
import tensorflow as tf

sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'PhaseNet/phasenet'))
from data_reader import DataReader_pred
from model import ModelConfig, UNet
from postprocess import extract_picks

from lib.paths import volcano_dir, volcano_file, PHASENET_HEARTBEAT, PHASENET_PIDFILE
from lib.constants import PHASENET_MODEL_DIR, PHASENET_PISO_P_PROB, PHASENET_PISO_S_PROB

tf.compat.v1.disable_eager_execution()
tf.compat.v1.logging.set_verbosity(tf.compat.v1.logging.ERROR)

TRIGGER  = 'phasenet.trigger'
DONE     = 'phasenet.done'
MODEL_DIR = PHASENET_MODEL_DIR
HEARTBEAT_EVERY = 5  # segundos
POLL_SECS = 0.02
# Estaciones por sess.run. Solo se juntan trazas del mismo largo (la UNet es
# convolucional, cada muestra se procesa independiente: el batch no cambia
# los picks, solo reparte mejor el trabajo en la CPU).
BATCH_SIZE = 8


class _PickConfig:
    min_p_prob = PHASENET_PISO_P_PROB
    min_s_prob = PHASENET_PISO_S_PROB
    mpd = 50
    amplitude = False
    pre_sec = 1
    post_sec = 4


def load_weights_to_numpy(model_dir):
    """Carga los pesos del checkpoint una sola vez y los devuelve como dict numpy."""
    g = tf.compat.v1.Graph()
    with g.as_default():
        config = ModelConfig(X_shape=[3000, 1, 3])
        model = UNet(config=config, input_batch=None, mode='pred')
        saver = tf.compat.v1.train.Saver(tf.compat.v1.global_variables(), max_to_keep=1)
        sess_cfg = tf.compat.v1.ConfigProto()
        sess_cfg.gpu_options.allow_growth = True
        with tf.compat.v1.Session(config=sess_cfg) as sess:
            sess.run(tf.compat.v1.global_variables_initializer())
            checkpoint = tf.train.latest_checkpoint(model_dir)
            saver.restore(sess, checkpoint)
            weights = {v.name: sess.run(v) for v in tf.compat.v1.global_variables()}
    return weights


class Predictor:
    """Grafo y sesion de TF armados UNA vez, con la entrada como placeholder.

    Antes cada pedido construia un tf.Graph nuevo (DataReader + Dataset +
    UNet + Session + asignar los pesos): ~3,5 s fijos por volcan, contra
    ~0,15 s por estacion de inferencia real.
    """

    def __init__(self, weights, batch_size=BATCH_SIZE):
        self.batch_size = batch_size
        self.graph = tf.compat.v1.Graph()
        with self.graph.as_default():
            self.model = UNet(config=ModelConfig(X_shape=[3000, 1, 3]), input_batch=None, mode='pred')
            sess_cfg = tf.compat.v1.ConfigProto()
            sess_cfg.gpu_options.allow_growth = True
            self.sess = tf.compat.v1.Session(graph=self.graph, config=sess_cfg)
            self.sess.run(tf.compat.v1.global_variables_initializer())
            self.sess.run([
                tf.compat.v1.assign(v, weights[v.name])
                for v in tf.compat.v1.global_variables()
                if v.name in weights
            ])
        self.graph.finalize()

    def predict(self, fname_csv, data_dir, result_dir):
        """Mismo resultado que el predict.py de PhaseNet con batch_size=1:
        escribe result_dir/picks.csv (o nada si no hubo picks)."""
        reader = DataReader_pred(
            format='mseed',
            data_dir=data_dir,
            data_list=fname_csv,
            amplitude=False,
            highpass_filter=0.0,
        )
        samples = [reader[i] for i in range(reader.num_data)]  # (sample, fname, t0, station_id)

        por_largo = {}
        for i, s in enumerate(samples):
            por_largo.setdefault(s[0].shape, []).append(i)

        picks_por_muestra = {}
        for idxs in por_largo.values():
            for k in range(0, len(idxs), self.batch_size):
                lote = idxs[k:k + self.batch_size]
                X = np.stack([samples[i][0] for i in lote]).astype(np.float32)
                preds = self.sess.run(
                    self.model.preds,
                    feed_dict={self.model.X: X, self.model.drop_rate: 0, self.model.is_training: False},
                )
                for j, i in enumerate(lote):
                    _, fname, t0, station_id = samples[i]
                    picks_por_muestra[i] = extract_picks(
                        preds=preds[j:j + 1],
                        file_names=[fname],
                        station_ids=[station_id],
                        begin_times=[t0],
                        config=_PickConfig(),
                        waveforms=None,
                        use_amplitude=False,
                        dt=1.0 / 100,
                    )

        # En el orden de fname.csv, como salian antes (association1 depende del orden)
        picks = [p for i in sorted(picks_por_muestra) for p in picks_por_muestra[i]]

        os.makedirs(result_dir, exist_ok=True)
        if picks:
            df = pd.DataFrame(picks)
            cols = ['station_id', 'begin_time', 'phase_index', 'phase_time',
                    'phase_score', 'phase_type', 'file_name']
            df[cols].to_csv(os.path.join(result_dir, 'picks.csv'), index=False)
            print(f"PhaseNet: {len(df[df.phase_type=='P'])} P  {len(df[df.phase_type=='S'])} S", flush=True)
        else:
            print('PhaseNet: 0 picks', flush=True)


def _write_heartbeat():
    with open(PHASENET_HEARTBEAT, 'w') as f:
        f.write(str(time.time()))


def _heartbeat_loop():
    # En un thread aparte: si solo se escribiera entre pedidos, una prediccion
    # larga (reprocesamiento de bloques de 60 min) dejaba el latido viejo y el
    # cliente (lib/run_phasenet.py) lo tomaria como servidor caido.
    while True:
        try:
            _write_heartbeat()
        except OSError as e:
            print(f'No se pudo escribir el heartbeat: {e}', flush=True)
        time.sleep(HEARTBEAT_EVERY)


def _write_done(contenido):
    tmp = DONE + '.tmp'
    with open(tmp, 'w') as f:
        f.write(contenido)
    os.replace(tmp, DONE)


def _leer_trigger():
    """(volcan, token) del trigger pendiente, o None si desaparecio."""
    try:
        st = os.stat(TRIGGER)
        with open(TRIGGER) as fp:
            volcano = fp.read().strip()
    except FileNotFoundError:
        return None
    return volcano, f'{st.st_ino}:{st.st_mtime_ns}'


if __name__ == '__main__':
    with open(PHASENET_PIDFILE, 'w') as f:
        f.write(str(os.getpid()))

    print('Cargando modelo PhaseNet...', flush=True)
    predictor = Predictor(load_weights_to_numpy(MODEL_DIR))
    print(f'Modelo listo (batch {predictor.batch_size}). Servidor en espera.', flush=True)

    # Señal de que el servidor está listo
    open(DONE, 'w').close()
    threading.Thread(target=_heartbeat_loop, daemon=True).start()

    while True:
        if os.path.exists(TRIGGER):
            pedido = _leer_trigger()
            if pedido is not None:
                volcano, token = pedido
                os.remove(TRIGGER)
                if not volcano:
                    # No deberia pasar con el trigger atomico; si pasa, no
                    # se responde: el cliente que lo escribio espera su DONE
                    # y falla por timeout con un error visible.
                    print('Trigger vacio, se ignora', flush=True)
                else:
                    if os.path.exists(DONE):
                        os.remove(DONE)
                    error = ''
                    try:
                        predictor.predict(
                            fname_csv=volcano_file(volcano, 'fname.csv'),
                            data_dir=volcano_dir(volcano, 'mseed'),
                            result_dir=volcano_dir(volcano, 'results'),
                        )
                    except Exception as e:
                        error = f'{type(e).__name__}: {e}'.replace('\n', ' ')
                        print(f'Error PhaseNet ({volcano}): {error}', flush=True)
                    _write_done(token + ('\nERROR ' + error if error else ''))

        time.sleep(POLL_SECS)
