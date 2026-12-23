#!/usr/bin/env python3
"""Detects and locates events in one time window.

    python main.py --ini 2023-02-28T16:10:00 --fin 2023-02-28T16:40:00 --waveforms examples/waveform_30min
    python main.py --ini ... --fin ...        # waveforms from your own Earthworm/Winston server

Any parameter in lib/params.py can be changed for one run, e.g. --clustersecs 4.
Results are written to data/<volcano>/evs/.
"""
import argparse

from lib.config import load_config
from lib.params import OVERRIDABLE


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--ini', required=True, help='start, UTC, YYYY-MM-DDTHH:MM:SS')
    parser.add_argument('--fin', required=True, help='end, UTC, YYYY-MM-DDTHH:MM:SS')
    parser.add_argument('--waveforms', help='folder with <station>.mseed files; skips the download')
    for p in OVERRIDABLE:
        parser.add_argument(f'--{p.name}', type=p.type)
    args = parser.parse_args()

    volcano, settings = load_config()
    for p in OVERRIDABLE:
        if getattr(args, p.name) is not None:
            setattr(volcano, p.name, getattr(args, p.name))

    from lib.pipeline import run_pipeline
    result = run_pipeline(volcano, settings, args.ini, args.fin, waveforms_dir=args.waveforms)
    print(f"\nDetected events: {result['n_events_detected']}   located: {result['n_located']}")


if __name__ == '__main__':
    main()
