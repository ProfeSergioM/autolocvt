#!/usr/bin/env python3
"""One-to-one matching between an automatic run and a reference catalog.

Two passes: (1) located reference events, by origin time (tolerance 2 s);
(2) remaining reference events, by the P time at their reference station and
the first automatic P arrival (tolerance 3 s). Each pass maximizes the number
of pairs and then minimizes the total time difference (Hungarian algorithm).

The reference catalog is a CSV with the columns:
    p_time        UTC time of the P arrival at the reference station (ISO)
    origin_time   UTC origin time (ISO), empty if the event has no location
    located       optional, 1 if the event has a location (default: it has origin_time)

    python match_catalogs.py --label run1 --reference manual.csv
"""
import argparse

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

from select_catalog import read_run, selection


def seconds(s):
    return (pd.to_datetime(s, format='ISO8601', utc=True).dt.tz_localize(None) - pd.Timestamp(0)).dt.total_seconds()


def assign(a, b, tol):
    """One-to-one pairs (i, j) with |a-b| <= tol."""
    if not len(a) or not len(b):
        return []
    D = np.abs(np.asarray(a)[:, None] - np.asarray(b)[None, :])
    D[np.isnan(D)] = 1e9
    i, j = linear_sum_assignment(np.where(D <= tol, D, 1e6))
    return [(x, y) for x, y in zip(i, j) if D[x, y] <= tol]


def match(m, d, tol_origin=2., tol_p=3.):
    """Adds to m the column 'pair' (row of d, -1 without pair) and 'pass'."""
    m = m.assign(pair=-1, **{'pass': 0})
    a, b = m.index[m.t_o.notna()], d.index[d.t_o.notna()]
    for x, y in assign(m.t_o[a], d.t_o[b], tol_origin):
        m.loc[a[x], ['pair', 'pass']] = [b[y], 1]
    a, b = m.index[m.pair < 0], d.index[~d.index.isin(m.pair)]
    for x, y in assign(m.t_p[a], d.t_p[b], tol_p):
        m.loc[a[x], ['pair', 'pass']] = [b[y], 2]
    return m


def wilson(k, n, z=1.959964):
    """Percentage and 95% Wilson confidence interval."""
    if not n:
        return 'n = 0'
    p, q = k / n, 1 + z * z / n
    c, e = (p + z * z / 2 / n) / q, z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / q
    return f'{k}/{n} = {100 * p:.1f}% ({100 * (c - e):.1f}-{100 * (c + e):.1f})'


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('--db', default='results.sqlite')
    a.add_argument('--label', required=True)
    a.add_argument('--reference', required=True)
    a.add_argument('--max-gap', type=float, default=270.)
    a = a.parse_args()
    d = read_run(a.db, a.label)
    d['t_p'], d['t_o'] = seconds(d.primera_p), seconds(d.origen)
    m = pd.read_csv(a.reference)
    m['t_p'], m['t_o'] = seconds(m.p_time), seconds(m.origin_time)
    m, q = match(m, d), selection(d, max_gap=a.max_gap)
    selected = set(d.index[q])
    located = m.located == 1 if 'located' in m else m.t_o.notna()
    print('Located reference events recovered in the catalog:', wilson(int(m.pair[located].isin(selected).sum()), int(located.sum())))
    print('Catalog events with a reference counterpart:      ', wilson(len(selected & set(m.pair)), len(selected)))
