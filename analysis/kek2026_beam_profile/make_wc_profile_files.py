#!/usr/bin/env python3
"""Measured beam-profile files for the beamtest generator (/hodo/beamProfileFile).

For every energy of data/beamtest/kek2026_wc_beam_sigma.csv: the WC (x, y) of the runs listed there,
same event selection as plot_profile.py (finite leading edges, WC edge after the window start, t > 5 ns),
each scan shifted by its own Gaussian-fit mean (profile_summary.csv) so the beam core sits on the
trigger crossing (0, 0) as in the Gaussian campaign; the shape (flat top, tails, x-y correlation) is kept.
Limit: the DRS window only records about -13 < Y_raw < +26 mm and events whose WC edge precedes the window
are dropped, so far tails are missing (these events would not fire the 10 x 10 mm trigger crossing).
Usage: make_wc_profile_files.py --npz DIR --summary profile_summary.csv --out data/beamtest/wc_profile"""
import argparse, csv
from pathlib import Path
import numpy as np

T_MIN = 5.0
SCAN_A = set(range(14222, 14240)); SCAN_B = set(range(14039, 14058))
ap = argparse.ArgumentParser()
ap.add_argument('--npz', type=Path, required=True); ap.add_argument('--summary', type=Path, required=True)
ap.add_argument('--table', type=Path, default=Path(__file__).resolve().parents[2] / 'data/beamtest/kek2026_wc_beam_sigma.csv')
ap.add_argument('--out', type=Path, required=True)
a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
summ = {(r['scan'], float(r['energy_GeV'])): r for r in csv.DictReader(open(a.summary))}
table = [r for r in csv.DictReader(l for l in a.table.read_text().splitlines() if not l.startswith('#'))]
for t in table:
    e = float(t['energy_gev']); xs, ys, used = [], [], []
    for run in map(int, t['runs'].split()):
        f = a.npz / f'wc_{run}.npz'
        if not f.exists(): continue
        scan = 'A' if run in SCAN_A else 'B'
        s = summ[(scan, e)]
        d = np.load(f)
        ok = np.isfinite(d['tx']) & np.isfinite(d['ty']) & np.isfinite(d['tn']) & (d['tx'] > T_MIN) & (d['ty'] > T_MIN)
        xs.append(d['x'][ok] - float(s['x_mean'])); ys.append(d['y'][ok] - float(s['y_mean'])); used.append(f'{run}({scan})')
    x, y = np.concatenate(xs), np.concatenate(ys)
    out = a.out / f'E{e:g}GeV.txt'
    hdr = (f'KEK 2026 May WC beam profile, {e:g} GeV e-, runs {" ".join(used)}; x y in mm, centred on the per-scan Gaussian mean\n'
           f'rows {len(x)}  std x {x.std():.3f}  std y {y.std():.3f}  table sigma x {t["sigma_x_mm"]} y {t["sigma_y_mm"]}')
    np.savetxt(out, np.c_[x, y], fmt='%.3f', header=hdr)
    inside = ((np.abs(x) < 5) & (np.abs(y) < 5)).mean()
    print(f'{e:>4} GeV rows {len(x):6d}  runs {" ".join(used):28s} std x {x.std():5.2f} y {y.std():5.2f}  in 10x10 crossing {100*inside:5.1f}%')
