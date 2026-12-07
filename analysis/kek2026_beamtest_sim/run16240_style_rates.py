#!/usr/bin/env python3
"""Beamtest campaign hit rates the Run 16240 way (analysis/run16240/code/simdata.py):
plane mapping MID3=H1Y, MID13=H1X, MID5=H2Y, MID7=H2X (MID13/MID7 mirrored), noiseless signal -> data-like Q,
p.e. thinned with the light fraction f per plane, real Run 16240 noise, per-channel data thresholds.
Also splits each plane's misses into 'gap' (primary crosses no fibre core) and 'light'.
Usage: source analysis/run16240/code/setup_env.sh
       run16240_style_rates.py CAMPAIGN --results RUN16240_RESULTS_DIR --out DIR [--overlays 4]"""
import argparse, collections, csv, json, sys
from pathlib import Path
import numpy as np, uproot

ap = argparse.ArgumentParser()
ap.add_argument('campaign', type=Path); ap.add_argument('--results', type=Path, required=True)
ap.add_argument('--out', type=Path, required=True); ap.add_argument('--overlays', type=int, default=4)
ap.add_argument('--f-summary', type=Path, default=None, help='f summary.json (default: RESULTS/17_light_yield_f/summary.json)')
a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'run16240' / 'code'))
import simdata  # noqa: E402
simdata.RESULTS = a.results
MIDS = simdata.MIDS
LAB = {3: 'H1Y', 13: 'H1X', 5: 'H2Y', 7: 'H2X'}
# core-track branch of the simulated plane feeding each data MID (sim plane 1,0,3,2 = mid9, mid1, mid13, mid15)
TRK = ['mid9_primary_core_track_mm', 'mid1_primary_core_track_mm', 'mid13_primary_core_track_mm', 'mid15_primary_core_track_mm']

T, USE, SPE, F = simdata.criterion()
FSUM = a.f_summary or (a.results / '17_light_yield_f/summary.json')
if a.f_summary:
    F = np.array([json.loads(FSUM.read_text())['f_per_plane'][f'MID{m}']['f'] for m in MIDS])
QS, pmt, R, noise_pool = simdata.load_data(USE)
print('f source', FSUM, 'f per plane', dict(zip(MIDS, F)), 'noise pool', len(noise_pool), flush=True)


def load_energy(d):
    P, G, E = [], [], collections.defaultdict(list)
    for v in sorted(d.glob('*/VALIDATION.json')):
        if json.loads(v.read_text()).get('status') != 'PASS': continue
        with uproot.open(v.parent / 'result.root') as f:
            ch = f['channels'].arrays(['event', 'plane', 'local_channel', 'noiseless_adc', 'gain_adc_per_pe'], library='np')
            ev = f['events'].arrays(['event', 't1', 't2', *TRK], library='np')
        o = np.lexsort((ch['local_channel'], ch['plane'], ch['event'])); n = len(o) // 128
        sel = (ev['t1'] > 0) & (ev['t2'] > 0)
        assert np.array_equal(ev['event'][sel], ch['event'][o].reshape(n, 128)[:, 0])
        P.append(ch['noiseless_adc'][o].reshape(n, 4, 32)); G.append(ch['gain_adc_per_pe'][o].reshape(n, 4, 32)[0])
        for b in TRK: E[b].append(ev[b][sel])
    Pl, Gl = np.concatenate(P), np.mean(G, 0)
    Pd = np.zeros_like(Pl); Gd = np.ones((4, 32))
    for i in range(4):
        sp = simdata.MAP['sim_plane'][i]; dq = simdata.daq_of_local(sp, simdata.MAP['mirror'][i])
        Pd[:, i, dq] = Pl[:, sp, :]; Gd[i, dq] = Gl[sp, :]
    core = np.stack([np.concatenate(E[b]) > 0 for b in TRK], 1)
    return Pd, Gd, core


rng = np.random.default_rng(20261203)
rows = []
for d in sorted(a.campaign.glob('E*GeV'), key=lambda p: float(p.name[1:-3])):
    Pd, Gd, core = load_energy(d)
    for tag, fv in (('f1', np.ones(4)), ('f_fit', F)):
        acc = collections.defaultdict(list)
        for _ in range(a.overlays):
            q = simdata.sim_q(Pd, Gd, SPE, R, noise_pool, fv, rng)
            pl = ((q > T[None]) & USE[None]).any(2)                 # event x plane (MID3, 13, 5, 7)
            h1, h2 = pl[:, 0] & pl[:, 1], pl[:, 2] & pl[:, 3]
            for i, m in enumerate(MIDS):
                acc[f'{LAB[m]}'].append(pl[:, i].mean())
                acc[f'{LAB[m]}_miss_gap'].append((~pl[:, i] & ~core[:, i]).mean())
                acc[f'{LAB[m]}_miss_light'].append((~pl[:, i] & core[:, i]).mean())
            acc['H1'].append(h1.mean()); acc['H2'].append(h2.mean()); acc['all_four'].append((h1 & h2).mean())
        row = dict(energy_gev=float(d.name[1:-3]), f=tag, events=len(Pd), **{k: 100 * float(np.mean(v)) for k, v in acc.items()})
        rows.append(row)
        print(f"{row['energy_gev']:>4} {tag:5} n={len(Pd)} " + ' '.join(f"{k}={row[k]:.2f}" for k in
              ('H1X', 'H1Y', 'H2X', 'H2Y', 'H1', 'H2', 'all_four', 'H2X_miss_gap', 'H2X_miss_light', 'H2Y_miss_gap', 'H2Y_miss_light')), flush=True)
with (a.out / 'run16240_style_rates.csv').open('w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader()
    w.writerows([{k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()} for r in rows])
