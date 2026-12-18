"""Step 59. Fibre shift toward SiPM (2026-12-01): every fibre moved d = 0/10/20/25/30 mm toward its SiPM (far-end extension
40-d mm; bend start and SiPM move with it, crossing region fixed). Otherwise identical to step 56
(trigger 80 mm, fibre 160 mm straight-line fan-out, G4_Galactic).
Per shift: rates vs data, 16 patterns, and per-plane split by active-region crossing (as step 58).
Only campaigns with validated tasks are compared. All use the same step 17 light fractions.
Output: results/59_fibre_shift/summary.json
"""
import json
import sys
import numpy as np
import simdata
from config import REPO, RESULTS
from inputs import campaign_jobs
from simdata import criterion, load_data, load_sim, sim_q

OUT = RESULTS / '59_fibre_shift'
OUT.mkdir(parents=True, exist_ok=True)
NAMES = ['MID3', 'MID13', 'MID5', 'MID7']
BR = ['h1y', 'h1x', 'h2y', 'h2x']                     # simdata.MAP: MID3<-h1y, MID13<-h1x, MID5<-h2y, MID7<-h2x
W = 1 << np.arange(4)
K = 20
SHIFTS = {0: 'run16240_full_straight_20261130', 10: 'run16240_fibre_shift10_20261201',
          20: 'run16240_fibre_shift20_20261201', 25: 'run16240_fibre_shift25_20261201', 30: 'run16240_fibre_shift30_20261201'}
CAMP = {d: c for d, c in SHIFTS.items() if campaign_jobs(c, required=False)}
if not CAMP:
    raise SystemExit(f"No PASS tasks under {REPO / 'runs'} for any of {', '.join(SHIFTS.values())}. "
                     "Set DRC_REPO to the repository containing the validated campaigns.")
for d, c in SHIFTS.items():
    if d not in CAMP:
        print(f'Skipping {d} mm ({c}): no PASS tasks.', file=sys.stderr)

T, USE, SPE, F = criterion()
QS, pmt, R, noise_pool = load_data(USE)
Dd = ((QS[pmt] > T[None]) & USE[None]).any(2)
nd = len(Dd)
dpat = np.bincount(Dd @ W, minlength=16) / nd


def label(k):
    return '+'.join(NAMES[i] for i in range(4) if k >> i & 1) or 'none'


def agg(v, cnt):
    r = dict(H1=v[[k for k in range(16) if k & 3 == 3]].sum(), H2=v[[k for k in range(16) if k & 12 == 12]].sum(), four=v[15], none=v[0])
    r.update({f'plane_{NAMES[i]}': v[[k for k in range(16) if k >> i & 1]].sum() for i in range(4)})
    return {k: dict(value=round(100 * float(x), 1), err=round(100 * float(np.sqrt(x * (1 - x) / cnt)), 1)) for k, x in r.items()}


out = dict(n_data=nd, data=agg(dpat, nd), shifts={})
data_patterns = {label(k): round(100 * float(dpat[k]), 1) for k in range(16)}
for d, camp in CAMP.items():
    simdata.CAMPAIGNS = [camp]
    rng = np.random.default_rng(16240059)
    Pd, Gd, E = load_sim([f'{b}_photons_produced_active' for b in BR])
    n = len(Pd)
    pat = np.zeros((n, 16)); hit = np.zeros((n, 4))
    for _ in range(K):
        pl = ((sim_q(Pd, Gd, SPE, R, noise_pool, F, rng) > T[None]) & USE[None]).any(2)
        pat[np.arange(n), pl @ W] += 1; hit += pl
    pat /= K; hit /= K
    spat = pat.mean(0)
    split = {}
    for i, (nm, b) in enumerate(zip(NAMES, BR)):
        a = E[f'{b}_photons_produced_active'] > 0
        split[nm] = dict(active_crossed=round(100 * a.mean(), 1), from_active=round(100 * (hit[:, i] * a).mean(), 1),
                         from_outside=round(100 * (hit[:, i] * ~a).mean(), 1))
    out['shifts'][d] = dict(campaign=camp, n_sim=n, sim=agg(spat, n), split=split,
                            patterns={label(k): dict(sim=round(100 * float(spat[k]), 1), data=data_patterns[label(k)]) for k in range(16)})

(OUT / 'summary.json').write_text(json.dumps(out, indent=1) + '\n')
keys = ['none', 'H1', 'H2', 'four'] + [f'plane_{x}' for x in NAMES]
print(f'{"":12s}' + ''.join(f'{f"d={d}":>14s}' for d in CAMP) + f'{"data":>14s}')
for k in keys:
    print(f'{k:12s}' + ''.join(f'{out["shifts"][d]["sim"][k]["value"]:9.1f}±{out["shifts"][d]["sim"][k]["err"]:<4}' for d in CAMP)
          + f'{out["data"][k]["value"]:9.1f}±{out["data"][k]["err"]}')
for nm in NAMES:
    print(f'{nm:6s} from outside active: ' + '  '.join(f'd={d}: {out["shifts"][d]["split"][nm]["from_outside"]}' for d in CAMP))
for lab in ('MID7', 'MID13', 'MID13+MID7', 'MID5+MID7'):
    print(f'{lab:12s}' + ''.join(f'{out["shifts"][d]["patterns"][lab]["sim"]:14.1f}' for d in CAMP) + f'{data_patterns[lab]:14.1f}')
print('n_sim', {d: out['shifts'][d]['n_sim'] for d in CAMP})
