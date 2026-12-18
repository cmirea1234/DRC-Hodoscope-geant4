"""Step 56. Optional unshifted reference (0 mm) with straight-line fan-out (2026-11-30): trigger 10 x 80 x 5 mm, fibre
160 mm (100 mm straight ribbon, then 60 mm straight-line fan-out to the SiPM 4x8 grid, all planes spreading uniformly;
H2 empty pixels DAQ CH7/15/20 unchanged), world G4_Galactic. Campaign run16240_full_straight_20261130.
This comparison always uses the 0 mm campaign, independent of RUN16240_CAMPAIGNS.
The light fractions are those of the configured step 17 summary, with no refit here.
Output: results/56_full_straight/summary.json
"""
import json
import numpy as np
import simdata
from config import RESULTS
from simdata import criterion, load_data, load_sim, sim_q

simdata.CAMPAIGNS = ['run16240_full_straight_20261130']
OUT = RESULTS / '56_full_straight'
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(16240056)
NAMES = ['MID3', 'MID13', 'MID5', 'MID7']
W = 1 << np.arange(4)

T, USE, SPE, F = criterion()
QS, pmt, R, noise_pool = load_data(USE)
Pd, Gd, E = load_sim(['primary_zenith_deg'])
n = len(Pd)
K = 20
pat = np.zeros((n, 16))
for _ in range(K):
    pl = ((sim_q(Pd, Gd, SPE, R, noise_pool, F, rng) > T[None]) & USE[None]).any(2)
    pat[np.arange(n), pl @ W] += 1
pat /= K
Dd = ((QS[pmt] > T[None]) & USE[None]).any(2)
nd = len(Dd)
dpat = np.bincount(Dd @ W, minlength=16) / nd
spat = pat.mean(0)


def label(k):
    return '+'.join(NAMES[i] for i in range(4) if k >> i & 1) or 'none'


def agg(v, cnt):
    r = dict(H1=v[[k for k in range(16) if k & 3 == 3]].sum(), H2=v[[k for k in range(16) if k & 12 == 12]].sum(), four=v[15], none=v[0])
    r.update({f'plane_{NAMES[i]}': v[[k for k in range(16) if k >> i & 1]].sum() for i in range(4)})
    return {k: dict(value=round(100 * float(x), 1), err=round(100 * float(np.sqrt(x * (1 - x) / cnt)), 1)) for k, x in r.items()}


out = dict(n_sim=n, n_data=nd, sim=agg(spat, n), data=agg(dpat, nd),
           patterns={label(k): dict(sim=round(100 * float(spat[k]), 1), data=round(100 * float(dpat[k]), 1)) for k in range(16)},
           zenith_median=round(float(np.median(E['primary_zenith_deg'])), 1),
           emulated_L20_step49=dict(H1=10.3, H2=16.0, four=5.9, none=24.1))
(OUT / 'summary.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps(out, indent=1))
