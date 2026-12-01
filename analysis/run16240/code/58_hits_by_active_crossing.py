import numpy as np, simdata
from simdata import criterion, load_data, load_sim, sim_q
simdata.CAMPAIGNS = ['run16240_full_straight_20261130']
rng = np.random.default_rng(16240056)
NAMES = ['MID3', 'MID13', 'MID5', 'MID7']; BR = ['h1y', 'h1x', 'h2y', 'h2x']
T, USE, SPE, F = criterion(); QS, pmt, R, noise_pool = load_data(USE)
br = [f'{b}_photons_produced_{r}' for b in BR for r in ('active', 'fanout')]
Pd, Gd, E = load_sim(br); n = len(Pd); K = 20
hit = np.zeros((n, 4))
for _ in range(K):
    hit += ((sim_q(Pd, Gd, SPE, R, noise_pool, F, rng) > T[None]) & USE[None]).any(2)
hit /= K
Dd = ((QS[pmt] > T[None]) & USE[None]).any(2)
print(f'{"plane":6s} {"data hit":>8s} {"sim hit":>8s} | {"sim: active crossed":>19s} {"hit|active":>10s} {"hit|not active":>14s} | {"from active":>11s} {"from other":>10s}')
for i, (nm, b) in enumerate(zip(NAMES, BR)):
    a = E[f'{b}_photons_produced_active'] > 0
    h = hit[:, i]
    print(f'{nm:6s} {100*Dd[:, i].mean():8.1f} {100*h.mean():8.1f} | {100*a.mean():19.1f} {100*h[a].mean():10.1f} {100*h[~a].mean():14.1f} | {100*(h*a).mean():11.1f} {100*(h*~a).mean():10.1f}')
aH1 = (E['h1x_photons_produced_active'] > 0) | (E['h1y_photons_produced_active'] > 0)
aH2 = (E['h2x_photons_produced_active'] > 0) | (E['h2y_photons_produced_active'] > 0)
print('sim: crosses H1 active', round(100*aH1.mean(),1), ' H2 active', round(100*aH2.mean(),1), ' neither', round(100*(~aH1 & ~aH2).mean(),1))
none = np.prod(1 - (hit > 0.5), 1)  # approx
nonep = ((hit.sum(1)) == 0).mean()
print('sim none among neither-active', round(100*((hit[~aH1 & ~aH2].max(1)) < 0.5).mean(),1), ' none among any-active', round(100*((hit[aH1 | aH2].max(1)) < 0.5).mean(),1))
