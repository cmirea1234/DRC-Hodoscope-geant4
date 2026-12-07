#!/usr/bin/env python3
"""Beamtest campaign, Run 16240-style signal (plane swap, f thinning, real noise, data thresholds):
 (1) position per plane = charge-weighted mean of hit-channel fibre positions; residual to the true beam position
     (primary x/y at the source, so multiple scattering in T1/T2/H1 is included), H1-H2 residual, cluster size;
 (2) hit rates with f at the Run 16240 bootstrap 16 % and 84 % values (all planes low / all high).
Usage: source analysis/run16240/code/setup_env.sh
       position_and_f_band.py CAMPAIGN --results RUN16240_RESULTS --out DIR"""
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
AXIS = dict(zip(MIDS, simdata.SIM_AXIS))            # coordinate measured by each data plane
T, USE, SPE, F = simdata.criterion()
FSUM = a.f_summary or (a.results / '17_light_yield_f/summary.json')
if a.f_summary:
    F = np.array([json.loads(FSUM.read_text())['f_per_plane'][f'MID{m}']['f'] for m in MIDS])
QS, pmt, R, noise_pool = simdata.load_data(USE)
fs = json.loads(FSUM.read_text())['f_per_plane']
F_LO = np.array([fs[f'MID{m}']['boot_16_84'][0] for m in MIDS]); F_HI = np.array([fs[f'MID{m}']['boot_16_84'][1] for m in MIDS])
print('f source', FSUM, 'f', F, 'lo', F_LO, 'hi', F_HI, flush=True)


def load_energy(d):
    P, G, E, POS = [], [], collections.defaultdict(list), None
    for v in sorted(d.glob('*/VALIDATION.json')):
        if json.loads(v.read_text()).get('status') != 'PASS': continue
        with uproot.open(v.parent / 'result.root') as f:
            ch = f['channels'].arrays(['event', 'plane', 'local_channel', 'noiseless_adc', 'gain_adc_per_pe'], library='np')
            ev = f['events'].arrays(['event', 't1', 't2', 'primary_x_mm', 'primary_y_mm'], library='np')
            if POS is None:
                g = f['v21_geometry_map'].arrays(['plane', 'local_channel', 'source_transverse_mm'], library='np')
                POS = np.full((4, 32), np.nan); POS[g['plane'], g['local_channel']] = g['source_transverse_mm']
        o = np.lexsort((ch['local_channel'], ch['plane'], ch['event'])); n = len(o) // 128
        sel = (ev['t1'] > 0) & (ev['t2'] > 0)
        assert np.array_equal(ev['event'][sel], ch['event'][o].reshape(n, 128)[:, 0])
        P.append(ch['noiseless_adc'][o].reshape(n, 4, 32)); G.append(ch['gain_adc_per_pe'][o].reshape(n, 4, 32)[0])
        for b in ('primary_x_mm', 'primary_y_mm'): E[b].append(ev[b][sel])
    Pl, Gl = np.concatenate(P), np.mean(G, 0)
    Pd = np.zeros_like(Pl); Gd = np.ones((4, 32)); Xd = np.full((4, 32), np.nan)
    for i in range(4):
        sp = simdata.MAP['sim_plane'][i]; dq = simdata.daq_of_local(sp, simdata.MAP['mirror'][i])
        Pd[:, i, dq] = Pl[:, sp, :]; Gd[i, dq] = Gl[sp, :]; Xd[i, dq] = POS[sp, :]
    return Pd, Gd, Xd, {k: np.concatenate(v) for k, v in E.items()}


def robust_sigma(r):
    r = r[np.isfinite(r)]
    return 1.4826 * np.median(np.abs(r - np.median(r))) if len(r) else np.nan


rng = np.random.default_rng(20261204)
rows, resid_store, sign = [], {}, None
for d in sorted(a.campaign.glob('E*GeV'), key=lambda p: float(p.name[1:-3])):
    e = float(d.name[1:-3])
    Pd, Gd, Xd, ev = load_energy(d)
    row = dict(energy_gev=e, events=len(Pd))
    # (2) f band
    for tag, fv in (('f_lo', F_LO), ('f_fit', F), ('f_hi', F_HI)):
        acc = collections.defaultdict(list)
        for _ in range(a.overlays):
            q = simdata.sim_q(Pd, Gd, SPE, R, noise_pool, fv, rng)
            h = (q > T[None]) & USE[None]; pl = h.any(2)
            h1, h2 = pl[:, 0] & pl[:, 1], pl[:, 2] & pl[:, 3]
            for i, m in enumerate(MIDS): acc[LAB[m]].append(pl[:, i].mean())
            acc['H1'].append(h1.mean()); acc['H2'].append(h2.mean()); acc['all_four'].append((h1 & h2).mean())
            if tag == 'f_fit' and _ == 0:
                hq = np.where(h, np.clip(q, 0, None), 0.); w = hq.sum(2)
                with np.errstate(invalid='ignore', divide='ignore'):
                    pos = (hq * np.nan_to_num(Xd)[None]).sum(2) / w            # event x plane, NaN if no hit
                size = h.sum(2)
        for k, v in acc.items(): row[f'{k}_{tag}'] = 100 * float(np.mean(v))
    # (1) position: orientation/offset of each plane's local axis relative to the lab axis, fitted once at the first energy
    true = np.stack([ev[f'primary_{AXIS[m]}_mm'] for m in MIDS], 1)
    if sign is None:
        sign = []
        for i in range(4):
            ok = np.isfinite(pos[:, i])
            s = np.sign(np.corrcoef(pos[ok, i], true[ok, i])[0, 1]); off = np.median(s * pos[ok, i] - true[ok, i])
            sign.append((s, off))
        print('plane orientation (sign, offset mm):', {LAB[m]: (int(s), round(float(o), 3)) for m, (s, o) in zip(MIDS, sign)}, flush=True)
    lab = np.stack([sign[i][0] * pos[:, i] - sign[i][1] for i in range(4)], 1)
    res = lab - true
    for i, m in enumerate(MIDS):
        ok = np.isfinite(res[:, i]) & (size[:, i] > 0)
        row[f'{LAB[m]}_res_sigma_mm'] = robust_sigma(res[ok, i]); row[f'{LAB[m]}_res_rms_mm'] = float(np.std(res[ok, i]))
        row[f'{LAB[m]}_frac_res_gt2mm'] = float((np.abs(res[ok, i]) > 2).mean())
        row[f'{LAB[m]}_cluster_mean'] = float(size[ok, i].mean()); row[f'{LAB[m]}_cluster_ge3'] = float((size[ok, i] >= 3).mean())
        resid_store[(e, LAB[m])] = res[ok, i]
    # H1 - H2 in each coordinate (no truth needed: what the real beam test can measure)
    for ax_, (i1, i2) in (('x', (MIDS.index(13) if AXIS[13] == 'x' else MIDS.index(3), MIDS.index(7) if AXIS[7] == 'x' else MIDS.index(5))),
                          ('y', (MIDS.index(3) if AXIS[3] == 'y' else MIDS.index(13), MIDS.index(5) if AXIS[5] == 'y' else MIDS.index(7)))):
        dd = lab[:, i1] - lab[:, i2]; ok = np.isfinite(dd)
        row[f'H1mH2_{ax_}_sigma_mm'] = robust_sigma(dd[ok]); row[f'H1mH2_{ax_}_n'] = int(ok.sum())
        resid_store[(e, f'H1-H2 {ax_}')] = dd[ok]
    rows.append(row)
    print(f"{e:>4} " + ' '.join(f"{k}={v:.3f}" for k, v in row.items() if k.endswith(('_sigma_mm', 'all_four_f_lo', 'all_four_f_fit', 'all_four_f_hi', '_cluster_mean'))), flush=True)
with (a.out / 'position_and_f_band.csv').open('w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader()
    w.writerows([{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in rows])
np.savez_compressed(a.out / 'residuals.npz', **{f'{e:g}|{k}': v for (e, k), v in resid_store.items()})
