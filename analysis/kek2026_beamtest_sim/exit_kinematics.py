"""Beam after the hodoscope: primary e- angle / energy / position at the exit plane (z = H2 - 5 mm) and the
straight-line projection to 0, 0.5, 1, 2 m downstream of the H2 centre (G4_Galactic world, no field).
Only T1&T2 events.  Input: an --exit-scoring campaign (validated tasks).  Writes exit_kinematics.csv / .npz.

Usage: exit_kinematics.py CAMPAIGN [--out DIR]
"""
import argparse, glob, json
from pathlib import Path
import numpy as np, uproot

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('campaign', type=Path)
p.add_argument('--out', type=Path)
a = p.parse_args()
out = a.out or a.campaign/'analysis'; out.mkdir(parents=True, exist_ok=True)
DIST_M = (0., 0.5, 1., 2.)


def mad(v):
    return 1.4826*np.median(np.abs(v-np.median(v))) if len(v) else np.nan


per = {}
for v in sorted(glob.glob(str(a.campaign/'E*GeV/*/VALIDATION.json'))):
    if json.load(open(v)).get('status') != 'PASS': continue
    job = Path(v).parent; st = json.load(open(job/'STATUS.json'))
    with uproot.open(job/'result.root') as r:
        e = r['events'].arrays(['t1', 't2', 'primary_x_mm', 'primary_y_mm'], library='np')
        x = r['beam_exit'].arrays(library='np')
    trig = np.flatnonzero((e['t1'] > 0) & (e['t2'] > 0))
    keep = np.isin(x['event'], trig)
    d = per.setdefault(st['energy_gev'], dict(n=0, h2z=st['layout_z_mm']['h2'], zexit=st['exit_z_mm'], rows=[], x0=[], y0=[], nev_prim=0))
    d['n'] += len(trig); d['x0'].append(e['primary_x_mm'][trig]); d['y0'].append(e['primary_y_mm'][trig])
    xs = {k: v[keep] for k, v in x.items()}
    xs['event'] = xs['event'] + 10**7*len(d['rows'])   # unique across tasks
    d['rows'].append(xs)

rows, save = [], {}
for E in sorted(per):
    d = per[E]; x = {k: np.concatenate([r[k] for r in d['rows']]) for k in d['rows'][0]}
    E0 = E*1e3; n = d['n']
    pr = (x['track'] == 1) & (x['pdg'] == 11)
    tx, ty = x['dir_x'][pr]/-x['dir_z'][pr], x['dir_y'][pr]/-x['dir_z'][pr]       # rad, beam along -z
    frac = x['ekin_mev'][pr]/E0
    x0 = np.concatenate(d['x0']); y0 = np.concatenate(d['y0'])
    sec = ~pr
    g = sec & (x['pdg'] == 22); em = sec & (np.abs(x['pdg']) == 11)
    ev = np.unique(x['event'])
    row = dict(energy_gev=E, triggered=n, primary_reaches_exit=100*pr.sum()/n,
               theta_x_sigma_mrad=1e3*mad(tx), theta_y_sigma_mrad=1e3*mad(ty),
               theta_x_rms_mrad=1e3*tx.std(), theta_y_rms_mrad=1e3*ty.std(),
               theta_gt_10mrad_pct=100*np.mean(np.hypot(tx, ty) > .01),
               eloss_mean_pct=100*(1-frac.mean()), eloss_median_pct=100*(1-np.median(frac)),
               eloss_gt1_pct=100*np.mean(frac < .99), eloss_gt10_pct=100*np.mean(frac < .9), eloss_gt50_pct=100*np.mean(frac < .5),
               gamma_per_event_gt1mev=(g & (x['ekin_mev'] > 1)).sum()/n,
               gamma_energy_frac_pct=100*x['ekin_mev'][g].sum()/(n*E0),
               charged_sec_per_event_gt1mev=(em & (x['ekin_mev'] > 1)).sum()/n,
               incident_sigma_x_mm=x0.std(), incident_sigma_y_mm=y0.std())
    for D in DIST_M:
        z = d['h2z'] - 1e3*D; dz = d['zexit'] - z            # positive: plane above target z
        px = x['x_mm'][pr] + tx*dz; py = x['y_mm'][pr] + ty*dz
        row[f'rms_x_{D:g}m_mm'] = px.std(); row[f'rms_y_{D:g}m_mm'] = py.std()
        row[f'scatter_disp_sigma_{D:g}m_mm'] = mad(np.concatenate([tx, ty])*dz) if D > 0 else np.nan
        save[f'E{E:g}_x_{D:g}m'] = px.astype(np.float32); save[f'E{E:g}_y_{D:g}m'] = py.astype(np.float32)
    save[f'E{E:g}_tx'] = tx.astype(np.float32); save[f'E{E:g}_ty'] = ty.astype(np.float32); save[f'E{E:g}_frac'] = frac.astype(np.float32)
    save[f'E{E:g}_gammaE'] = x['ekin_mev'][g].astype(np.float32)
    rows.append(row)
    print(' '.join(f'{k}={v:.4g}' for k, v in row.items()), flush=True)
keys = list(rows[0])
with open(out/'exit_kinematics.csv', 'w') as f:
    f.write(','.join(keys)+'\n'); [f.write(','.join(f'{r[k]:.6g}' for k in keys)+'\n') for r in rows]
np.savez_compressed(out/'exit_kinematics.npz', **save)
print('wrote', out/'exit_kinematics.csv')
