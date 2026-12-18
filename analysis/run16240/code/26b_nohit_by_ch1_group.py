"""Step 26b. Triggers rejected because CH1 had no pulse (CH1 peak <= 60 ADC, CH5 > 60 ADC; 241 of 1,599):
fraction with no hodoscope hit, split by CH1 peak (<= 10 ADC: no pulse; 10-60 ADC: small pulse).

Two hit criteria, same definition (plane hit = a used channel with Q above its threshold; no hit = no plane hit):
  submitted: thresholds of the submitted manuscript (p = 0.05 %, calibration/channel_thresholds_submitted_p0.05.csv)
  current:   step 12 (p = 0.06 %, results/12_per_channel_threshold/channel_thresholds.csv)
Output: results/26b_nohit_by_ch1_group/summary.json
"""
import csv
import json
import numpy as np
from config import RESULTS, CALIB, MIDS, TRIGGER_CSV
from simdata import load_data

OUT = RESULTS / '26b_nohit_by_ch1_group'
OUT.mkdir(parents=True, exist_ok=True)


def table(path):
    th = {(int(r['mid']), int(r['channel'])): r for r in csv.DictReader(open(path))}
    T = np.array([[float(th[(m, c)]['threshold']) for c in range(32)] for m in MIDS])
    U = np.array([[th[(m, c)]['used_in_plane'] == '1' for c in range(32)] for m in MIDS])
    return T, U


CRIT = {'submitted_p0.05': table(CALIB / 'channel_thresholds_submitted_p0.05.csv'),
        'current_p0.06': table(RESULTS / '12_per_channel_threshold/channel_thresholds.csv')}
assert all((U == CRIT['current_p0.06'][1]).all() for _, U in CRIT.values()), 'used channels differ'
QS, pmt, _, _ = load_data(CRIT['current_p0.06'][1])
r = list(csv.DictReader(open(TRIGGER_CSV)))
p1 = np.array([float(x['CH1_peak_adc']) for x in r]); p5 = np.array([float(x['CH5_peak_adc']) for x in r])
rej = (~pmt) & (p1 <= 60) & (p5 > 60)
GROUPS = {'rejected_CH1_le60': rej, 'CH1_le10': rej & (p1 <= 10), 'CH1_10_60': rej & (p1 > 10), 'selected': pmt}
summary = {}
for name, (T, U) in CRIT.items():
    pl = ((QS > T[None]) & U[None]).any(2); none = ~pl.any(1)
    h1 = pl[:, 0] & pl[:, 1]; h2 = pl[:, 2] & pl[:, 3]
    summary[name] = {g: dict(n=int(m.sum()), no_hit=int(none[m].sum()), no_hit_pct=round(100 * float(none[m].mean()), 1),
                             H1=int(h1[m].sum()), H2=int(h2[m].sum()), planes_hit=np.bincount(pl[m].sum(1), minlength=5).tolist())
                     for g, m in GROUPS.items()}
(OUT / 'summary.json').write_text(json.dumps(summary, indent=1) + '\n')
for name, d in summary.items():
    for g, v in d.items():
        print(f"{name:16s} {g:18s} n={v['n']:5d}  no hit {v['no_hit']:4d} ({v['no_hit_pct']:5.1f}%)  H1 {v['H1']}  H2 {v['H2']}")
