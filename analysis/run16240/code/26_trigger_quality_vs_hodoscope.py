"""Step 26. Hodoscope response vs trigger PMT quality.

Hardware triggers 1,599 (MID18 CH1 = raw CH0, CH5 = raw CH4); offline-selected 1,344 (calibration/trigger_events.csv:
CH1 and CH5 peak > 60 ADC, stable pedestal, |CFD30 difference| <= 10 samples). Hits: final criterion (step 12).
Also: inside the hodoscope, does the CH1 amplitude depend on the hit position (light attenuation along T1)?
Output: results/26_trigger_quality/{summary.json, table.txt}
"""
import csv
import json
import numpy as np
from config import RESULTS, TRIGGER_CSV
from simdata import calibration, load_data, positions_mm

OUT = RESULTS / '26_trigger_quality'
OUT.mkdir(parents=True, exist_ok=True)
T, USE, _ = calibration()
QS, pmt, R, noise = load_data(USE)
POS = positions_mm()
r = list(csv.DictReader(open(TRIGGER_CSV)))
f = lambda x: float(x) if x else np.nan
p1 = np.array([f(x['CH1_peak_adc']) for x in r]); p5 = np.array([f(x['CH5_peak_adc']) for x in r])
dt = np.array([f(x['CH1_minus_CH5_samples']) for x in r])
h = (QS > T[None]) & USE[None]
pl = h.any(2); none = ~pl.any(1); H1 = pl[:, 0] & pl[:, 1]; H2 = pl[:, 2] & pl[:, 3]
rows, lines = [], []


def row(key, lab, m):
    d = dict(key=key, label=lab, n=int(m.sum()), none_pct=round(100 * none[m].mean(), 1), H1_pct=round(100 * H1[m].mean(), 1),
             H2_pct=round(100 * H2[m].mean(), 1))
    rows.append(d)
    lines.append(f"{lab:42s} n={d['n']:5d}  none {d['none_pct']:5.1f}%  H1 {d['H1_pct']:5.1f}%  H2 {d['H2_pct']:5.1f}%")


nopulse = (~pmt) & ~(p1 > 60) & (p5 > 60)
row('all', 'all hardware triggers', np.ones(len(r), bool))
row('rejected', 'rejected by the offline PMT selection', ~pmt)
row('rejected_no_CH1', 'rejected, CH1 <= 60 ADC and CH5 > 60 ADC', nopulse)
row('selected', 'selected', pmt)
for lo, hi in ((60, 120), (120, 200), (200, 300), (300, np.inf)):
    row(f'CH1_{lo}_{hi}', f'selected, CH1 peak {lo}-{hi} ADC', pmt & (p1 > lo) & (p1 <= hi))
row('CH1_60_200', 'selected, CH1 peak 60-200 ADC', pmt & (p1 > 60) & (p1 <= 200))
row('CH1_gt200', 'selected, CH1 peak > 200 ADC', pmt & (p1 > 200))
for lo, hi in ((60, 80), (80, 120), (120, np.inf)):
    row(f'CH5_{lo}_{hi}', f'selected, CH5 peak {lo}-{hi} ADC', pmt & (p5 > lo) & (p5 <= hi))
row('dt_le2', 'selected, |dt| <= 2 (geometry-correlated)', pmt & (np.abs(dt) <= 2))
row('dt_gt4', 'selected, |dt| > 4 (geometry-correlated)', pmt & (np.abs(dt) > 4))
pos = {}
for i, m in enumerate((3, 13, 5, 7)):
    q = QS[:, i] * h[:, i]; w = q.sum(1); one = pmt & (w > 0)
    c = (q[one] * POS[i]).sum(1) / w[one]
    pos[f'MID{m}'] = dict(n=int(one.sum()), corr_pos_CH1=round(float(np.corrcoef(c, p1[one])[0, 1]), 3),
                         corr_pos_CH5=round(float(np.corrcoef(c, p5[one])[0, 1]), 3),
                         median_pos_by_CH1=[round(float(np.median(c[(p1[one] > lo) & (p1[one] <= hi)])), 1) for lo, hi in ((60, 200), (200, 300), (300, np.inf))])
    lines.append(f"MID{m}: corr(position, CH1) {pos[f'MID{m}']['corr_pos_CH1']:+.2f}, median position for CH1 60-200 / 200-300 / >300: {pos[f'MID{m}']['median_pos_by_CH1']}")
d = {x['key']: x for x in rows}
kept = pmt & (p1 > 200)
summary = dict(rows=rows, position_vs_CH1=pos,
               H1_pct_without_small_CH1=round(100 * H1[kept].mean(), 2), H2_pct_without_small_CH1=round(100 * H2[kept].mean(), 2),
               notes=['rejected triggers are not in the 1,344 analysis sample: they show that triggers without a muon occur, not how many remain',
                      'dt depends on the crossing position along the bars; the simulation has no PMT timing, so dt cuts are not a fair comparison',
                      'inside the hodoscope the CH1 amplitude hardly depends on the hit position; the far end of T1 is not covered'])
(OUT / 'summary.json').write_text(json.dumps(summary, indent=1) + '\n')
(OUT / 'table.txt').write_text('\n'.join(lines) + '\n')
print('\n'.join(lines)); print('H1/H2 without small CH1:', summary['H1_pct_without_small_CH1'], summary['H2_pct_without_small_CH1'])
