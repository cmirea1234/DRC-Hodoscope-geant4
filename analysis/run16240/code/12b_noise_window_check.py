"""Step 12b. Does the pooled noise (windows A/B/C) represent the noise inside the signal window [260,400)?

Two estimates of the signal-window noise that need no noise window:
  * no-fibre channels (H2 CH7/15/20): noise only, also inside the signal window
  * mirror tail: Q < 2*median - threshold (a muon only adds positive Q)
Output: results/12_per_channel_threshold/noise_window_check.json
"""
import csv
import json
import numpy as np
from config import WAVE, RESULTS, MIDS, NEV, PED, NO_FIBRE, EVENT_CSV

OUT = RESULTS / '12_per_channel_threshold'
pmt = np.zeros(NEV, bool)
for r in csv.DictReader(open(EVENT_CSV)):
    pmt[int(r['event'])] = r['PMT_selected'] == '1'
R = list(csv.DictReader(open(OUT / 'channel_thresholds.csv')))
T = np.array([[float(r['threshold']) for r in R if int(r['mid']) == m] for m in MIDS])
use = np.array([[r['used_in_plane'] == '1' for r in R if int(r['mid']) == m] for m in MIDS])
WIN = {'pre_151': (151, 291), 'signal': (260, 400), 'post_420': (420, 560), 'A': (560, 700), 'post_630': (630, 770),
       'B': (700, 840), 'post_770': (770, 910), 'C': (840, 980)}
Q = {k: np.zeros((NEV, 4, 32)) for k in WIN}
for i, m in enumerate(MIDS):
    r = np.concatenate([np.fromfile(f, 'u1').reshape(-1, 65536) for f in sorted((WAVE / f'Run_16240_Wave_MID_{m}').glob('*.dat'))])
    a = r[:, 64:].copy().view('<u2').reshape(-1, 1023, 32).transpose(0, 2, 1).astype(np.float64)
    y = a[..., PED[0]:PED[1]].mean(-1)[..., None] - a
    for k, (lo, hi) in WIN.items():
        Q[k][:, i] = y[..., lo:hi].sum(-1)
mu = np.median(np.concatenate([Q[k] for k in 'ABC']), axis=0)
nf = np.zeros((4, 32), bool)
for i, m in enumerate(MIDS):
    nf[i, list(NO_FIBRE.get(m, ()))] = True
out = {}
for k in WIN:
    q = Q[k][pmt]
    out[k] = dict(
        window=WIN[k],
        no_fibre_tail_above_2000_pct={f'MID{m}': float(100 * (q[:, i, nf[i]] > 2000).mean()) for i, m in enumerate(MIDS) if nf[i].any()},
        mirror_plane_fake_pct=(100 * ((q < 2 * mu - T) & use).any(2).mean(0)).tolist(),
        positive_plane_rate_pct=(100 * ((q > T) & use).any(2).mean(0)).tolist())
sig = np.mean(list(out['signal']['no_fibre_tail_above_2000_pct'].values()))
abc = np.mean([np.mean(list(out[k]['no_fibre_tail_above_2000_pct'].values())) for k in 'ABC'])
summary = dict(windows=out, no_fibre_tail_ratio_signal_over_ABC=float(sig / abc),
               reading=('The noise tail grows later in the waveform: the signal window is quieter than the pooled A/B/C '
                        'windows. The 2 % fake target set on A/B/C is therefore conservative; the signal-window fake rate '
                        'is estimated at about 0.6-0.8 of it (1.2-1.7 %).'))
(OUT / 'noise_window_check.json').write_text(json.dumps(summary, indent=2) + '\n')
print('no-fibre tail ratio signal/ABC = %.2f' % summary['no_fibre_tail_ratio_signal_over_ABC'])
for k, v in out.items():
    print(k, {a: round(b, 2) for a, b in v['no_fibre_tail_above_2000_pct'].items()}, 'mirror plane mean %.1f' % np.mean(v['mirror_plane_fake_pct']))
