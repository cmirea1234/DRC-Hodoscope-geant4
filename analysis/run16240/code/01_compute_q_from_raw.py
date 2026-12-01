"""Step 1. Integrated ADC (Q) for every hodoscope waveform, computed directly from the raw Run 16240 Wave files.

Definitions (config.py):
  pedestal   = mean(raw[1:151])
  Q          = sum(pedestal - raw[260:400])   140 samples (final window, chosen in step 4)
  Q_off      = sum(pedestal - raw[700:840])   same length, no signal expected -> noise / fake-hit control
  Q_219_500  = sum(pedestal - raw[219:500])   previous definition, kept for comparison and the p.e. scale
  ped_std    = std(raw[1:151]);  peak = pedestal - min(raw[260:400])

Raw format: 65,536-byte records = 64-byte header + 1023 samples x 32 channels, little-endian uint16.
Header bytes 7..10 = trigger number, byte 18 = MID.

Outputs (results/01_Q_from_raw):
  q_values.npz            all 204,672 waveforms
  check_vs_previous.csv   Q_219_500 vs the q_main used on the analysis server (must agree)
  pe_scale.csv            1 p.e. in the new window = 1,770 x median(Q / Q_219_500) of large pulses
"""
import csv
import numpy as np
from config import WAVE, RUN, RESULTS, MIDS, NEV, PED, SIG, OFF, LEGACY_SIG, PE_LEGACY, NO_FIBRE

OUT = RESULTS / '01_Q_from_raw'
OUT.mkdir(parents=True, exist_ok=True)
PREV = RUN / 'results/05_charge_threshold/gaussian_tail_threshold/waveform_decisions.npz'


def read_mid(m):
    r = np.concatenate([np.fromfile(f, 'u1').reshape(-1, 65536)
                        for f in sorted((WAVE / f'Run_16240_Wave_MID_{m}').glob('*.dat'))])
    assert np.all(r[:, 18] == m) and np.array_equal(r[:, 7:11].copy().view('<u4').ravel(), np.arange(NEV))
    return r[:, 64:].copy().view('<u2').reshape(-1, 1023, 32).transpose(0, 2, 1).astype(np.float64)


def wsum(y, w):
    return y[..., w[0]:w[1]].sum(-1)


cols = {k: [] for k in ('mid', 'event', 'channel', 'pedestal', 'ped_std', 'Q', 'Q_off', 'Q_219_500', 'peak')}
for m in MIDS:
    a = read_mid(m)
    ped = a[..., PED[0]:PED[1]].mean(-1)
    y = ped[..., None] - a
    ev, ch = np.meshgrid(np.arange(NEV), np.arange(32), indexing='ij')
    v = dict(mid=np.full(ev.shape, m), event=ev, channel=ch, pedestal=ped, ped_std=a[..., PED[0]:PED[1]].std(-1),
             Q=wsum(y, SIG), Q_off=wsum(y, OFF), Q_219_500=wsum(y, LEGACY_SIG), peak=y[..., SIG[0]:SIG[1]].max(-1))
    for k in cols:
        cols[k].append(v[k].ravel())
    print(f'MID{m}: {a.shape[0]} events')
D = {k: np.concatenate(v) for k, v in cols.items()}
for k in ('mid', 'event', 'channel'):
    D[k] = D[k].astype(np.int16)
np.savez_compressed(OUT / 'q_values.npz', **D)

# ---- cross-check the legacy Q against the analysis-server values ----
P = np.load(PREV)
key = {(int(a), int(b), int(c)): i for i, (a, b, c) in enumerate(zip(D['mid'], D['event'], D['channel']))}
idx = np.array([key[(int(a), int(b), int(c))] for a, b, c in zip(P['mid'], P['event'], P['channel'])])
rows = []
for m in MIDS:
    s = P['mid'] == m
    rows.append(dict(mid=m, waveforms=int(s.sum()),
                     max_abs_dQ=float(np.abs(D['Q_219_500'][idx[s]] - P['q_main'][s]).max()),
                     max_abs_dSTD=float(np.abs(D['ped_std'][idx[s]] - P['pedestal_std'][s]).max())))
with open(OUT / 'check_vs_previous.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(rows)

# ---- p.e. scale in the new window: fraction of the pulse area kept, from large pulses (legacy Q > 10 p.e.) ----
nf = np.zeros(len(D['Q']), bool)
for m, chs in NO_FIBRE.items():
    nf |= (D['mid'] == m) & np.isin(D['channel'], chs)
big = (D['Q_219_500'] > 10 * PE_LEGACY) & ~nf
ratio = D['Q'][big] / D['Q_219_500'][big]
prow = []
for m in MIDS + ('all',):
    s = big if m == 'all' else big & (D['mid'] == m)
    r = D['Q'][s] / D['Q_219_500'][s]
    prow.append(dict(mid=m, large_pulses=int(s.sum()), median_ratio=round(float(np.median(r)), 4),
                     p16=round(float(np.percentile(r, 16)), 4), p84=round(float(np.percentile(r, 84)), 4),
                     pe_new_window=round(PE_LEGACY * float(np.median(r)), 1)))
with open(OUT / 'pe_scale.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(prow[0])); w.writeheader(); w.writerows(prow)
print(prow)
