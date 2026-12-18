"""Step 39. Paper figures for the 'Eoyun' manuscript version: detector-plane names instead of MID numbers, plus a
waveform example figure.

(1) Re-runs steps 23 and 24 unchanged except for the displayed labels (same seeds, same numbers):
      MID3 -> H1 X, MID13 -> H1 Y, MID5 -> H2 X, MID7 -> H2 Y (config.py / step 23 LAB mapping).
    Passes --plane-labels to each script to request the paper PDFs.
(2) waveform_example: one selected trigger with hits in all four planes.
      (a) both trigger PMTs (MID18 raw CH0 = 'CH1', raw CH4 = 'CH5'), (b) their leading edges with the CFD30 times (Δt = CH1 − CH5),
      (c-f) per plane the highest-Q channel and a
      channel without a hit, pedestal-subtracted and inverted (pedestal = mean of samples 1-150), with the pedestal
      window [1, 151) and the signal window [260, 400) shaded. Time axis in ns at the DRS sampling rate 1.5 GS/s (user-confirmed 2026-11-26; 1 sample = 0.667 ns).
Output (PDF only): results/39_paper_figures_planes/*.pdf, summary_from23.json, summary_from24.json, waveform_example.json
"""
import json
import os
import subprocess
import sys
from pathlib import Path
import numpy as np

from config import MIDS, PED, SIG
from inputs import read_wave_event
from figure_options import PAPER_DIR, PLANE_NAMES as PN, nearest_quiet_channel

CODE = Path(__file__).resolve().parent

if os.environ.get('ONLY_WAVEFORM') != '1':
    for fname in ('23_paper_figures.py', '24_paper_figures_b.py'):
        print('==', fname, flush=True)
        subprocess.run([sys.executable, str(CODE / fname), '--plane-labels'], check=True)

# ---------------- waveform example ----------------
import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from simdata import calibration, load_data, PE  # noqa: E402

OUT = PAPER_DIR
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'legend.fontsize': 7.5, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
                     'axes.titlesize': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'lines.linewidth': 1.0, 'pdf.fonttype': 42})


def wave(m, event):
    raw = read_wave_event(m, event)
    a = raw[64:].view('<u2').reshape(1023, 32).T.astype(np.float64)
    return a[..., PED[0]:PED[1]].mean(-1)[..., None] - a


T, USE, _ = calibration()
QS, pmt, R, noise_pool = load_data(USE)
hit = (QS > T[None]) & USE[None]
pl = hit.any(2)
nhit = hit.sum(2)
# selected trigger, all four planes hit, compact clusters (<= 3 hit channels per plane; no event has exactly one per plane)
cand = np.where(pmt & pl.all(1) & (nhit <= 3).all(1))[0]
assert len(cand), 'no candidate event'
qmin = np.array([min(QS[e, i][hit[e, i]].max() for i in range(4)) for e in cand])
ev = int(cand[np.argsort(qmin, kind='stable')[len(qmin) // 2]])       # median event of the candidates, not the most extreme one
print('waveform example event', ev, 'candidates', len(cand), flush=True)

W = {m: wave(m, ev) for m in (*MIDS, 18)}
NS = 1 / 1.5                                           # ns per sample (1.5 GS/s)
x = np.arange(1023) * NS
fig = plt.figure(figsize=(7.0, 4.6))
gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.05], hspace=0.55, wspace=0.35)
ax = fig.add_subplot(gs[0, :3])
PMTS = ((0, 'Trigger PMT CH1', '#1f5fa8'), (4, 'Trigger PMT CH5', '#c8501e'))


def cfd30(y):
    """CFD30 as in the PMT selection (analysis/timing_only_fixed80/replay_fixed60): peak in samples [219, 500), last
    upward crossing of 30% of the peak before it, linear interpolation. Returned as the interpolated crossing sample
    (the selection code adds a constant +1 sample, which cancels in the CH1-CH5 difference)."""
    pk = 219 + int(np.argmax(y[219:500])); lev = 0.3 * y[pk]
    j = max(k for k in range(219, pk) if y[k] < lev <= y[k + 1])
    return j + (lev - y[j]) / (y[j + 1] - y[j]), lev


CFD = {}
for c, lab, col in PMTS:
    ax.plot(x[1:1001], W[18][c, 1:1001], color=col, label=lab)   # sample 0 and the end-of-record droop (>= ~1007, all events) not shown
    CFD[c] = cfd30(W[18][c])


def shade(a):
    a.axvspan(PED[0] * NS, PED[1] * NS, color='#d0d0d0', alpha=0.5, lw=0)
    a.axvspan(SIG[0] * NS, SIG[1] * NS, color='#f2d4a8', alpha=0.6, lw=0)


shade(ax)
ax.set_xlim(0, 1000 * NS); ax.set_xlabel('Time [ns]'); ax.set_ylabel('Amplitude [ADC]')
ax.set_title('(a) Trigger PMTs', loc='left')
yl = ax.get_ylim()
ax.text(np.mean(PED) * NS, yl[1] * 0.85, 'Pedestal', ha='center', fontsize=7); ax.text(np.mean(SIG) * NS, yl[1] * 0.85, 'Signal window', ha='center', fontsize=7)
# zoom on the leading edges with the CFD30 times
ins = fig.add_subplot(gs[0, 3])
# zoom range from the pulses themselves (was fixed samples 312-345, which missed the leading edges at 1.5 GS/s)
Z0 = int(np.floor(min(CFD[c][0] for c, _, _ in PMTS))) - 8
Z1 = max(219 + int(np.argmax(W[18][c][219:500])) for c, _, _ in PMTS) + 6
for c, lab, col in PMTS:
    ins.plot(x[Z0 - 2:Z1 + 3], W[18][c, Z0 - 2:Z1 + 3], '.-', color=col, ms=2.5, lw=1.0)
    t, lev = CFD[c]
    ins.axvline(t * NS, color=col, ls='--', lw=0.9); ins.plot(t * NS, lev, 'o', mfc='white', mec=col, ms=4, mew=1.1)
dt = (CFD[0][0] - CFD[4][0]) * NS
ins.set_xlim(x[Z0], x[Z1]); ins.set_xlabel('Time [ns]')
ins.set_title(f'(b) CFD30: Δt = {dt:+.1f} ns', loc='left')
from matplotlib.lines import Line2D  # noqa: E402
hd = [Line2D([], [], color=col, lw=2.2, label=lab) for _, lab, col in PMTS] + \
     [Line2D([], [], color='#505050', ls='--', lw=0.9, marker='o', mfc='white', ms=4, label='CFD30 time')]
ax.legend(handles=hd, loc='upper right', fontsize=7, handlelength=1.8)
info = dict(event=ev, candidates=int(len(cand)), sampling_GSps=1.5, planes={},
            pmt_cfd30_ns={'CH1': round(float(CFD[0][0] * NS), 2), 'CH5': round(float(CFD[4][0] * NS), 2), 'CH1_minus_CH5': round(float(dt), 2)})
for i, m in enumerate(MIDS):
    a = fig.add_subplot(gs[1, i])
    q = np.where(hit[ev, i], QS[ev, i], -np.inf); ch = int(np.argmax(q))
    nh = nearest_quiet_channel(m, ch, hit[ev, i], USE[i])
    shade(a)
    a.plot(x[1:], W[m][nh, 1:], color='#a0a0a0', lw=0.8, label=f'CH{nh} (no hit)')
    a.plot(x[1:], W[m][ch, 1:], color='#202020', lw=0.9, label=f'CH{ch} (hit)')
    a.set_xlim(150 * NS, 550 * NS); a.set_xlabel('Time [ns]')
    a.set_title(f'({"cdef"[i]}) {PN[m]}', loc='left'); lo, hi = a.get_ylim(); a.set_ylim(lo, hi + 0.75 * (hi - lo))
    a.legend(loc='upper left', fontsize=6, handlelength=1.2, borderaxespad=0.1)
    info['planes'][PN[m]] = dict(mid=m, hit_channel=ch, hit_Q_pe=round(float(QS[ev, i, ch] / PE[i]), 2),
                                 threshold_pe=round(float(T[i, ch] / PE[i]), 2), nohit_channel=int(nh),
                                 nohit_Q_pe=round(float(QS[ev, i, nh] / PE[i]), 2))
fig.axes[2].set_ylabel('Amplitude [ADC]')   # axes: 0 = (a), 1 = (b), 2 = (c)
for ext in ('pdf',):
    fig.savefig(OUT / f'waveform_example.{ext}', dpi=300, bbox_inches='tight', pad_inches=0.02)
(OUT / 'waveform_example.json').write_text(json.dumps(info, indent=1) + '\n')
print(json.dumps(info, indent=1))
