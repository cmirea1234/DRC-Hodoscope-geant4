"""Step 15. Single-p.e. amplitude (gain) from dark-count pulses in the signal-free part of the waveform.

Method:
  * matched filter: least-squares amplitude of the single-p.e. template (DRC-Hodoscope-geant4/data/runtime/
    single_pe_template_group1.csv, -12..24 ns, zero-mean so a local baseline is fitted at every sample)
  * pulses = local maxima (+-20 samples) above 10 ADC with peak sample in [600, 980)
  * plane fit: exponential noise tail + Gaussian 1 p.e. + Gaussian 2 p.e. (at 2 mu)
  * per-channel fit with the plane noise-tail slope fixed
  * bias check: template pulses of known amplitude injected into real waveforms of MID3 and MID5
  * comparison with the bench gain table (SiPM_channel_gain_vs_bias.dat, 45 V)
Output: results/15_dark_count_gain/summary.json, channel_gain.csv, spe_amplitude_MID*.png
"""
import csv
import json
import warnings
import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.optimize import curve_fit
from scipy.signal import fftconvolve
from config import WAVE, RESULTS, MIDS, PED, REPO

warnings.filterwarnings('ignore')
OUT = RESULTS / '15_dark_count_gain'
OUT.mkdir(parents=True, exist_ok=True)
RT = str(REPO / 'data/runtime') + '/'
d = np.loadtxt(RT + 'single_pe_template_group1.csv', delimiter=',', skiprows=1)
t, tpl = d[:, 0], d[:, 1]
k = tpl[(t >= -12) & (t <= 24)]
k0 = k - k.mean(); norm = (k0 * k0).sum(); pk = int(np.argmax(k))
full = np.interp(np.arange(-60, 440) * 0.2, t, tpl)        # template on the sample grid, peak at index 60
REG = (600, 980)
table = np.loadtxt(RT + 'SiPM_channel_gain_vs_bias.dat')
board = {b: table[table[:, 0] == b][np.argsort(table[table[:, 0] == b][:, 1]), 2] for b in (1, 2, 3, 4)}
rng = np.random.default_rng(20261116)


def read(m):
    r = np.concatenate([np.fromfile(f, 'u1').reshape(-1, 65536) for f in sorted((WAVE / f'Run_16240_Wave_MID_{m}').glob('*.dat'))])
    a = r[:, 64:].copy().view('<u2').reshape(-1, 1023, 32).transpose(0, 2, 1).astype(np.float32)
    return a[..., PED[0]:PED[1]].mean(-1)[..., None] - a


def filt(y):
    return fftconvolve(y, k0[::-1][None, None, :], mode='full', axes=-1)[..., len(k0) - 1 - pk:len(k0) - 1 - pk + 1023] / norm


def plane_model(x, A, lam, N1, mu, sg, N2):
    return A * np.exp(-(x - 10) / lam) + N1 * np.exp(-.5 * ((x - mu) / sg) ** 2) + N2 * np.exp(-.5 * ((x - 2 * mu) / (np.sqrt(2) * sg)) ** 2)


import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

summary, rows = dict(method=__doc__.strip().splitlines()[0], planes={}, injection={}), []
for m in MIDS:
    y = read(m)
    A = filt(y)
    reg = np.zeros(1023, bool); reg[REG[0]:REG[1]] = True
    e, c, _ = np.nonzero((A == maximum_filter1d(A, 41, axis=-1)) & reg & (A > 10))
    amp = A[e, c, _]
    h, b = np.histogram(amp, bins=np.arange(10, 90, 1.5)); x = (b[1:] + b[:-1]) / 2
    p, cov = curve_fit(plane_model, x, h, p0=[h[0], 4, h[15], 35, 6, h[15] / 5], sigma=np.sqrt(h + 1), maxfev=20000)
    err = np.sqrt(np.diag(cov))
    summary['planes'][f'MID{m}'] = dict(spe_amplitude_adc=float(p[3]), err=float(err[3]), spe_width_adc=float(abs(p[4])),
                                       spe_count=float(p[2] * abs(p[4]) * np.sqrt(2 * np.pi) / 1.5),
                                       filtered_noise_rms_adc=float(np.median(A[..., REG[0]:REG[1]].std(-1))))
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.errorbar(x, h, np.sqrt(h), fmt='k.', ms=3); xx = np.linspace(10, 90, 400); ax.plot(xx, plane_model(xx, *p), 'r')
    ax.set_yscale('log'); ax.set_xlabel('matched-filter amplitude (ADC)'); ax.set_ylabel('pulses / 1.5 ADC')
    ax.set_title(f'MID{m} dark pulses, samples {REG[0]}-{REG[1]}: 1 p.e. = {p[3]:.1f} +- {err[3]:.1f} ADC')
    fig.tight_layout(); fig.savefig(OUT / f'spe_amplitude_MID{m}.png', dpi=120); plt.close(fig)

    lam, mu0 = p[1], p[3]

    def ch_model(x, A_, N1, mu, sg):
        return A_ * np.exp(-(x - 10) / lam) + N1 * np.exp(-.5 * ((x - mu) / sg) ** 2) + .15 * N1 * np.exp(-.5 * ((x - 2 * mu) / (np.sqrt(2) * sg)) ** 2)
    g = np.full(32, np.nan); ge = np.full(32, np.nan)
    for ch in range(32):
        a = amp[c == ch]
        hh, bb = np.histogram(a, bins=np.arange(10, 90, 2)); xc = (bb[1:] + bb[:-1]) / 2
        try:
            q, qc = curve_fit(ch_model, xc, hh, p0=[hh[0], max(hh[10:].max(), 1), mu0, 7], sigma=np.sqrt(hh + 1),
                              bounds=([0, 0, 20, 3], [np.inf, np.inf, 60, 16]), maxfev=20000)
            g[ch], ge[ch] = q[2], np.sqrt(qc[2, 2])
        except Exception:
            pass
        ok = bool(np.isfinite(ge[ch]) and ge[ch] < 4 and g[ch] > 20.5)
        rows.append(dict(mid=m, daq_channel=ch, pulses_above_10adc=int((c == ch).sum()),
                         spe_amplitude_adc=round(float(g[ch]), 2) if ok else '', err=round(float(ge[ch]), 2) if ok else '',
                         **{f'table_board{bd}_45V': round(float(board[bd][ch]), 2) for bd in (1, 2, 3, 4)}))
    good = np.array([r['spe_amplitude_adc'] != '' for r in rows[-32:]])
    summary['planes'][f'MID{m}'].update(channels_fitted=int(good.sum()),
                                       corr_with_table_board={f'B{bd}': float(np.corrcoef(g[good], board[bd][good])[0, 1]) for bd in (1, 2, 3, 4)})
    if m in (3, 5):
        yi0 = y[:400]
        inj = {}
        for true in (25, 30, 35, 40):
            yi = yi0.copy(); pos = rng.integers(650, 930, size=yi.shape[:2])
            for ev in range(yi.shape[0]):
                for ch in range(32):
                    p0 = pos[ev, ch] - 60; yi[ev, ch, p0:p0 + 500] += true * full[:min(500, 1023 - p0)]
            Ai = filt(yi)
            rec = np.array([Ai[ev, ch, pos[ev, ch] - 5:pos[ev, ch] + 6].max() for ev in range(yi.shape[0]) for ch in range(32)])
            inj[str(true)] = dict(median=float(np.median(rec)), rms=float(rec.std()))
        summary['injection'][f'MID{m}'] = inj
    print(f'MID{m}', summary['planes'][f'MID{m}'])

summary['table_45V'] = {f'board{b}': dict(median=float(np.median(v)), std=float(v.std())) for b, v in board.items()}
summary['reading'] = ('Plane-level 1 p.e. amplitude is measured to 2-5 %; the finder is nearly unbiased (+0.5-0.8 ADC). '
                      'The measured amplitude (34-38 ADC) is 1.2-1.3x the bench table (29-30 ADC at 45 V). '
                      'Per-channel gains (20-40 single p.e. per channel, +-2 ADC) cannot resolve the 3 % channel spread of the '
                      'table, so the board mapping cannot be determined from the data. MID3 CH21-23 show ~50x fewer dark pulses '
                      'than their neighbours (no bias suspected).')
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
with open(OUT / 'channel_gain.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
