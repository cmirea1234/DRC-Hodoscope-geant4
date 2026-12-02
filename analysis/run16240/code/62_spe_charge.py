"""Step 62. 1 p.e. CHARGE (ADC x sample, 140-sample window) measured directly from dark-count pulses.

Replaces the inherited 1 p.e. = 1,628 (= legacy 1,770 x 0.92, legacy = bench gain 29 ADC x template area 61 samples),
which used no Run 16240 single-p.e. measurement.

Method:
  * pulses: same as step 15 (matched-filter amplitude A, local max +-20 samples, A > 10 ADC), peak in the
    signal-free region; the 140-sample window must lie inside [560, 1023)
  * window placement: the same offset from the pulse peak as muon pulses have in the signal window 260-399
    (median peak position of large muon pulses, matched-filter peak)
  * isolation: no other pulse (A > 10) inside the window -> Q is one dark pulse
  * baseline: per channel, median Q of pulse-free 140-sample windows in the same region is subtracted
  * Q = sum(pedestal - raw) over the window, pedestal = mean(raw[1:151]) as in the data definition
  * plane fit of Q: exponential noise tail + Gaussian 1 p.e. + Gaussian 2 p.e. (mean 2 mu, width sqrt2 sigma)
  * cross-check: average waveform of pulses with A in [mu, mu + 1.5 sigma] (step-15 1 p.e. height, little noise
    contamination); its window area / its peak = single-p.e. width in samples; x step-15 height = 1 p.e. charge
  * per channel: same fit with the plane noise slope and 1 p.e. width fixed (free: noise norm, N1, mu, N2)
Output: results/62_spe_charge/summary.json, spe_charge_table.csv, channel_spe_charge.csv, spe_charge_MID*.png
"""
import json
import warnings
import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.optimize import curve_fit
from scipy.signal import fftconvolve
from config import WAVE, RESULTS, MIDS, PED, SIG, REPO

warnings.filterwarnings('ignore')
OUT = RESULTS / '62_spe_charge'
OUT.mkdir(parents=True, exist_ok=True)
d = np.loadtxt(str(REPO / 'data/runtime') + '/single_pe_template_group1.csv', delimiter=',', skiprows=1)
t, tpl = d[:, 0], d[:, 1]
k = tpl[(t >= -12) & (t <= 24)]
k0 = k - k.mean(); norm = (k0 * k0).sum(); pk = int(np.argmax(k))
L = SIG[1] - SIG[0]                       # 140
LO, HI = 560, 1023                        # dark windows must lie here (after the muon pulse tail)
S15 = json.loads((RESULTS / '15_dark_count_gain/summary.json').read_text())['planes']


def read(m):
    r = np.concatenate([np.fromfile(f, 'u1').reshape(-1, 65536) for f in sorted((WAVE / f'Run_16240_Wave_MID_{m}').glob('*.dat'))])
    a = r[:, 64:].copy().view('<u2').reshape(-1, 1023, 32).transpose(0, 2, 1).astype(np.float32)
    return a[..., PED[0]:PED[1]].mean(-1)[..., None] - a


def filt(y):
    return fftconvolve(y, k0[::-1][None, None, :], mode='full', axes=-1)[..., len(k0) - 1 - pk:len(k0) - 1 - pk + 1023] / norm


def model(x, A, lam, N1, mu, sg, N2):
    return A * np.exp(-x / lam) + N1 * np.exp(-.5 * ((x - mu) / sg) ** 2) + N2 * np.exp(-.5 * ((x - 2 * mu) / (np.sqrt(2) * sg)) ** 2)


import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

chan_rows = []
summary = dict(method=__doc__.strip().splitlines()[0], window_samples=L, planes={})
for m in MIDS:
    y = read(m); A = filt(y)
    cy = np.concatenate([np.zeros(y.shape[:2] + (1,), np.float32), np.cumsum(y, -1)], -1)   # window sums
    ismax = (A == maximum_filter1d(A, 41, axis=-1)) & (A > 10)
    # muon pulse position in the signal window: large pulses (A > 300 ADC) peaking inside 260-399
    sig = ismax.copy(); sig[..., :SIG[0]] = False; sig[..., SIG[1]:] = False
    e, c, p = np.nonzero(sig & (A > 300))
    off = int(np.median(p)) - SIG[0]            # peak sample minus window start
    # dark pulses whose aligned window lies in [LO, HI)
    reg = np.zeros(1023, bool); reg[LO + off:HI - L + off + 1] = True
    e, c, p = np.nonzero(ismax & reg[None, None])
    s = p - off
    cnt = np.concatenate([np.zeros(ismax.shape[:2] + (1,), int), np.cumsum(ismax, -1)], -1)
    iso = (cnt[e, c, s + L] - cnt[e, c, s]) == 1
    # also exclude pulses whose tail from an earlier pulse (within 60 samples before window) leaks in
    pre = np.maximum(s - 60, 0)
    iso &= (cnt[e, c, s] - cnt[e, c, pre]) == 0
    e, c, p, s = e[iso], c[iso], p[iso], s[iso]
    amp = A[e, c, p]
    Q = cy[e, c, s + L] - cy[e, c, s]
    # baseline: pulse-free windows, per channel
    base = np.zeros(32)
    for ch in range(32):
        st = np.arange(LO, HI - L + 1, 20)
        busy = (cnt[:, ch, st + L] - cnt[:, ch, st]) > 0
        pre0 = (cnt[:, ch, st] - cnt[:, ch, np.maximum(st - 60, 0)]) > 0
        q0 = cy[:, ch, st + L] - cy[:, ch, st]
        base[ch] = np.median(q0[~busy & ~pre0])
    Q = Q - base[c]
    h, b = np.histogram(Q, bins=np.arange(-1000, 8000, 100)); x = (b[1:] + b[:-1]) / 2
    sel = x > 300
    p0 = [h[sel][0], 500, h[(x > 2000) & (x < 3500)].max(), 2700, 600, h[(x > 2000) & (x < 3500)].max() / 6]
    par, cov = curve_fit(model, x[sel], h[sel], p0=p0, sigma=np.sqrt(h[sel] + 1), maxfev=50000)
    err = np.sqrt(np.diag(cov))
    mu_a = S15[f'MID{m}']['spe_amplitude_adc']; sg_a = S15[f'MID{m}']['spe_width_adc']
    band = (amp > mu_a) & (amp < mu_a + 1.5 * sg_a) & (s >= 40) & (s + L + 40 <= 1023)
    W = np.stack([y[ei, ci, si - 40:si + L + 40] for ei, ci, si in zip(e[band], c[band], s[band])]).mean(0) - base[c[band]].mean() / L
    W = W - np.median(np.concatenate([W[:20], W[-20:]]))
    width = float(W[40:40 + L].sum() / W.max())
    summary['planes'][f'MID{m}'] = dict(
        spe_charge=float(par[3]), err=float(err[3]), spe_charge_width=float(abs(par[4])),
        n_isolated_pulses=int(len(Q)), muon_peak_offset_in_window=off,
        avg_waveform_pulses=int(band.sum()), avg_waveform_area_over_peak=width,
        cross_check_charge=width * mu_a, spe_amplitude_adc_step15=mu_a,
        ratio_to_1628=float(par[3] / 1628.0))
    for ch in range(32):
        hc, _ = np.histogram(Q[c == ch], bins=b)
        f = lambda x, A_, N1, mu, N2: model(x, A_, par[1], N1, mu, abs(par[4]), N2)
        try:
            pc, cc = curve_fit(f, x[sel], hc[sel], p0=[hc[sel][0], max(hc[(x > 1800) & (x < 2800)].max(), 1), par[3], 1],
                               sigma=np.sqrt(hc[sel] + 1), bounds=([0, 0, 1000, 0], [np.inf, np.inf, 4000, np.inf]), maxfev=20000)
            ec = float(np.sqrt(cc[2, 2]))
        except Exception:
            pc, ec = [np.nan] * 4, np.nan
        n1 = float(pc[1] * abs(par[4]) * np.sqrt(2 * np.pi) / 100) if np.isfinite(pc[1]) else np.nan
        chan_rows.append([m, ch, int((c == ch).sum()), round(float(pc[2]), 1), round(ec, 1), round(n1, 1)])
    print(m, summary['planes'][f'MID{m}'], flush=True)
    fig, ax = plt.subplots(1, 3, figsize=(16, 4))
    ax[0].errorbar(x, h, np.sqrt(h), fmt='k.', ms=3); xx = np.linspace(300, 8000, 400)
    ax[0].plot(xx, model(xx, *par), 'r'); ax[0].axvline(1628, color='b', ls='--', label='old 1,628')
    ax[0].set_yscale('log'); ax[0].set_ylim(0.5, None); ax[0].set_xlabel('Q in 140-sample window (ADC x sample)')
    ax[0].set_ylabel('pulses / 100'); ax[0].legend()
    ax[0].set_title(f'MID{m} isolated dark pulses: 1 p.e. = {par[3]:.0f} +- {err[3]:.0f}')
    ax[1].hist2d(amp, Q, bins=[np.arange(10, 100, 1.5), np.arange(-1000, 8000, 100)], cmap='viridis', cmin=1)
    ax[1].axvline(mu_a, color='r', ls=':'); ax[1].axhline(par[3], color='r', ls=':')
    ax[1].set_xlabel('matched-filter amplitude (ADC)'); ax[1].set_ylabel('Q (ADC x sample)')
    ax[1].set_title(f'MID{m} amplitude vs charge (red: 1 p.e.)')
    ax[2].plot(np.arange(-40, L + 40) - off, W, 'k'); ax[2].axvspan(-off, L - off, color='y', alpha=.3, label='140-sample window')
    ax[2].set_xlabel('sample - pulse peak'); ax[2].set_ylabel('mean pedestal - raw (ADC)'); ax[2].legend()
    ax[2].set_title(f'avg 1 p.e. pulse ({band.sum()}): area/peak = {width:.0f} -> {width*mu_a:.0f}')
    fig.tight_layout(); fig.savefig(OUT / f'spe_charge_MID{m}.png', dpi=120); plt.close(fig)
    del y, A, cy, cnt

(OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
import csv
with open(OUT / 'channel_spe_charge.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['mid', 'channel', 'isolated_pulses', 'spe_charge', 'err', 'n_1pe_fit']); w.writerows(chan_rows)
