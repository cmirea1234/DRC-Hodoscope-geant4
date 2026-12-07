"""Step 12. Per-channel hit threshold with an equal per-channel fake rate.

Why: the agreed threshold mu + 6.65 sigma uses one N for every channel, but the noise tails differ per channel
(off-window 99.9 % quantile = 2.6 .. 22.8 sigma) and the per-channel fake counts are reproducible across
independent noise windows (variance 2.6x Poisson). So equal N does not mean equal fake rate.

Method:
  noise windows A = [560,700), B = [700,840), C = [840,980)  (140 samples each, same pedestal raw[1:151])
  real particles crossing at a random time inside a noise window (>= 2 planes with a channel above 2 p.e. in that
  window; 5-10 events per window) are removed from that window's noise sample.
  per channel: threshold = (1 - p) quantile of its own noise Q, pooled over A, B, C and all 1,599 events
  alternative (cross-check): 'endpoint' = largest noise Q of the cleaned pooled sample (where the measured noise ends)
  p (common to all channels) is chosen so the plane fake rate measured on a window NOT used for the
  threshold (3-fold: train on two windows, test on the third), mean of 4 planes, PMT 1,344 events = 2 %.
  Signal Q = sum(pedestal - raw[260:400]) as before. Dead MID3 CH1/29 and no-fibre H2 CH7/15/20 excluded from planes.

Outputs (results/12_per_channel_threshold):
  channel_thresholds.csv   per channel: new threshold, old mu+6.65 sigma threshold, p.e., noise passes per window
  p_scan.csv               p -> held-out plane fake rate and signal rates
  summary.json             chosen p, rates (PMT 1,344) for new and old definitions
  event_decisions.csv      per event: PMT flag, plane hits, H1, H2, four-plane (new definition)
"""
import csv
import json
import math
import numpy as np
from config import WAVE, RESULTS, MIDS, NEV, PED, SIG, NO_FIBRE, EVENT_CSV, PE_PLANE

OUT = RESULTS / '12_per_channel_threshold'
OUT.mkdir(parents=True, exist_ok=True)
NOISE = {'A': (560, 700), 'B': (700, 840), 'C': (840, 980)}
TARGET_FAKE_PCT = 2.0
PE = np.array(PE_PLANE)   # per plane, step 62 (was 1628.0)
DEAD = {3: (1, 21, 22, 23, 29)}   # no dark counts (step 15): no bias / not connected suspected
P_GRID = np.round(np.arange(0.0004, 0.00301, 0.0001), 6)


def read_mid(m):
    r = np.concatenate([np.fromfile(f, 'u1').reshape(-1, 65536)
                        for f in sorted((WAVE / f'Run_16240_Wave_MID_{m}').glob('*.dat'))])
    assert np.all(r[:, 18] == m) and np.array_equal(r[:, 7:11].copy().view('<u4').ravel(), np.arange(NEV))
    return r[:, 64:].copy().view('<u2').reshape(-1, 1023, 32).transpose(0, 2, 1).astype(np.float64)


Q = {k: np.zeros((NEV, 4, 32)) for k in ('S', *NOISE)}
for i, m in enumerate(MIDS):
    a = read_mid(m)
    y = a[..., PED[0]:PED[1]].mean(-1)[..., None] - a
    for k, (lo, hi) in (('S', SIG), *NOISE.items()):
        Q[k][:, i] = y[..., lo:hi].sum(-1)
    print(f'MID{m} read')

pmt = np.zeros(NEV, bool)
for r in csv.DictReader(open(EVENT_CSV)):
    pmt[int(r['event'])] = r['PMT_selected'] == '1'
use = np.ones((4, 32), bool)
for i, m in enumerate(MIDS):
    use[i, list(NO_FIBRE.get(m, ())) + list(DEAD.get(m, ()))] = False
# Optional comparison with the previous mu + 6.65 sigma thresholds (step 3 output, not in the repository).
# The new thresholds below do not depend on it; without the file the comparison is skipped.
OLD_CSV = RESULTS / '03_threshold_scan_and_final/final_channel_thresholds.csv'
old = None
if OLD_CSV.exists():
    old = np.zeros((4, 32))
    for r in csv.DictReader(open(OLD_CSV)):
        old[MIDS.index(int(r['mid'])), int(r['channel'])] = float(r['threshold'])
else:
    print(f'note: {OLD_CSV} not found - skipping the comparison with the old mu + 6.65 sigma thresholds')


def plane_hits(q, T):
    return ((q > T) & use).any(2)


# remove real particles that crossed during a noise window
particle = {k: ((Q[k] > 2 * PE[None, :, None]) & use).any(2).sum(1) >= 2 for k in NOISE}
clean = {k: Q[k][~particle[k]] for k in NOISE}
clean_pmt = {k: pmt[~particle[k]] for k in NOISE}


def thresholds(windows, p):
    return np.quantile(np.concatenate([clean[k] for k in windows]), 1 - p, axis=0)


def endpoint(windows):
    return np.concatenate([clean[k] for k in windows]).max(axis=0)


def heldout_fake_of(make):
    return np.mean([plane_hits(clean[t], make([k for k in NOISE if k != t]))[clean_pmt[t]].mean(0) * 100
                    for t in NOISE], axis=0)


def heldout_fake(p):
    return heldout_fake_of(lambda ws: thresholds(ws, p))


def wilson(k, n, z=1.0):
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return [100 * (c - h), 100 * (c + h)]


def rates(T):
    h = plane_hits(Q['S'], T)[pmt]
    h1, h2 = h[:, 0] & h[:, 1], h[:, 2] & h[:, 3]
    f = h1 & h2
    n = len(h)
    out = {f'MID{m}': dict(k=int(h[:, i].sum()), pct=100 * h[:, i].mean()) for i, m in enumerate(MIDS)}
    for name, k, d in (('H1', h1.sum(), n), ('H2', h2.sum(), n), ('four', f.sum(), n),
                       ('H1_given_H2', f.sum(), h2.sum()), ('H2_given_H1', f.sum(), h1.sum())):
        out[name] = dict(k=int(k), n=int(d), pct=100 * k / d, wilson68=wilson(int(k), int(d)))
    return out


scan = []
for p in P_GRID:
    fk = heldout_fake(p)
    r = rates(thresholds(NOISE, p))
    scan.append(dict(p_per_channel_pct=100 * p, fake_heldout_plane_mean_pct=float(fk.mean()),
                     **{f'fake_MID{m}_pct': float(fk[i]) for i, m in enumerate(MIDS)},
                     **{k: round(v['pct'], 3) for k, v in r.items()}))
# chosen p: largest p whose held-out fake rate <= target
chosen = max((s for s in scan if s['fake_heldout_plane_mean_pct'] <= TARGET_FAKE_PCT), key=lambda s: s['p_per_channel_pct'])
p = chosen['p_per_channel_pct'] / 100
T = thresholds(NOISE, p)
with open(OUT / 'p_scan.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(scan[0])); w.writeheader(); w.writerows(scan)

old_fake = {k: (plane_hits(clean[k], old)[clean_pmt[k]].mean(0) * 100).tolist() for k in NOISE} if old is not None else None
TE = endpoint(NOISE)
fe = heldout_fake_of(endpoint)
summary = dict(
    method='per-channel (1-p) quantile of own noise Q pooled over windows A,B,C; p common; 3-fold held-out fake',
    noise_windows=NOISE, signal_window=SIG, target_fake_plane_mean_pct=TARGET_FAKE_PCT,
    particle_events_removed_from_noise={k: int(v.sum()) for k, v in particle.items()},
    p_per_channel_pct=100 * p, fake_heldout=dict((k, v) for k, v in chosen.items() if k.startswith('fake')),
    threshold_pe=dict(median=float(np.median((T / PE[:, None])[use])), min=float((T / PE[:, None])[use].min()), max=float((T / PE[:, None])[use].max())),
    new=rates(T),
    endpoint=dict(definition='largest noise Q of the cleaned pooled A/B/C sample, per channel',
                  threshold_pe=dict(median=float(np.median((TE / PE[:, None])[use])), min=float((TE / PE[:, None])[use].min()),
                                    max=float((TE / PE[:, None])[use].max())),
                  fake_heldout_plane_mean_pct=float(fe.mean()),
                  fake_heldout_by_plane_pct={f'MID{m}': float(fe[i]) for i, m in enumerate(MIDS)},
                  rates=rates(TE)),
    old_mu_6p65_sigma=(dict(rates=rates(old), actual_fake_by_window_pct=old_fake,
                            actual_fake_mean_pct=float(np.mean([np.mean(v) for v in old_fake.values()])),
                            note='03_sigma_scan reported 2 % using off-window-fitted mu/sigma, not the applied thresholds')
                       if old is not None else 'skipped: step-3 threshold file not available'),
    events='PMT-selected 1,344', excluded=dict(dead=DEAD, no_fibre=NO_FIBRE))
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')

with open(OUT / 'channel_thresholds.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['mid', 'channel', 'used_in_plane', 'threshold', 'threshold_pe', 'endpoint_threshold',
                'endpoint_threshold_pe', 'old_threshold', 'old_threshold_pe',
                'noise_pass_A', 'noise_pass_B', 'noise_pass_C', 'signal_pass_PMT', 'signal_pass_PMT_endpoint'])
    for i, m in enumerate(MIDS):
        for c in range(32):
            w.writerow([m, c, int(use[i, c]), round(T[i, c], 1), round(T[i, c] / PE[i], 3), round(TE[i, c], 1),
                        round(TE[i, c] / PE[i], 3), *((round(old[i, c], 1), round(old[i, c] / PE[i], 3)) if old is not None else ('', '')), *[int((clean[k][:, i, c] > T[i, c]).sum()) for k in NOISE],
                        int((Q['S'][pmt, i, c] > T[i, c]).sum()), int((Q['S'][pmt, i, c] > TE[i, c]).sum())])

# ---- per-channel intADC histograms: signal window, noise windows, the three thresholds ----
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
bins = np.arange(-3000, 25000, 250)
for i, m in enumerate(MIDS):
    with PdfPages(OUT / f'intADC_threshold_MID{m}.pdf') as pdf:
        fig, axs = plt.subplots(8, 4, figsize=(16, 24))
        for c in range(32):
            ax = axs[c // 4, c % 4]
            s = Q['S'][pmt, i, c]
            noise = np.concatenate([clean[k][:, i, c] for k in NOISE])
            ax.hist(s, bins=bins, histtype='step', color='k', label='signal window 260-399 (PMT 1,344)')
            ax.hist(noise, bins=bins, weights=np.full(len(noise), len(s) / len(noise)), histtype='stepfilled',
                    alpha=.35, color='tab:blue', label='noise windows A/B/C, particles removed (scaled)')
            ax.axvline(T[i, c], color='r', lw=1.5, label=f'quantile p={100 * p:.2f}%')
            ax.axvline(TE[i, c], color='m', lw=1.5, ls='-.', label='noise endpoint (max)')
            if old is not None:
                ax.axvline(old[i, c], color='orange', ls='--', lw=1, label='old mu+6.65 sigma')
            for k in range(1, 6):
                ax.axvline(k * PE[i], color='g', ls=':', lw=.6)
            ax.set_yscale('log'); ax.set_ylim(.5, 2000)
            tag = '' if use[i, c] else ' (excluded)'
            ax.set_title(f'MID{m} CH{c}{tag}: quantile {T[i, c] / PE[i]:.2f} / endpoint {TE[i, c] / PE[i]:.2f} p.e.', fontsize=9)
            if c == 0:
                ax.legend(fontsize=6)
        fig.suptitle(f'MID{m} intADC (sum of pedestal - raw over 140 samples), log y; green dotted = 1..5 p.e. '
                     f'(1 p.e. = {PE[i]:.0f}, step 62)', fontsize=12)
        fig.tight_layout(rect=(0, 0, 1, .98)); pdf.savefig(fig); plt.close(fig)

h = plane_hits(Q['S'], T)
with open(OUT / 'event_decisions.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    he = plane_hits(Q['S'], TE)
    w.writerow(['event', 'PMT_selected', *[f'MID{m}_hit' for m in MIDS], 'H1', 'H2', 'four_plane',
                *[f'MID{m}_hit_endpoint' for m in MIDS]])
    for e in range(NEV):
        h1, h2 = h[e, 0] & h[e, 1], h[e, 2] & h[e, 3]
        w.writerow([e, int(pmt[e]), *map(int, h[e]), int(h1), int(h2), int(h1 & h2), *map(int, he[e])])
print(json.dumps(dict(p_pct=100 * p, fake=chosen['fake_heldout_plane_mean_pct'],
                      new={k: round(v['pct'], 1) for k, v in summary['new'].items()},
                      **(dict(old={k: round(v['pct'], 1) for k, v in summary['old_mu_6p65_sigma']['rates'].items()},
                              old_actual_fake=summary['old_mu_6p65_sigma']['actual_fake_mean_pct']) if old is not None else {})), indent=1))
