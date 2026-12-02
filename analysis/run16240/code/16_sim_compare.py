"""Step 16. Simulation with exactly the data criterion of steps 12-15.

Simulation -> data-like Q per DAQ channel:
  Q_sim = noiseless peak (ADC, simulation gain table) x gain correction x R_m + real noise
    gain correction = measured 1 p.e. amplitude of the plane (step 15) / simulation gain of the channel
                      ('table' variant: 1, i.e. keep the bench gain table)
    R_m   = data median Q/peak of large pulses of the MID (pulse-shape factor, 77-80 samples)
    noise = Q of the same DAQ channel in a noise window A/B/C of a random data event (particles removed, step 12)
  hit = Q_sim > the step-12 threshold of that DAQ channel; MID3 CH1/21/22/23/29 and H2 no-fibre channels excluded.

Plane correspondence, from the step-14 tests:
  'direct' : MID3=H1X, MID13=H1Y, MID5=H2X, MID7=H2Y; simulated planes read as MID13/MID7 mirrored
  'swapped': both modules X<->Y (MID3=H1Y, MID13=H1X, MID5=H2Y, MID7=H2X); planes read as MID13/MID7 mirrored
  Both reproduce the parallel pairs, the correlation signs and the empty-edge directions. 'swapped' (main) also
  reproduces the correlation strengths (data -0.52/-0.82; swapped -0.60/-0.88; direct -0.89/-0.54) and gives
  uniform data/simulation plane ratios. An H1-only swap is excluded: it makes MID3 and MID5 perpendicular.
Output: results/16_sim_compare/summary.json, rates.csv, order_checks.json, occupancy_MID*.png
"""
import collections
import csv
import json
import numpy as np
import uproot
from pathlib import Path
from config import WAVE, RESULTS, MIDS, NEV, PED, SIG, NO_FIBRE, RUN, EVENT_CSV, REPO, CALIB, PE_PLANE

OUT = RESULTS / '16_sim_compare'
OUT.mkdir(parents=True, exist_ok=True)
CAMPAIGNS = {'main': ['run16240_muons_uniform_5000_20261113', 'run16240_muons_uniform_500_20261113'],
             'measured_length': ['run16240_muons_uniform_len170_20261116']}
CMAP = json.loads((CALIB / 'RUN16240_CHANNEL_MAP.json').read_text())
K = 20
NOISE = {'A': (560, 700), 'B': (700, 840), 'C': (840, 980)}
PE = np.array(PE_PLANE)   # per plane, step 62 (was 1628.0)
rng = np.random.default_rng(16240016)

# ---------------- data side ----------------
TH = {(int(r['mid']), int(r['channel'])): r for r in csv.DictReader(open(RESULTS / '12_per_channel_threshold/channel_thresholds.csv'))}
T = {'quantile': np.array([[float(TH[(m, c)]['threshold']) for c in range(32)] for m in MIDS]),
     'endpoint': np.array([[float(TH[(m, c)]['endpoint_threshold']) for c in range(32)] for m in MIDS])}
USE = np.array([[TH[(m, c)]['used_in_plane'] == '1' for c in range(32)] for m in MIDS])
SPE = np.array([json.loads((RESULTS / '15_dark_count_gain/summary.json').read_text())['planes'][f'MID{m}']['spe_amplitude_adc'] for m in MIDS])
pmt = np.zeros(NEV, bool)
for r in csv.DictReader(open(EVENT_CSV)):
    pmt[int(r['event'])] = r['PMT_selected'] == '1'

QS = np.zeros((NEV, 4, 32)); QN = {k: np.zeros((NEV, 4, 32)) for k in NOISE}; R = np.zeros(4)
for i, m in enumerate(MIDS):
    raw = np.concatenate([np.fromfile(f, 'u1').reshape(-1, 65536) for f in sorted((WAVE / f'Run_16240_Wave_MID_{m}').glob('*.dat'))])
    a = raw[:, 64:].copy().view('<u2').reshape(-1, 1023, 32).transpose(0, 2, 1).astype(np.float64)
    y = a[..., PED[0]:PED[1]].mean(-1)[..., None] - a
    QS[:, i] = y[..., SIG[0]:SIG[1]].sum(-1)
    for k, (lo, hi) in NOISE.items():
        QN[k][:, i] = y[..., lo:hi].sum(-1)
    peak = y[..., SIG[0]:SIG[1]].max(-1)
    big = (QS[:, i] > 10 * PE[i]) & USE[i][None]
    R[i] = np.median(QS[:, i][big] / peak[big])
noise_pool = np.concatenate([QN[k][~(((QN[k] > 2 * PE[None, :, None]) & USE).any(2).sum(1) >= 2)] for k in NOISE])   # particles removed

cm = list(csv.DictReader(open(CALIB / 'channel_map.csv')))
rf = np.array([int(r['round_fibre_1_based']) for r in cm])
sf = np.array([int(r['square_fibre_1_based']) if r['square_has_fibre'] == '1' else -1 for r in cm])


def stagger_of(H):
    s = H.sum(1) == 2
    d = collections.Counter(int(abs(np.diff(rf[H[e]])[0])) for e in np.where(s)[0])
    return (+1 if d.get(15, 0) > d.get(17, 0) else -1), dict(sorted(d.items()))


def positions(stag):
    first = rf <= 16
    j = np.where(first, rf, rf - 16)
    return [np.where(first, 2 * j, 2 * j + stag[0]).astype(float), np.where(first, 2 * j, 2 * j + stag[1]).astype(float),
            sf * 2.0, sf * 2.0]


def order_checks(H, W):
    """H, W: [events, 4, 32] hits and weights in DAQ order (planes MID3, MID13, MID5, MID7)."""
    s0, d0 = stagger_of(H[:, 0]); s1, d1 = stagger_of(H[:, 1])
    POS = positions((s0, s1))

    def cen(p, e):
        w = W[e, p] * H[e, p]
        return (w * POS[p]).sum(1) / w.sum(1)
    corr = {}
    for a, b in ((0, 2), (1, 3), (0, 3), (1, 2)):
        e = np.where(H[:, a].any(1) & H[:, b].any(1))[0]
        corr[f'MID{MIDS[a]}-MID{MIDS[b]}'] = float(np.corrcoef(cen(a, e), cen(b, e))[0, 1])
    skew = {}
    for p in range(4):
        ok = [c for c in range(32) if USE[p, c]]
        lo, hi = POS[p][ok].min(), POS[p][ok].max()
        e = np.where(H[:, p].any(1))[0]
        skew[f'MID{MIDS[p]}'] = float((cen(p, e).mean() - lo) / (hi - lo))
    return dict(stagger={'MID3': s0, 'MID13': s1}, two_hit_diffs={'MID3': d0, 'MID13': d1}, corr=corr, skew=skew), POS


# ---------------- simulation side ----------------
def daq_of_local(sim_plane, mirror):
    if sim_plane < 2:
        base = CMAP['round_daq_of_local']
        return [base[31 - k] for k in range(32)] if mirror else list(base)
    base = CMAP['square_daq_of_local']
    return [base[28 - k] if k < 29 else base[k] for k in range(32)] if mirror else list(base)


MAPS = {'direct': dict(sim_plane=(0, 1, 2, 3), mirror=(False, True, False, True)),
        'swapped': dict(sim_plane=(1, 0, 3, 2), mirror=(False, True, False, True))}


def load(campaign_list):
    P, G = [], []
    for c in campaign_list:
        for job in sorted((REPO / 'runs' / c).glob('task_*')):
            v = job / 'VALIDATION.json'
            if not (v.exists() and json.loads(v.read_text()).get('status') == 'PASS'):
                continue
            with uproot.open(job / 'result.root') as f:
                ch = f['channels'].arrays(['event', 'plane', 'local_channel', 'noiseless_adc', 'gain_adc_per_pe'], library='np')
            o = np.lexsort((ch['local_channel'], ch['plane'], ch['event'])); n = len(o) // 128
            P.append(ch['noiseless_adc'][o].reshape(n, 4, 32)); G.append(ch['gain_adc_per_pe'][o].reshape(n, 4, 32)[0])
    return np.concatenate(P), np.mean(G, 0)


def to_daq(Pl, Gl, mp):
    Pd = np.zeros_like(Pl); Gd = np.ones((4, 32))
    for i in range(4):
        sp = mp['sim_plane'][i]; d = daq_of_local(sp, mp['mirror'][i])
        Pd[:, i, d] = Pl[:, sp, :]; Gd[i, d] = Gl[sp, :]
    return Pd, Gd


def rates(h):
    h1, h2 = h[..., 0] & h[..., 1], h[..., 2] & h[..., 3]
    f = h1 & h2
    out = {f'MID{m}': float(100 * h[..., i].mean()) for i, m in enumerate(MIDS)}
    out.update(H1=float(100 * h1.mean()), H2=float(100 * h2.mean()), four=float(100 * f.mean()),
               H1_given_H2=float(100 * f.sum() / h2.sum()), H2_given_H1=float(100 * f.sum() / h1.sum()))
    return out


def sim_hits(Pd, Gd, gain, thr):
    corr = (SPE[:, None] / Gd) if gain == 'measured' else np.ones((4, 32))
    q0 = Pd * (corr * R[:, None])[None]
    hs, qs = [], []
    for _ in range(K):
        q = q0 + noise_pool[rng.integers(0, len(noise_pool), len(q0))]
        hs.append((q > T[thr][None]) & USE[None]); qs.append(q)
    return np.stack(hs), np.stack(qs)


data_h = (QS > T['quantile'][None]) & USE[None]
data_checks, POS = order_checks(data_h[pmt], QS[pmt])
summary = dict(R_Q_over_peak=R.tolist(), spe_measured_adc=SPE.tolist(), K_noise_overlays=K,
               data=dict(quantile=rates(data_h[pmt].any(2)), endpoint=rates(((QS > T['endpoint'][None]) & USE[None])[pmt].any(2)),
                         events=int(pmt.sum())),
               order_checks=dict(data=data_checks), sim={})
rows = []
for cname, clist in CAMPAIGNS.items():
    Pl, Gl = load(clist)
    summary['sim'][cname] = dict(events=len(Pl))
    for mname, mp in MAPS.items():
        Pd, Gd = to_daq(Pl, Gl, mp)
        if cname == 'main':
            h, q = sim_hits(Pd, Gd, 'measured', 'quantile')
            summary['order_checks'][f'sim_{mname}'] = order_checks(h[0], q[0])[0]
        for gain in ('measured', 'table'):
            for thr in ('quantile', 'endpoint'):
                h, _ = sim_hits(Pd, Gd, gain, thr)
                r = rates(h.any(3))
                summary['sim'][cname][f'{mname}/{gain}/{thr}'] = r
                rows.append(dict(sample=cname, events=len(Pl), mapping=mname, gain=gain, threshold=thr, **{k: round(v, 2) for k, v in r.items()}))
                if cname == 'main' and mname == 'swapped' and gain == 'measured' and thr == 'quantile':
                    occ_sim = h.mean((0, 1)) * 100
for thr in ('quantile', 'endpoint'):
    rows.append(dict(sample='DATA', events=int(pmt.sum()), mapping='-', gain='-', threshold=thr,
                     **{k: round(v, 2) for k, v in summary['data'][thr].items()}))
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
with open(OUT / 'rates.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

# occupancy along the plane (data vs simulation, direct / measured gain / quantile)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
occ_data = data_h[pmt].mean(0) * 100
fig, axs = plt.subplots(2, 2, figsize=(13, 8))
for i, m in enumerate(MIDS):
    ax = axs[i // 2, i % 2]
    ok = [c for c in np.argsort(POS[i]) if USE[i, c]]
    x = POS[i][ok] / 2
    ax.plot(x, occ_data[i, ok], 'ko-', ms=3, label=f'data ({int(pmt.sum())} PMT triggers)')
    ax.plot(x, occ_sim[i, ok], 'r^-', ms=3, label=f'simulation ({summary["sim"]["main"]["events"]} T1&T2)')
    ax.set_title(f'MID{m}: hit fraction per channel vs fibre position'); ax.set_xlabel('position (fibre pitch, increasing fibre number)')
    ax.set_ylabel('% of triggers'); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(OUT / 'occupancy_data_vs_sim.png', dpi=120)
for r in rows:
    print(r)
print(json.dumps(summary['order_checks'], indent=1))
