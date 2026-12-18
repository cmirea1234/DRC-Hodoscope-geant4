"""Step 23. Paper figures (Sae Mulli style: axis titles 'Variable [unit]', English, US spelling, vector PDF + 300 dpi PNG).

Simulation sample = the analysis sample of steps 16-21 (simdata.load_sim: PASS tasks of the configured campaigns, T1&T2).
Active region of a plane: the primary track length in the active fibre core > 0 (mid*_primary_active_core_track_mm).

  acceptance_breakdown   simulated triggers: all four active regions / H2 only / H1 only / neither (H1 = both H1 planes)
  zenith_dependence      vs zenith angle: (a) fraction crossing the active regions, (b) efficiency when crossing all four (f = 1)
  threshold_scan         data vs per-channel noise quantile p: (a) plane hit fraction per trigger, (b) held-out noise
                         hit fraction per plane (3-fold over the noise windows, as step 12); chosen p (step 12 summary) marked
  ks_vs_f                step-17 KS distance vs f per plane, minimum and bootstrap 16-84% range
  efficiency_vs_f        normal incidence (zenith < 5 deg, all four active regions crossed) efficiency vs f (same f on all planes)
  hit_fractions          per-trigger plane and coincidence fractions: data, simulation f = 1, simulation with step-17 f
  (response_vs_dt moved to step 24)
Output: results/23_paper_figures/*.pdf, *.png, summary.json
"""
import csv
import json
import numpy as np
import matplotlib
import matplotlib.ticker
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from config import F_SUMMARY, RESULTS, MIDS, NEV, PED
from inputs import read_wave
from simdata import criterion, load_data, load_sim, sim_q, MAP, NOISE, PE

from figure_options import figure_options, PLANE_NAMES

OUT, SUMMARY, FORMATS, LABELS = figure_options('23_paper_figures')
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(16240023)
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
                     'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'lines.linewidth': 1.4,
                     'pdf.fonttype': 42})
CP = {'MID3': '#1f5fa8', 'MID13': '#73a9dc', 'MID5': '#c8501e', 'MID7': '#eea06b', 'H1': '#1f5fa8', 'H2': '#c8501e',
      'four': '#2e8b57'}
LAB = {'H1': 'H1 (X–Y)', 'H2': 'H2 (X–Y)', 'four': 'All four planes'}
for m, name in PLANE_NAMES.items():
    LAB[f'MID{m}'] = name if LABELS[m] == name else f'MID{m} ({name})'
PL = ['MID3', 'MID13', 'MID5', 'MID7']
summary = {}


def save(fig, name):
    for ext in FORMATS:
        fig.savefig(OUT / f'{name}.{ext}', dpi=300, bbox_inches='tight', pad_inches=0.02)
    plt.close(fig)


def wilson(k, n, z=1.0):
    k, n = np.asarray(k, float), np.asarray(n, float)
    n = np.where(n > 0, n, np.nan)  # Empty bins have no estimate or interval.
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; w = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * p, 100 * (c - w), 100 * (c + w)


T, USE, SPE, F = criterion()
QS, pmt, R, noise = load_data(USE)
TRK = [f'mid{m}_primary_active_core_track_mm' for m in (1, 9, 15, 13)]
Pd, Gd, E = load_sim(('primary_zenith_deg', *TRK))
cross = np.stack([E[TRK[MAP['sim_plane'][i]]] > 0 for i in range(4)], 1)       # data-plane order
zen = E['primary_zenith_deg']
c1, c2 = cross[:, 0] & cross[:, 1], cross[:, 2] & cross[:, 3]
NS = len(zen)


def bin_percentages(values):
    """Represent undefined percentages as JSON null, preserving all measured bins."""
    return [value if np.isfinite(value) else None for value in np.round(values, 2).tolist()]


def planes(h):
    pl = h.any(2); h1 = pl[:, 0] & pl[:, 1]; h2 = pl[:, 2] & pl[:, 3]
    return dict(MID3=pl[:, 0], MID13=pl[:, 1], MID5=pl[:, 2], MID7=pl[:, 3], H1=h1, H2=h2, four=h1 & h2)


def sim_eff(fvec, sel, K=4):
    """efficiency per key (mean over K noise overlays) for the events in sel"""
    acc = {k: 0. for k in (*PL, 'H1', 'H2', 'four')}
    for _ in range(K):
        h = (sim_q(Pd, Gd, SPE, R, noise, fvec, rng) > T[None]) & USE[None]
        for k, v in planes(h).items():
            acc[k] += v[sel].mean() / K
    return acc


# ---------------- acceptance breakdown ----------------
cats = [('All four\nactive regions', c1 & c2), ('H2 only', c2 & ~c1), ('H1 only', c1 & ~c2), ('Neither', ~c1 & ~c2)]
fig, ax = plt.subplots(figsize=(3.4, 2.5))
v = [100 * m.mean() for _, m in cats]
bars = ax.bar(range(4), v, 0.6, color=['#2e8b57', '#c8501e', '#1f5fa8', '#9a9a9a'])
for b, (_, m), val in zip(bars, cats, v):
    ax.text(b.get_x() + b.get_width() / 2, val + 1.5, f'{val:.1f}\n({int(m.sum()):,})', ha='center', va='bottom', fontsize=7.5)
ax.set_xticks(range(4)); ax.set_xticklabels([c for c, _ in cats]); ax.set_ylabel('Fraction [%]'); ax.set_ylim(0, max(v) * 1.25)
save(fig, 'acceptance_breakdown')
summary['acceptance_breakdown'] = dict(sim_triggers=NS, **{c.replace('\n', ' '): dict(n=int(m.sum()), pct=round(100 * m.mean(), 2)) for c, m in cats},
                                       note='H1 (H2) = both planes of the module crossed in their active regions')

# ---------------- zenith dependence ----------------
ZB = np.array([0, 5, 10, 15, 20, 25, 30, 40])
zc = 0.5 * (ZB[1:] + ZB[:-1]); zi = np.digitize(zen, ZB) - 1
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.7))
zsum = {'bins_deg': ZB.tolist(), 'acceptance': {}, 'efficiency_f1': {}}
for k, m in (('H1', c1), ('H2', c2), ('four', c1 & c2)):
    n = np.array([(zi == b).sum() for b in range(len(zc))]); kk = np.array([(m & (zi == b)).sum() for b in range(len(zc))])
    p, lo, hi = wilson(kk, n)
    axs[0].errorbar(zc, p, [p - lo, hi - p], xerr=np.diff(ZB) / 2, fmt='o', ms=3, color=CP[k], label=LAB[k] if k != 'four' else 'All four active regions', capsize=0)
    zsum['acceptance'][k] = dict(n=n.tolist(), k=kk.tolist(), pct=bin_percentages(p))
axs[0].set_xlabel('Zenith angle θ [deg]'); axs[0].set_ylabel('Fraction [%]'); axs[0].set_ylim(0, None)
axs[0].legend(loc='upper right'); axs[0].set_title('(a)', loc='left', fontweight='bold', fontsize=9)
eff_acc = {k: np.zeros(len(zc)) for k in ('H1', 'H2', 'four')}
K = 6
for _ in range(K):
    pl = planes((sim_q(Pd, Gd, SPE, R, noise, np.ones(4), rng) > T[None]) & USE[None])
    for k in eff_acc:
        for b in range(len(zc)):
            s = (c1 & c2) & (zi == b)
            eff_acc[k][b] += pl[k][s].mean() / K if s.sum() else np.nan
nb = np.array([((c1 & c2) & (zi == b)).sum() for b in range(len(zc))])
for k in ('H1', 'H2', 'four'):
    p = 100 * eff_acc[k]; _, lo, hi = wilson(eff_acc[k] * nb, nb)
    ok = nb >= 5
    dx = {'H1': -0.35, 'H2': 0.0, 'four': 0.35}[k]     # small offsets so overlapping series stay visible
    axs[1].errorbar(zc[ok] + dx, p[ok], [np.clip(p - lo, 0, None)[ok], np.clip(hi - p, 0, None)[ok]], xerr=(np.diff(ZB) / 2)[ok], fmt='o', ms=3,
                    color=CP[k], label=LAB[k], capsize=0)
    zsum['efficiency_f1'][k] = dict(muons=nb.tolist(), pct=bin_percentages(p))
axs[1].set_xlabel('Zenith angle θ [deg]'); axs[1].set_ylabel('Efficiency [%]'); axs[1].set_ylim(80, 101); axs[1].set_xlim(0, 15)
axs[1].legend(loc='lower left'); axs[1].set_title('(b)', loc='left', fontweight='bold', fontsize=9)
fig.tight_layout(); save(fig, 'zenith_dependence')
summary['zenith_dependence'] = zsum

# ---------------- threshold scan (data) ----------------
QN, CLEAN = {k: np.zeros((NEV, 4, 32)) for k in NOISE}, {}
for i, m in enumerate(MIDS):
    raw = read_wave(m)
    a = raw[:, 64:].copy().view('<u2').reshape(-1, 1023, 32).transpose(0, 2, 1).astype(np.float64)
    y = a[..., PED[0]:PED[1]].mean(-1)[..., None] - a
    for k, (lo_, hi_) in NOISE.items():
        QN[k][:, i] = y[..., lo_:hi_].sum(-1)
for k in NOISE:
    CLEAN[k] = ~(((QN[k] > 2 * PE[None, :, None]) & USE).any(2).sum(1) >= 2)   # per-plane 1 p.e. (step 62)
P_SEL = float(json.load(open(RESULTS / '12_per_channel_threshold/summary.json'))['p_per_channel_pct'])   # was hard-coded 0.05
PGRID = np.unique(np.round(np.concatenate([np.logspace(-2, np.log10(3), 22), [P_SEL]]), 4))
hitf, fake, med_pe = {k: [] for k in PL}, {k: [] for k in PL}, []
for p in PGRID:
    pool = np.concatenate([QN[k][CLEAN[k]] for k in NOISE])
    th = np.quantile(pool, 1 - p / 100, axis=0)
    med_pe.append(float(np.median((th / PE[:, None])[USE])))
    h = ((QS[pmt] > th[None]) & USE[None]).any(2)
    fk = np.zeros(4)
    for kout in NOISE:
        thk = np.quantile(np.concatenate([QN[k][CLEAN[k]] for k in NOISE if k != kout]), 1 - p / 100, axis=0)
        ev = pmt & CLEAN[kout]
        fk += ((QN[kout][ev] > thk[None]) & USE[None]).any(2).mean(0) / 3
    for i, k in enumerate(PL):
        hitf[k].append(100 * h[:, i].mean()); fake[k].append(100 * fk[i])
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8))
for i, k in enumerate(PL):
    axs[0].plot(PGRID, hitf[k], '-', color=CP[k], label=LAB[k])
    axs[1].plot(PGRID, fake[k], '-', color=CP[k], label=LAB[k])
for j, ax in enumerate(axs):
    ax.set_xscale('log'); ax.axvline(P_SEL, color='k', ls='--', lw=0.9)
    ax.set_xlabel('Per-channel noise quantile p [%]')
    ax.set_title('(a)' if j == 0 else '(b)', loc='left', fontweight='bold', fontsize=9)
    sec = ax.secondary_xaxis('top', functions=(lambda x: np.interp(np.log10(np.clip(x, 1e-6, None)), np.log10(PGRID), med_pe),
                                               lambda t: 10 ** np.interp(t, med_pe[::-1], np.log10(PGRID)[::-1])))
    sec.set_xlabel('Median threshold Q [p.e.]', fontsize=8)
    sec.set_xticks([2.0, 1.5, 1.2, 1.0, 0.8])
    sec.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter('%.1f'))
    sec.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.text(P_SEL * 1.12, 0.03, f'p = {P_SEL:g}%', transform=ax.get_xaxis_transform(), fontsize=7.5, va='bottom')
axs[0].set_ylabel('Plane hit fraction [%]'); axs[0].set_ylim(0, 88); axs[0].legend(loc='upper left', ncol=2, fontsize=7)
axs[1].set_ylabel('Noise hit fraction [%]'); axs[1].set_yscale('log')
pass
fig.tight_layout(); save(fig, 'threshold_scan')
i05 = int(np.argmin(np.abs(PGRID - P_SEL)))
summary['threshold_scan'] = dict(p_pct=PGRID.tolist(), median_threshold_pe=med_pe, hit_pct=hitf, noise_hit_pct=fake,
                                 p_selected_pct=P_SEL, at_p_selected=dict(hit={k: round(hitf[k][i05], 2) for k in PL}, noise={k: round(fake[k][i05], 2) for k in PL},
                                              noise_mean=round(float(np.mean([fake[k][i05] for k in PL])), 2)))

# ---------------- KS distance vs f ----------------
S17 = json.loads(F_SUMMARY.read_text())
with F_SUMMARY.with_name('f_scan.csv').open(newline='') as scan:
    rows = list(csv.DictReader(scan))
fig, ax = plt.subplots(figsize=(3.6, 2.7))
for k in PL:
    m = int(k[3:]); r = [x for x in rows if int(x['mid']) == m]
    f = np.array([float(x['f']) for x in r]); d = np.array([float(x['ks']) for x in r])
    fp = S17['f_per_plane'][k]
    ax.axvspan(*fp['boot_16_84'], color=CP[k], alpha=0.18, lw=0)
    ax.plot(f, d, '-', color=CP[k], label=f"{LAB[k]}: f = {fp['f']:.2f}")
    ax.plot(f[np.argmin(d)], d.min(), 'o', color=CP[k], ms=4)
ax.set_xlabel('Effective light-yield factor f'); ax.set_ylabel('KS distance'); ax.set_xlim(0.25, 1.0); ax.set_ylim(0, None)
ax.legend(loc='upper left', fontsize=7)
save(fig, 'ks_vs_f')

# ---------------- normal-incidence efficiency vs f ----------------
sel5 = c1 & c2 & (zen < 5)
FG = np.round(np.arange(0.1, 1.0001, 0.025), 3)
curves = {k: [] for k in (*PL, 'H1', 'H2', 'four')}
for f in FG:
    e = sim_eff([f] * 4, sel5, K=4)
    for k in curves:
        curves[k].append(100 * e[k])
ampH1 = (min(S17['f_per_plane']['MID3']['boot_16_84'][0], S17['f_per_plane']['MID13']['boot_16_84'][0]),
         max(S17['f_per_plane']['MID3']['boot_16_84'][1], S17['f_per_plane']['MID13']['boot_16_84'][1]))
ampH2 = (min(S17['f_per_plane']['MID5']['boot_16_84'][0], S17['f_per_plane']['MID7']['boot_16_84'][0]),
         max(S17['f_per_plane']['MID5']['boot_16_84'][1], S17['f_per_plane']['MID7']['boot_16_84'][1]))
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), sharey=True)
for j, (ax, ks) in enumerate(zip(axs, (PL, ('H1', 'H2', 'four')))):
    ax.axvspan(*ampH1, color=CP['H1'], alpha=0.12, lw=0); ax.axvspan(*ampH2, color=CP['H2'], alpha=0.12, lw=0)
    for k in ks:
        ax.plot(FG, curves[k], '-', color=CP[k], label=LAB[k])
    ax.set_xlabel('Effective light-yield factor f'); ax.set_xlim(0.1, 1.0)
    ax.set_title('(a)' if j == 0 else '(b)', loc='left', fontweight='bold', fontsize=9)
    ax.legend(loc='lower right')
    ax.text(np.mean(ampH2), 3, 'H2 f', ha='center', fontsize=7, color=CP['H2']); ax.text(np.mean(ampH1), 3, 'H1 f', ha='center', fontsize=7, color=CP['H1'])
axs[0].set_ylabel('Efficiency [%]'); axs[0].set_ylim(0, 102)
fig.tight_layout(); save(fig, 'efficiency_vs_f')
summary['efficiency_vs_f'] = dict(muons=int(sel5.sum()), f=FG.tolist(), pct={k: np.round(v, 2).tolist() for k, v in curves.items()},
                                  amplitude_f_range=dict(H1=ampH1, H2=ampH2))

# ---------------- hit fractions (paper version of G4) ----------------
R17 = S17['rates']
keys = [*PL, 'H1', 'H2', 'four']
xl = [*(LABELS[m] for m in MIDS), 'H1', 'H2', 'All four']
fig, ax = plt.subplots(figsize=(7.0, 2.6))
xx = np.arange(len(keys))
for j, (k, lab, col) in enumerate((('data', 'Data (1,344 triggers)', '#202020'), ('sim_f1', 'Simulation, f = 1', '#a0a0a0'),
                                   ('sim_fitted_f', 'Simulation, f from amplitudes', '#c8501e'))):
    v = [R17[k][q] for q in keys]
    bars = ax.bar(xx + (j - 1) * 0.27, v, 0.25, color=col, label=lab)
    for rect, val in zip(bars, v):
        ax.text(rect.get_x() + rect.get_width() / 2, val + 1, f'{val:.0f}', ha='center', va='bottom', fontsize=6.5)
ax.set_xticks(xx); ax.set_xticklabels(xl); ax.set_ylabel('Fraction [%]'); ax.set_ylim(0, 90); ax.legend(loc='upper right')
save(fig, 'hit_fractions')

# response_vs_dt (paper version of G6): moved to step 24 (24_paper_figures_b.py)

(OUT / SUMMARY).write_text(json.dumps(summary, indent=1, allow_nan=False) + '\n')
print(json.dumps(dict(acc=summary['acceptance_breakdown'], thr=summary['threshold_scan']['at_p_selected'],
                      eff_f1=[summary['efficiency_vs_f']['pct'][k][-1] for k in ('H1', 'H2', 'four')]), indent=1))
