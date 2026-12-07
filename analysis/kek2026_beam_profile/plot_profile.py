#!/usr/bin/env python3
"""Beam profile per energy from wc_profile.py outputs: 2D heatmaps, X/Y projections,
Gaussian fits (full range and core +-2 sigma), RMS and FWHM.
Writes OUT/profile_summary.csv and figures in OUT/.
Usage: plot_profile.py --npz DIR --out DIR"""
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

import argparse
_ap = argparse.ArgumentParser(description=__doc__)
_ap.add_argument("--npz", required=True, help="directory with wc_<run>.npz from wc_profile.py")
_ap.add_argument("--out", required=True, help="output directory (outside the git tree)")
_args = _ap.parse_args()
NPZ, OUT = _args.npz, _args.out
os.makedirs(OUT, exist_ok=True)

# Run log (KEK 2026 May): e- energy scans at fixed module position
SCAN_A = {  # module (108.25, 975), rot 1.5 / tilt 1 deg; 60k-event runs
    0.5: [14236], 1.0: [14230, 14239], 1.5: [14227, 14238], 2.0: [14237],
    2.5: [14229], 3.0: [14222], 3.5: [14223], 4.0: [14224], 4.5: [14231],
    5.5: [14233], 5.8: [14234]}
SCAN_B = {  # module (102.7, 974.62), rot 1.5 / tilt 1 deg
    0.5: [14040], 1.0: [14041], 1.5: [14043], 2.0: [14044], 2.5: [14045], 3.0: [14039],
    3.5: [14057], 4.0: [14047], 4.5: [14048], 5.0: [14049]}

RANGE = (-30, 30)
BW = 0.25
# WC edge inside the DRS window: drop events whose WC leading edge is at the window start
# (signal earlier than the window, position unknown). The window then limits
# X, Y to about [-(t_NIM-5)*0.05, (800-t_NIM)*0.05] = [-13, +26] mm.
T_MIN = 5.0
# Gaussian fit windows (mm), inside the measurable range, away from the window edges
FITWIN = {"X": (-12.5, 12.5), "Y": (-12.5, 24.0)}


def gaus(x, a, m, s):
    return a * np.exp(-0.5 * ((x - m) / s) ** 2)


def fit(v, lab):
    h, e = np.histogram(v, bins=np.arange(RANGE[0], RANGE[1] + BW, BW))
    c = 0.5 * (e[1:] + e[:-1])
    lo, hi = FITWIN[lab]
    sel = (c > lo) & (c < hi) & (h > 0)
    m0, s0 = np.median(v), 1.4826 * np.median(np.abs(v - np.median(v)))
    p, cov = curve_fit(gaus, c[sel], h[sel], p0=[h.max(), m0, s0], sigma=np.sqrt(h[sel] + 1))
    p_win = p
    for _ in range(5):  # iterative core fit (+-2 sigma, still inside the fit window)
        s2 = sel & (np.abs(c - p[1]) < 2 * abs(p[2]))
        p, covc = curve_fit(gaus, c[s2], h[s2], p0=p, sigma=np.sqrt(h[s2] + 1))
    inr = (v > lo) & (v < hi)
    return dict(mean=p_win[1], sigma=abs(p_win[2]), sigma_err=np.sqrt(cov[2, 2]),
                mean_core=p[1], sigma_core=abs(p[2]),
                rms_in_window=np.std(v[inr]), frac_in_window=inr.mean(),
                hist=(c, h), pwin=p_win)


def load(runs):
    xs, ys = [], []
    for r in runs:
        f = os.path.join(NPZ, f"wc_{r}.npz")
        if os.path.exists(f):
            d = np.load(f)
            ok = (np.isfinite(d["tx"]) & np.isfinite(d["ty"]) & np.isfinite(d["tn"])
                  & (d["tx"] > T_MIN) & (d["ty"] > T_MIN))
            xs.append(d["x"][ok]); ys.append(d["y"][ok])
    if not xs:
        return None, None
    return np.concatenate(xs), np.concatenate(ys)


rows = []
for tag, scan in (("A", SCAN_A), ("B", SCAN_B)):
    es = [e for e in scan if load(scan[e])[0] is not None]
    if not es:
        continue
    n = len(es)
    fig2d, ax2d = plt.subplots(3, (n + 2) // 3, figsize=(4 * ((n + 2) // 3), 11.5), squeeze=False)
    figp, axp = plt.subplots(2, n, figsize=(2.6 * n, 5.6), squeeze=False)
    for k, e in enumerate(es):
        x, y = load(scan[e])
        fx, fy = fit(x, "X"), fit(y, "Y")
        rho = np.corrcoef(x[(np.abs(x) < 30) & (np.abs(y) < 30)], y[(np.abs(x) < 30) & (np.abs(y) < 30)])[0, 1]
        rows.append(dict(scan=tag, energy_GeV=e, runs=" ".join(map(str, scan[e])), n=len(x),
                         x_mean=fx["mean"], x_sigma=fx["sigma"], x_sigma_err=fx["sigma_err"], x_sigma_core=fx["sigma_core"],
                         x_rms_in_window=fx["rms_in_window"],
                         y_mean=fy["mean"], y_sigma=fy["sigma"], y_sigma_err=fy["sigma_err"], y_sigma_core=fy["sigma_core"],
                         y_rms_in_window=fy["rms_in_window"], y_frac_in_window=fy["frac_in_window"], corr_xy=rho))
        a = ax2d[k % 3][k // 3]
        a.hist2d(x, y, bins=[np.arange(-30, 30.5, 0.5)] * 2, cmap="viridis", cmin=1)
        a.set_title(f"{e} GeV (run {scan[e][0]})", fontsize=10)
        a.set_xlabel("WC X [mm]"); a.set_ylabel("WC Y [mm]"); a.set_aspect("equal")
        for row, (f, lab) in enumerate(((fx, "X"), (fy, "Y"))):
            c, h = f["hist"]
            ap = axp[row][k]
            ap.step(c, h, where="mid", color="k", lw=0.8)
            xx = np.linspace(*RANGE, 600)
            ap.plot(xx, gaus(xx, *f["pwin"]), "r-", lw=1)
            for b in FITWIN[lab]: ap.axvline(b, color="b", ls=":", lw=0.8)
            ap.set_yscale("log"); ap.set_ylim(0.5, h.max() * 2)
            ap.set_title(f"{e} GeV {lab}: σ={f['sigma']:.2f}", fontsize=9)
            ap.set_xlabel(f"{lab} [mm]", fontsize=8); ap.tick_params(labelsize=7)
    for j in range(len(es), ax2d.size):
        ax2d[j % 3][j // 3].axis("off")
    fig2d.tight_layout(); fig2d.savefig(os.path.join(OUT, f"wc_2d_scan{tag}.png"), dpi=110)
    figp.tight_layout(); figp.savefig(os.path.join(OUT, f"wc_proj_fit_scan{tag}.png"), dpi=110)
    plt.close("all")

keys = list(rows[0].keys())
with open(os.path.join(OUT, "profile_summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
    for r in rows:
        w.writerow({k: (f"{v:.3f}" if isinstance(v, float) else v) for k, v in r.items()})

# sigma vs energy
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for tag, mk in (("A", "o"), ("B", "s")):
    rr = [r for r in rows if r["scan"] == tag]
    if not rr:
        continue
    E = [r["energy_GeV"] for r in rr]
    for a, key in zip(ax, ("sigma", "mean")):
        a.plot(E, [r["x_" + key] for r in rr], mk + "-", label=f"X ({tag})")
        a.plot(E, [r["y_" + key] for r in rr], mk + "--", label=f"Y ({tag})")
for a, t in zip(ax, ("Gaussian σ (fit window)", "Gaussian mean (no WC ref. correction)")):
    a.set_xlabel("beam energy [GeV]"); a.set_ylabel("[mm]"); a.set_title(t); a.legend(fontsize=8); a.grid(alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "wc_sigma_vs_energy.png"), dpi=110)

for r in rows:
    print(f"{r['scan']} {r['energy_GeV']:>4} GeV n={r['n']:6d}  X: mean {r['x_mean']:6.2f} σ {r['x_sigma']:5.2f} (core {r['x_sigma_core']:5.2f}) | "
          f"Y: mean {r['y_mean']:6.2f} σ {r['y_sigma']:5.2f} (core {r['y_sigma_core']:5.2f}) in-window {r['y_frac_in_window']:.2f} | ρ {r['corr_xy']:+.2f}")
