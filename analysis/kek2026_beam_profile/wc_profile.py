#!/usr/bin/env python3
"""KEK 2026 May TB: beam profile from the wire chamber (WCX, WCY, NIM waveforms).

Position definition follows Gpilan/DRC-2026-KEK-MCP-Mudule-EM-res analysis/draw_AUX.cc:
  - pedestal = mean(raw[1:101]); pulse = ped - raw (negative pulses)
  - leading edge at 30% of the peak in bins [1,1000), linear interpolation
  - time = bin * 0.8 ns  (getTime(bin, 800.))
  - X = (t_NIM - t_WCX) * 0.05 mm/ns,  Y = -(t_NIM - t_WCY) * 0.05 mm/ns
  - quality cut: t_NIM - t_WC < 220 ns for both X and Y  (draw_AUX "after")
No reference (center) correction, as in draw_AUX.cc.

Usage: wc_profile.py RUN [RUN ...] [--max N] --out DIR
Writes DIR/wc_<run>.npz with, for every event, the leading-edge times tx, ty, tn (ns)
and x, y (mm) without any cut, so the timing-window and 220 ns cuts can be chosen later.
Note: the WC signal can fall outside the 0-800 ns DRS window; WCY often does, which
truncates Y near -13.5 mm (WC before window start) and +26 mm (after window end).
"""
import argparse, os
import numpy as np
import uproot

NTUPLE = "/pnfs/knu.ac.kr/data/cms/store/user/sungwon/2026_May_KEK_DRC_TB_Ntuple/2026_May_KEK_ntuple_Run_{}.root"
THR = 0.3
CAL = 0.05          # mm/ns
CUT_DT = 220.0      # ns
NS_PER_BIN = 0.8


def leading_edge_ns(w):
    """w: (n_evt, 1024) int16 -> leading-edge time in ns (vectorised draw_AUX logic)."""
    w = w.astype(np.float64)
    ped = w[:, 1:101].mean(axis=1, keepdims=True)
    p = ped - w
    peak = p[:, 1:1000].max(axis=1)
    thr = peak * THR
    seg = p[:, 1:w.shape[1] - 23]
    above = seg >= thr[:, None]
    has = above.any(axis=1)
    b = above.argmax(axis=1) + 1                    # first bin >= thr (C++ loop starts at 1)
    b = np.where(has, b, -1)
    t = np.full(len(w), np.nan)
    ok = b > 1
    i = np.arange(len(w))[ok]
    bb = b[ok]
    y0 = p[i, bb - 1]
    y1 = p[i, bb]
    with np.errstate(divide="ignore", invalid="ignore"):
        xb = (bb - 1) + (thr[ok] - y0) / (y1 - y0)
    t[ok] = xb * NS_PER_BIN
    t[b == 1] = 1 * NS_PER_BIN
    return t


def process(run, nmax):
    t = uproot.open(NTUPLE.format(run))["evt"]
    n = t.num_entries if nmax is None else min(nmax, t.num_entries)
    out = {k: [] for k in ("tx", "ty", "tn")}
    for a in t.iterate(["WCX", "WCY", "NIM"], library="np", step_size=5000, entry_stop=n):
        for k, b in (("tx", "WCX"), ("ty", "WCY"), ("tn", "NIM")):
            out[k].append(leading_edge_ns(np.stack(a[b])))
    tx, ty, tn = (np.concatenate(out[k]) for k in ("tx", "ty", "tn"))
    return tx, ty, tn


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", type=int, nargs="+")
    ap.add_argument("--max", type=int, default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for r in a.runs:
        tx, ty, tn = process(r, a.max)
        x, y = (tn - tx) * CAL, -(tn - ty) * CAL
        np.savez_compressed(os.path.join(a.out, f"wc_{r}.npz"), tx=tx, ty=ty, tn=tn, x=x, y=y)
        cut = (tn - tx < CUT_DT) & (tn - ty < CUT_DT)
        print(f"run {r}: {len(x)} events, draw_AUX 220 ns cut keeps {cut.mean():.3f}", flush=True)
