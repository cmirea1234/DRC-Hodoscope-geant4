#!/usr/bin/env python3
"""Schematic of the KEK 2026 beamtest simulation layout (numbers from run.mac / geometry map)."""
import sys
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Ellipse

out = sys.argv[1]
fig, (a, b) = plt.subplots(1, 2, figsize=(15, 6), gridspec_kw=dict(width_ratios=[1.6, 1]))
# --- side view (z horizontal, beam from right to left = -z)
a.annotate('', xy=(-60, 0), xytext=(118, 0), arrowprops=dict(arrowstyle='->', color='crimson', lw=1.5))
a.text(113, 1.5, 'e⁻ source\nz=111', color='crimson', ha='center', va='bottom', fontsize=9)
a.add_patch(Rectangle((78.5, -5), 5, 10, fc='orange', ec='k')); a.text(84, 6, 'T1 (z=81)', ha='center', va='bottom', fontsize=8)
a.add_patch(Rectangle((72.5, -5), 5, 10, fc='orange', ec='k')); a.text(72, -7, 'T2 (z=75)', ha='center', va='top', fontsize=8)
for z, lab in ((25, 'H1X'), (27.2, 'H1Y')):
    for r, dz in ((0, -0.43), (1, 0.43)):
        for x in np.arange(-7.5 + 0.5 * r, 8.6, 1):
            a.add_patch(plt.Circle((z + dz, x), 0.48, fc='tab:blue', ec='none', alpha=.8))
a.text(26, 10, 'H1 round Ø0.97\n2×16 staggered/plane\nX z=25, Y z=27.2', ha='center', fontsize=8)
for z in (-25, -26):
    for x in np.arange(-14, 14.1, 1):
        a.add_patch(Rectangle((z - 0.48, x - 0.48), 0.96, 0.96, fc='tab:green', ec='none', alpha=.8))
a.text(-8, 8, 'H2 square 0.97\n1×29 single row/plane\nX z=−25, Y z=−26', ha='center', fontsize=8)
for z0, z1, t in ((75, 25, '50 mm (T2 → H1X)'), (25, -25, '50 mm (H1X → H2X)')):
    a.annotate('', xy=(z1, -19), xytext=(z0, -19), arrowprops=dict(arrowstyle='<->', lw=.8)); a.text((z0 + z1) / 2, -21.5, t, ha='center', fontsize=8)
a.set_xlim(125, -45); a.set_ylim(-24, 20); a.set_aspect('equal'); a.set_xlabel('z [mm] (beam → −z)'); a.set_ylabel('x or y [mm]')
a.set_title('side view (fibres/fan-out to SiPM not drawn)')
# --- beam's-eye view
b.add_patch(Rectangle((-75, -5), 80, 10, fc='orange', alpha=.35, ec='k')); b.text(-29, -8, 'T1 bar 80×10×5 → PMT at x=−75', fontsize=7)
b.add_patch(Rectangle((-5, -75), 10, 80, fc='orange', alpha=.35, ec='k')); b.text(6, -29, 'T2 bar → PMT at y=−75', fontsize=7)
b.add_patch(Rectangle((-5, -5), 10, 10, fc='none', ec='r', lw=1.5)); b.text(-4.8, 5.6, 'T1∩T2 10×10', color='r', fontsize=7)
b.add_patch(Rectangle((-8.25, -8.25), 16.5, 16.5, fc='none', ec='tab:blue', lw=1.5, ls='--')); b.text(-8, 9, 'H1 active ±8.2', color='tab:blue', fontsize=7)
b.add_patch(Rectangle((-14.5, -14.5), 29, 29, fc='none', ec='tab:green', lw=1.5, ls='--')); b.text(-14, 15.5, 'H2 active ±14.5', color='tab:green', fontsize=8)
for (sx, sy, lab, c) in ((4.13, 14.15, '0.5 GeV', 'purple'), (3.72, 3.80, '3 GeV', 'k')):
    b.add_patch(Ellipse((0, 0), 2 * sx, 2 * sy, fc='none', ec=c, lw=1.2)); b.text(sx + 0.8, sy * 0.6 if lab=='3 GeV' else -sy + 1, f'1σ {lab} (WC fit)', color=c, fontsize=7)
b.set_xlim(-30, 30); b.set_ylim(-30, 30); b.set_aspect('equal'); b.set_xlabel('x [mm]'); b.set_ylabel('y [mm]'); b.set_title("beam's-eye view")
fig.tight_layout(); fig.savefig(out, dpi=120)
