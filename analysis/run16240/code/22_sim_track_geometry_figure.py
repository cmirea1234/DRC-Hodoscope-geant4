"""Step 22. Paper figure: simulated geometry and primary-muon paths.

Sample: the validated campaigns of steps 16-21 (both triggers hit).
Up to 500 muons drawn at random (seed fixed), of which those whose straight path crosses both bars are shown.
Geometry is rebuilt from the same simulation, not drawn by hand:
  - fibre centrelines: v21_geometry_map tree (per channel: transverse position, z, SiPM grid row/column, far end) and the
    recipe of DetectorConstruction::BuildFanoutPreview. This build has the original lengths (straight exit 20 mm after the
    16 mm active half length, 100 mm fan-out); a build with RUN16240_FIBRE_PATH log lines (measured lengths) is read from
    the log instead. Quintic smootherstep fan-out, square fibres delay the transverse spread, 4 mm SiPM grid pitch.
    PlaneNominalToWorldPosition: H1 offset (-0.25, -0.25) mm; H2 yaw pi about the centre of its 29 physical fibres.
  - trigger bars from run.mac, including the final length and position overrides.
  - black outlines (light fill): X/Y active-overlap region of each module.
Drawing order: each path is split at the module heights; the part above a module is drawn in front of it and the part
below behind it (view from above).
Blue: the primary crosses the active region (fibre core) of all four planes (mid*_primary_active_core_track_mm > 0).
Output: results/22_track_geometry/tracks_{all,four_core,not_four_core}.{pdf,png}, geometry_only.*, summary.json
"""
import json
import re
import numpy as np
import uproot
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from mpl_toolkits.mplot3d import proj3d
from config import RESULTS, SIM_CAMPAIGNS
from inputs import campaign_jobs

CAMPS = list(SIM_CAMPAIGNS)
OUT = RESULTS / '22_track_geometry'
OUT.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, GREY = '#2f7fc1', '#e07b39', '#8c8c8c'
NDRAW = 500
rng = np.random.default_rng(16240022)
plt.rcParams.update({'pdf.fonttype': 42})

files = [job / 'result.root' for c in CAMPS for job in campaign_jobs(c)]

# ---------------- geometry parameters ----------------
log = files[0].with_name('run.log').read_text()
mac = files[0].with_name('run.mac').read_text()
num = lambda k: float(re.findall(rf'/hodo/{k} ([-\d.]+)', mac)[-1])   # last value wins (overrides are appended)
flag = lambda k: (re.findall(rf'/hodo/{k} (\w+)', mac) or ['false'])[-1] in ('true', '1')
LIN, UNI = flag('fanoutLinearFanout'), flag('run16240FanoutUniformSpread')   # final geometry: straight-line fan-out (as step 54)
TRIG = dict(L=num('triggerLength'), W=num('triggerWidth'), T=num('triggerThickness'))
T1 = np.array([num('trigger1OffsetX'), num('trigger1OffsetY'), num('trigger1Z')])
T2 = np.array([num('trigger2OffsetX'), num('trigger2OffsetY'), num('trigger2Z')])
ZMOD = (num('h1FanoutZ'), num('h2FanoutZ'))
off = re.search(r'module_offset_mm=\(H1:([-\d.]+),([-\d.]+);H2:([-\d.]+),([-\d.]+)\)', log)
OFFSET = [(float(off.group(1)), float(off.group(2))), (float(off.group(3)), float(off.group(4)))]
ROT_H2 = 'h2_module_rotate180=1' in log
ACTIVE_HALF, PITCH, SEG = 16.0, 4.0, 47          # constants of BuildFanoutPreview
with uproot.open(files[0]) as root:
    G = root['v21_geometry_map'].arrays(library='np')
paths = {int(m.group(1)): dict(far=float(m.group(2)), bend=float(m.group(3)), fan=float(m.group(4)))
         for m in re.finditer(r'RUN16240_FIBRE_PATH plane=(\d) far_end_mm=([-\d.]+) bend_start_mm=([-\d.]+) straight_from_far_end_mm=[-\d.]+ fanout_axial_mm=([-\d.]+)', log)}
LENGTHS = 'measured (log)' if paths else 'original build (20 mm straight exit, 100 mm fan-out)'
if not paths:
    paths = {p: dict(far=float(G['far_end_mm'][G['plane'] == p][0]), bend=ACTIVE_HALF + 20.0, fan=100.0) for p in range(4)}


def smoother(u):
    u = np.clip(u, 0, 1); return u ** 3 * (10 - 15 * u + 6 * u * u)


def to_world(plane, pts, pivot):
    mod = plane // 2
    ox, oy = OFFSET[mod]
    if mod == 1 and ROT_H2:
        rel = pts - pivot
        rel[:, :2] *= -1
        return pivot + rel + np.array([ox, oy, 0.])
    return pts + np.array([ox, oy, 0.])


fibres, footprints, sheets = [], [], []
for plane in range(4):
    m = (G['plane'] == plane) & (G['physical_fibre_present'] == 1)
    axis, rnd = plane % 2, plane < 2
    plane_z = ZMOD[0] + axis * 2.2 if rnd else ZMOD[1] - axis * 1.0
    tr_c = G['source_transverse_mm'][m].mean()                     # GetPlaneFibreCount: H2 = 29 physical fibres
    pivot = np.array([0., tr_c, 0.]) if axis == 0 else np.array([tr_c, 0., 0.])
    P = paths[plane]
    trs, zm = G['source_transverse_mm'][m], float(G['source_z_mm'][m].mean())
    lo_t, hi_t = trs.min() - 0.5, trs.max() + 0.5
    loc = np.array([[P['far'], lo_t, zm], [P['bend'], lo_t, zm], [P['bend'], hi_t, zm], [P['far'], hi_t, zm]])
    if axis == 1:
        loc = loc[:, [1, 0, 2]]
    sheets.append((plane // 2, to_world(plane, loc, pivot)))     # straight (ribbon) part of the plane, drawn as a light sheet
    for tr, z, row, col in zip(G['source_transverse_mm'][m], G['source_z_mm'][m], G['fanout_row'][m], G['fanout_column'][m]):
        t_tr, t_z = (col - 3.5) * PITCH, plane_z + (row - 1.5) * PITCH
        lon = [P['far'], ACTIVE_HALF, P['bend']]; trv = [tr] * 3; zz = [z] * 3
        for step in range(1, SEG + 1):
            t = step / SEG; term = step >= SEG - 1
            s = 1.0 if term else (t if LIN else smoother(t))
            st = s if (rnd or term or UNI) else ((t ** 2) if LIN else smoother((t - .25) / .75))
            lon.append(P['bend'] + P['fan'] * t); trv.append(tr + (t_tr - tr) * st); zz.append(z + (t_z - z) * s)
        lon, trv, zz = map(np.array, (lon, trv, zz))
        pts = np.stack([lon, trv, zz], 1) if axis == 0 else np.stack([trv, lon, zz], 1)
        fibres.append((plane // 2, to_world(plane, pts, pivot)))
ZPLANE = []
for mod in range(2):
    a, b = 2 * mod, 2 * mod + 1
    lo_x, hi_x = G['active_low_mm'][G['plane'] == a][0], G['active_high_mm'][G['plane'] == a][0]
    lo_y, hi_y = G['active_low_mm'][G['plane'] == b][0], G['active_high_mm'][G['plane'] == b][0]
    zs = np.concatenate([G['source_z_mm'][G['plane'] == a], G['source_z_mm'][G['plane'] == b]])
    zc = float(np.mean(zs)); ZPLANE.append(zc)
    sq = np.array([[lo_x, lo_y, zc], [hi_x, lo_y, zc], [hi_x, hi_y, zc], [lo_x, hi_y, zc], [lo_x, lo_y, zc]])
    pv = np.array([G['source_transverse_mm'][(G['plane'] == b) & (G['physical_fibre_present'] == 1)].mean(),
                   G['source_transverse_mm'][(G['plane'] == a) & (G['physical_fibre_present'] == 1)].mean(), 0.])
    footprints.append(to_world(a, sq, pv))

# ---------------- primary muon paths ----------------
TRK = [f'mid{m}_primary_active_core_track_mm' for m in (1, 9, 15, 13)]
E = {k: [] for k in ['t1', 't2', 'primary_x_mm', 'primary_y_mm', 'primary_z_mm', 'primary_dir_x', 'primary_dir_y', 'primary_dir_z', *TRK]}
for f in files:
    with uproot.open(f) as root:
        e = root['events'].arrays(list(E), library='np')
    s = (e['t1'] > 0) & (e['t2'] > 0)
    for k in E:
        E[k].append(e[k][s])
E = {k: np.concatenate(v) for k, v in E.items()}
NTRIG = len(E['t1'])
if not NTRIG:
    raise ValueError('No T1/T2 coincidences in the selected campaigns')
NDRAW = min(NDRAW, NTRIG)
four_all = np.all([E[k] > 0 for k in TRK], 0)
pick = np.zeros(NTRIG, bool); pick[rng.choice(NTRIG, NDRAW, replace=False)] = True


def at(z):
    t = (z - E['primary_z_mm']) / E['primary_dir_z']
    return np.stack([E['primary_x_mm'] + t * E['primary_dir_x'], E['primary_y_mm'] + t * E['primary_dir_y'], np.full_like(t, z)], 1)


pT1, pT2 = at(T1[2]), at(T2[2])
in_T1 = (np.abs(pT1[:, 0] - T1[0]) <= TRIG['L'] / 2 + 1) & (np.abs(pT1[:, 1] - T1[1]) <= TRIG['W'] / 2 + 1)
in_T2 = (np.abs(pT2[:, 1] - T2[1]) <= TRIG['L'] / 2 + 1) & (np.abs(pT2[:, 0] - T2[0]) <= TRIG['W'] / 2 + 1)
DRAW = pick & in_T1 & in_T2
four = four_all
# path segments: T1 centre -> H1 plane -> H2 plane -> T2 centre
P0, P1, P2, P3 = at(T1[2]), at(ZPLANE[0]), at(ZPLANE[1]), at(T2[2])

# z-order (view from above): T2 < below-H2 paths < H2 < H2-H1 paths < H1 < above-H1 paths < T1
Z = dict(seg_low=1, T2=2, H2=3, seg_mid=4, H1=5, seg_high=6, T1=7)


def box(ax, c, along, z):
    hl, hw, ht = TRIG['L'] / 2, TRIG['W'] / 2, TRIG['T'] / 2
    dx, dy = (hl, hw) if along == 'x' else (hw, hl)
    x0, x1, y0, y1, z0, z1 = c[0] - dx, c[0] + dx, c[1] - dy, c[1] + dy, c[2] - ht, c[2] + ht
    v = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0], [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]])
    faces = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [1, 2, 6, 5], [0, 3, 7, 4]]
    shade = ['#bdbdbd', '#fbfbfb', '#d6d6d6', '#e4e4e4', '#cbcbcb', '#cbcbcb']    # bottom, top, sides: simple shading
    pc = Poly3DCollection([v[f] for f in faces], facecolors=shade, edgecolor='#3a3a3a', linewidths=0.6, alpha=0.4)
    pc.set_zorder(z); ax.add_collection3d(pc)
    return v


def draw(sel_sets, name, legend):
    fig = plt.figure(figsize=(7.2, 6.0))
    ax = fig.add_subplot(111, projection='3d', proj_type='ortho', computed_zorder=False)
    pts_all = []
    for mod, sh in sheets:     # semi-opaque sheets: paths below a plane are seen through it (depth cue)
        poly = Poly3DCollection([sh], facecolor='#e9e9e9', edgecolor='#8a8a8a', linewidths=0.4, alpha=0.75)
        poly.set_zorder(Z['H1' if mod == 0 else 'H2'] - 0.05); ax.add_collection3d(poly)
    for mod, pts in fibres:
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color=GREY, lw=0.3, alpha=0.85, zorder=Z['H1' if mod == 0 else 'H2'])
        pts_all.append(pts)
    for mod, fp in enumerate(footprints):
        poly = Poly3DCollection([fp[:4]], facecolor='#cfcfcf', edgecolor='none', alpha=0.5)
        poly.set_zorder(Z['H1' if mod == 0 else 'H2'] + 0.1); ax.add_collection3d(poly)
        ax.plot(fp[:, 0], fp[:, 1], fp[:, 2], color='k', lw=1.2, zorder=Z['H1' if mod == 0 else 'H2'] + 0.2)
    pts_all += [box(ax, T1, 'x', Z['T1']), box(ax, T2, 'y', Z['T2'])]
    for sel, col in sel_sets:
        lw, al = (0.4, 0.75) if col == BLUE else (0.3, 0.32)
        s = sel & DRAW
        for (a, b), zo in (((P0, P1), Z['seg_high']), ((P1, P2), Z['seg_mid']), ((P2, P3), Z['seg_low'])):
            for u, v in zip(a[s], b[s]):
                ax.plot([u[0], v[0]], [u[1], v[1]], [u[2], v[2]], color=col, lw=lw, alpha=al, zorder=zo + (0.5 if col == BLUE else 0))
        pts_all += [P0[s], P3[s]]
    ax.set_xlim(-125, 125); ax.set_ylim(-125, 125); ax.set_zlim(-85, 90)
    ax.set_box_aspect((250, 250, 175), zoom=1.45)
    ax.view_init(elev=34, azim=-55)
    ax.set_axis_off()
    ax.set_position([0.0, 0.0, 0.78, 1.0])
    fig.canvas.draw()
    inv = fig.transFigure.inverted()

    def to_fig(p):
        x2, y2, _ = proj3d.proj_transform(p[:, 0], p[:, 1], p[:, 2], ax.M)
        return inv.transform(ax.transData.transform(np.column_stack([x2, y2])))

    targets = (('T1', T1 + [TRIG['L'] / 2, 0, TRIG['T'] / 2]), ('H1: round fibers', footprints[0][1]),
               ('H2: square fibers', footprints[1][1]), ('T2', T2 + [0, TRIG['L'] / 2, -TRIG['T'] / 2]))
    texts = []
    for txt, p in targets:
        xf, yf = to_fig(np.atleast_2d(p))[0]
        fig.add_artist(plt.Line2D([xf + 0.01, 0.80], [yf, yf], transform=fig.transFigure, color='k', lw=0.8))
        texts.append(fig.text(0.81, yf, txt, fontsize=10, va='center', ha='left'))
    if legend:
        handles = [plt.Line2D([], [], color=c, lw=2) for _, c in sel_sets]
        texts.append(fig.legend(handles, legend, loc='upper left', bbox_to_anchor=(0.02, 0.98), frameon=False, fontsize=9.5))
    # crop: union of the projected geometry/paths and the text artists (removes the empty margins of the 3D axes)
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    xy = to_fig(np.concatenate(pts_all))
    lo, hi = xy.min(0), xy.max(0)
    for t in texts:
        bb = t.get_window_extent(r).transformed(fig.transFigure.inverted())
        lo = np.minimum(lo, [bb.x0, bb.y0]); hi = np.maximum(hi, [bb.x1, bb.y1])
    W, H = fig.get_size_inches(); pad = 0.04
    bbox = Bbox([[lo[0] * W - pad, lo[1] * H - pad], [hi[0] * W + pad, hi[1] * H + pad]])
    for ext in ('pdf', 'png'):
        fig.savefig(OUT / f'{name}.{ext}', dpi=300, bbox_inches=bbox)
    plt.close(fig)


n4, n = int((four & DRAW).sum()), int(DRAW.sum())
draw([(~four, ORANGE), (four, BLUE)], 'tracks_all',
     [f'Not all four active regions ({n - n4})', f'All four active regions ({n4})'])
draw([(four, BLUE)], 'tracks_four_core', [f'All four active regions ({n4})'])
draw([(~four, ORANGE)], 'tracks_not_four_core', [f'Not all four active regions ({n - n4})'])
draw([], 'geometry_only', None)
check = []
for k, fp in enumerate(footprints):
    p = at(fp[0, 2])[four & DRAW]; lo, hi = fp[:, :2].min(0), fp[:, :2].max(0)
    check.append(int(((p[:, :2] >= lo - 0.5) & (p[:, :2] <= hi + 0.5)).all(1).sum()))
summary = dict(campaigns=CAMPS, pass_tasks=len(files), triggered_muons=NTRIG, all_four_active_regions_total=int(four_all.sum()),
               all_four_active_regions_pct=round(100 * four_all.mean(), 2), sampled=NDRAW, drawn_straight_through_both_bars=n,
               all_four_drawn=n4, blue_inside_overlap_regions=check, fibre_lengths=LENGTHS, fibre_paths=paths,
               trigger=dict(size_mm=[TRIG['L'], TRIG['W'], TRIG['T']], T1_centre_mm=T1.tolist(), T2_centre_mm=T2.tolist()),
               module_z_mm=ZMOD, module_offset_mm=OFFSET, h2_rotated_180=ROT_H2)
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps({k: v for k, v in summary.items() if k not in ('fibre_paths',)}, indent=1))
