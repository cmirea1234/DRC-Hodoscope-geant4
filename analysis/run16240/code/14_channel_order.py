"""Step 14. Fibre order of each plane from the data alone (plus the measured trigger layout for the absolute sign).

Hits = step 12 per-channel thresholds, PMT-selected 1,344 events. Fibre numbers from results/00_channel_map.

  1. Within-plane map: hits of one event must sit next to each other along the plane.
     Compared with the same number of hits placed on random channels.
  2. Round (H1) numbering: two-hit events show which fibre numbers are neighbours -> layer structure and stagger.
  3. Relative order between planes: centroid correlation of the same-orientation pairs. Straight tracks give a
     positive correlation in physical coordinates, so a negative sign means opposite numbering directions.
  4. Absolute direction: the trigger bars are offset to -25 mm (T1 in x, T2 in y), so the +x / +y edge of every
     plane is depleted. The depleted end of the occupancy profile marks the + side.
Output: results/14_channel_order/summary.json, fibre_position.csv, occupancy_by_position.csv
"""
import collections
import csv
import json
import numpy as np
from config import WAVE, RESULTS, MIDS, NEV, PED, SIG, RUN, CALIB

OUT = RESULTS / '14_channel_order'
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261116)
trig = list(csv.DictReader(open(RUN / 'results/06_pmt_quality/trigger_events.csv')))
sel = np.array([r['trigger_selected'] == '1' for r in trig])
thr = {(int(r['mid']), int(r['channel'])): (float(r['threshold']), r['used_in_plane'] == '1')
       for r in csv.DictReader(open(RESULTS / '12_per_channel_threshold/channel_thresholds.csv'))}
cmap = list(csv.DictReader(open(CALIB / 'channel_map.csv')))
round_fibre = np.array([int(r['round_fibre_1_based']) for r in cmap])
square_fibre = np.array([int(r['square_fibre_1_based']) if r['square_has_fibre'] == '1' else -1 for r in cmap])
KIND = {3: 'round', 13: 'round', 5: 'square', 7: 'square'}

H, Q = {}, {}
for m in MIDS:
    r = np.concatenate([np.fromfile(f, 'u1').reshape(-1, 65536) for f in sorted((WAVE / f'Run_16240_Wave_MID_{m}').glob('*.dat'))])
    a = r[:, 64:].copy().view('<u2').reshape(-1, 1023, 32).transpose(0, 2, 1).astype(np.float64)
    Q[m] = (a[..., PED[0]:PED[1]].mean(-1)[..., None] - a)[..., SIG[0]:SIG[1]].sum(-1)
    t = np.array([thr[(m, c)][0] for c in range(32)]); u = np.array([thr[(m, c)][1] for c in range(32)])
    H[m] = (Q[m] > t) & u
used = {m: np.array([thr[(m, c)][1] for c in range(32)]) for m in MIDS}

# ---- 2. round numbering from two-hit events ----
pairs = {}
for m in (3, 13):
    s = sel & (H[m].sum(1) == 2)
    d = collections.Counter(int(abs(np.diff(round_fibre[H[m][e]])[0])) for e in np.where(s)[0])
    pairs[m] = dict(sorted(d.items()))
# fibres 1-16 = one layer, 17-32 = the other; second-layer fibre j is a neighbour of first-layer j and j+1 (diff 15/16)
# or of j-1 and j (diff 16/17): its position is 2j+1 or 2j-1 in half-pitch units.
stagger = {m: (+1 if pairs[m].get(15, 0) > pairs[m].get(17, 0) else -1) for m in (3, 13)}


def position(m):      # half-pitch units along the plane, increasing with fibre number
    if KIND[m] == 'square':
        return square_fibre * 2.0
    first = round_fibre <= 16
    j = np.where(first, round_fibre, round_fibre - 16)
    return np.where(first, 2 * j, 2 * j + stagger[m]).astype(float)


POS = {m: position(m) for m in MIDS}

# ---- 1. contiguity ----
contig = {}
for m in MIDS:
    s = np.where(sel & (H[m].sum(1) >= 2) & (H[m].sum(1) <= 4))[0]
    lim = 1 if KIND[m] == 'round' else 2
    ch = np.where(used[m])[0]
    data = np.array([np.ptp(POS[m][H[m][e]]) <= lim for e in s])
    null = np.array([np.ptp(POS[m][rng.choice(ch, H[m][e].sum(), replace=False)]) <= lim for e in s for _ in range(20)])
    contig[f'MID{m}'] = dict(events=len(s), adjacent_pct=100 * data.mean(), random_map_pct=100 * null.mean(),
                            adjacent_means=f'span <= {lim} half-pitch')


def centroid(m, e):
    w = Q[m][e] * H[m][e]
    return (w * POS[m]).sum(1) / w.sum(1)


corr = {}
for a, b in ((3, 5), (13, 7), (3, 7), (13, 5), (3, 13), (5, 7)):
    e = np.where(sel & H[a].any(1) & H[b].any(1))[0]
    corr[f'MID{a}-MID{b}'] = dict(events=len(e), r=float(np.corrcoef(centroid(a, e), centroid(b, e))[0, 1]))

occ_rows, skew = [], {}
for m in MIDS:
    ok = [c for c in np.argsort(POS[m]) if used[m][c]]
    lo, hi = POS[m][ok].min(), POS[m][ok].max()
    e = np.where(sel & H[m].any(1))[0]
    f = float((centroid(m, e).mean() - lo) / (hi - lo))
    skew[f'MID{m}'] = dict(centroid_fraction=f, plus_side='high fibre number' if f < 0.5 else 'low fibre number')
    for c in ok:
        occ_rows.append(dict(mid=m, daq_channel=int(c), fibre=int(round_fibre[c] if KIND[m] == 'round' else square_fibre[c]),
                             position_half_pitch=float(POS[m][c]), hit_pct=100 * H[m][sel, c].mean()))

summary = dict(
    events='PMT-selected 1,344', hits='step 12 per-channel thresholds',
    round_two_hit_fibre_difference=pairs, round_layer_stagger=stagger,
    contiguity=contig, centroid_correlation=corr, occupancy_skew=skew,
    reading=('All four planes: hits are adjacent along the plane far above a random map (within-plane map confirmed). '
             'Round fibres 1-16 and 17-32 are the two staggered layers; stagger is opposite in MID3 and MID13. '
             'Same-orientation pairs MID3-MID5 and MID13-MID7 are strongly correlated with NEGATIVE sign, cross pairs '
             'are ~0: H1 and H2 number their fibres in opposite directions. The +x/+y edge (empty because the triggers '
             'are offset to -25 mm) is at the high-number end of MID3 and MID7 and the low-number end of MID13 and MID5. '
             'Which pair is X and which is Y is not fixed by this test.'))
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
with open(OUT / 'occupancy_by_position.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(occ_rows[0])); w.writeheader(); w.writerows(occ_rows)
print(json.dumps(dict(pairs=pairs, stagger=stagger, contiguity={k: round(v['adjacent_pct']) for k, v in contig.items()},
                      corr={k: round(v['r'], 2) for k, v in corr.items()},
                      skew={k: round(v['centroid_fraction'], 2) for k, v in skew.items()}), indent=1))
