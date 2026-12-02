"""Step 59b. Slide table of the fibre-shift scan (results/59_fibre_shift/slide_table_all_shifts.csv) from step 59's summary.
diff(sigma) = (sim - data) / sqrt(err_sim^2 + err_data^2); chi2 over the 16 hit patterns with binomial errors of both."""
import csv, json, math
from config import RESULTS
S = json.loads((RESULTS / '59_fibre_shift/summary.json').read_text())
D, nd, sh = S['data'], S['n_data'], S['shifts']
ks = list(sh)
pm = lambda v: f"{v['value']:.1f} ± {v['err']:.1f}"
rows = [['item'] + [f'{k}mm' for k in ks] + ['data'], ['시뮬 트리거 수'] + [sh[k]['n_sim'] for k in ks] + [nd]]
names = [('none', 'none'), ('H1', 'H1'), ('H2', 'H2'), ('four', '네 면')] + [(f'plane_MID{m}', f'MID{m}') for m in (3, 13, 5, 7)]
for key, lab in names:
    rows.append([lab] + [pm(sh[k]['sim'][key]) for k in ks] + [pm(D[key])])
for key, lab in [n for n in names if n[0] != 'four']:
    rows.append([f'{lab} 차이(σ)'] + [f"{(sh[k]['sim'][key]['value'] - D[key]['value']) / math.hypot(sh[k]['sim'][key]['err'], D[key]['err']):+.1f}" for k in ks] + [''])
for pat in ['MID7', 'MID13', 'MID13+MID7', 'MID5+MID7', 'MID13+MID5+MID7', 'MID3+MID13+MID5+MID7']:
    rows.append([f'패턴 {pat}만' if '+' not in pat else f'패턴 {pat}'] + [sh[k]['patterns'][pat]['sim'] for k in ks] + [sh[ks[0]]['patterns'][pat]['data']])
def chi2(v):
    ns = v['n_sim']; c = 0.
    for x in v['patterns'].values():
        s, d = x['sim'] / 100, x['data'] / 100
        c += (s - d) ** 2 / (d * (1 - d) / nd + s * (1 - s) / ns + 1e-12)
    return round(c)
rows.append(['16패턴 χ² (자유도 15)'] + [chi2(sh[k]) for k in ks] + [''])
for m in (3, 13, 5, 7):
    rows.append([f'MID{m} 활성 영역 밖 반응'] + [sh[k]['split'][f'MID{m}']['from_outside'] for k in ks] + [''])
with open(RESULTS / '59_fibre_shift/slide_table_all_shifts.csv', 'w', newline='') as fh:
    csv.writer(fh).writerows(rows)
print('\n'.join(','.join(map(str, r)) for r in rows))
