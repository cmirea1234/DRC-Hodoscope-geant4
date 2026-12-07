"""Plot exit_kinematics.csv/.npz: scattering angle vs E (with Highland), energy loss, beam size vs distance, secondaries."""
import sys
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = Path(sys.argv[1]); a = np.atleast_1d(np.genfromtxt(d/'exit_kinematics.csv', delimiter=',', names=True, deletechars='')); E = a['energy_gev']
C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2']
XX0 = 0.036   # 2x5 mm trigger + H1 (~2.9 mm) + H2 (~1.9 mm) polystyrene-like, X0 ~ 41 cm
fig, ax = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
Ef = np.linspace(.4, 6, 200)
hl = 13.6/(Ef*1e3)*np.sqrt(XX0)*(1+.038*np.log(XX0))*1e3
x = ax[0, 0]; x.plot(Ef, hl, color='0.55', lw=1.5, label=f'Highland, x/X0 = {XX0}')
x.plot(E, a['theta_x_sigma_mrad'], 'o-', color=C[0], label='θx σ (MAD)'); x.plot(E, a['theta_y_sigma_mrad'], 's--', color=C[1], label='θy σ (MAD)')
x.set_yscale('log'); x.set_yticks([.3, .5, 1, 2, 5]); x.set_yticklabels(['0.3', '0.5', '1', '2', '5']); x.minorticks_off(); x.set_ylabel('mrad'); x.set_title('Primary e⁻ scattering angle after H2', loc='left')
x = ax[0, 1]
for k, lab, c in [('eloss_gt1_pct', 'ΔE > 1 %', C[0]), ('eloss_gt10_pct', 'ΔE > 10 %', C[1]), ('eloss_gt50_pct', 'ΔE > 50 %', C[2]), ('eloss_mean_pct', 'mean ΔE / E (%)', C[6])]:
    x.plot(E, a[k], 'o-', color=c, label=lab)
x.set_ylabel('% of triggered events'); x.set_title('Primary e⁻ energy loss (mostly bremsstrahlung)', loc='left')
x = ax[1, 0]; D = np.array([0, .5, 1, 2])
for c, e in zip(C, [0.5, 1, 2, 3, 5.8]):
    i = np.argmin(abs(E-e))
    x.plot(D, [a[f'scatter_disp_sigma_{k:g}m_mm'][i] if k else 0 for k in D], 'o-', color=c, label=f'{E[i]:g} GeV')
x.set_xlabel('Distance downstream of H2 [m]'); x.set_ylabel('mm'); x.set_title('Extra beam spread from scattering (σ of θ·L)', loc='left')
x = ax[1, 1]
x.plot(E, a['gamma_per_event_gt1mev'], 'o-', color=C[0], label='γ > 1 MeV per event')
x.plot(E, a['charged_sec_per_event_gt1mev'], 's-', color=C[1], label='secondary e± > 1 MeV per event')
x.plot(E, a['gamma_energy_frac_pct']/100, '^--', color=C[6], label='γ energy / beam energy')
x.set_title('Secondaries crossing the exit plane', loc='left')
for x in ax.flat:
    x.grid(alpha=.25); x.legend(fontsize=8, frameon=False)
    if x is not ax[1, 0]: x.set_xlabel('Beam energy [GeV]')
fig.savefig(d/'exit_kinematics.png', dpi=130); print(d/'exit_kinematics.png')
