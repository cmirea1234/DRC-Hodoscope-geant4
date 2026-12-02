"""Shared loaders for steps 18+: data Q with the step-12 criterion, and the simulation in the step-16/17 convention.

Simulation convention (steps 16-17): 'swapped' plane mapping (MID3=H1Y, MID13=H1X, MID5=H2Y, MID7=H2X; planes read as
MID13/MID7 mirrored), measured gain (step 15), data Q/peak ratio, real noise from cleaned noise windows (step 12),
optional light fraction f per plane (step 17).
"""
import collections
import csv
import json
from pathlib import Path
import numpy as np
import uproot
from config import WAVE, RESULTS, MIDS, NEV, PED, SIG, EVENT_CSV, RUN, REPO, CALIB, PE_PLANE

CAMPAIGNS = ['run16240_muons_uniform_5000_20261113', 'run16240_muons_uniform_500_20261113']
CMAP = json.loads((CALIB / 'RUN16240_CHANNEL_MAP.json').read_text())
MAP = dict(sim_plane=(1, 0, 3, 2), mirror=(False, True, False, True))
SIM_AXIS = ('x', 'y', 'x', 'y')   # coordinate measured by data plane MID3, MID13, MID5, MID7 (sim 'H1Y' measures x)
NOISE = {'A': (560, 700), 'B': (700, 840), 'C': (840, 980)}
PE = np.array(PE_PLANE)   # per plane, step 62 (was 1628.0)


def criterion():
    TH = {(int(r['mid']), int(r['channel'])): r for r in csv.DictReader(open(RESULTS / '12_per_channel_threshold/channel_thresholds.csv'))}
    T = np.array([[float(TH[(m, c)]['threshold']) for c in range(32)] for m in MIDS])
    USE = np.array([[TH[(m, c)]['used_in_plane'] == '1' for c in range(32)] for m in MIDS])
    SPE = np.array([json.loads((RESULTS / '15_dark_count_gain/summary.json').read_text())['planes'][f'MID{m}']['spe_amplitude_adc'] for m in MIDS])
    F = np.array([json.loads((RESULTS / '17_light_yield_f/summary.json').read_text())['f_per_plane'][f'MID{m}']['f'] for m in MIDS])
    return T, USE, SPE, F


def load_data(USE):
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
    noise_pool = np.concatenate([QN[k][~(((QN[k] > 2 * PE[None, :, None]) & USE).any(2).sum(1) >= 2)] for k in NOISE])
    return QS, pmt, R, noise_pool


def daq_of_local(sp, mirror):
    if sp < 2:
        b = CMAP['round_daq_of_local']; return [b[31 - k] for k in range(32)] if mirror else list(b)
    b = CMAP['square_daq_of_local']; return [b[28 - k] if k < 29 else b[k] for k in range(32)] if mirror else list(b)


def load_sim(event_branches=()):
    P, G, E = [], [], collections.defaultdict(list)
    for c in CAMPAIGNS:
        for job in sorted((REPO / 'runs' / c).glob('task_*')):
            v = job / 'VALIDATION.json'
            if not (v.exists() and json.loads(v.read_text()).get('status') == 'PASS'):
                continue
            with uproot.open(job / 'result.root') as f:
                ch = f['channels'].arrays(['event', 'plane', 'local_channel', 'noiseless_adc', 'gain_adc_per_pe'], library='np')
                ev = f['events'].arrays(['event', 't1', 't2', *event_branches], library='np')
            o = np.lexsort((ch['local_channel'], ch['plane'], ch['event'])); n = len(o) // 128
            sel = (ev['t1'] > 0) & (ev['t2'] > 0)
            assert np.array_equal(ev['event'][sel], ch['event'][o].reshape(n, 128)[:, 0])
            P.append(ch['noiseless_adc'][o].reshape(n, 4, 32)); G.append(ch['gain_adc_per_pe'][o].reshape(n, 4, 32)[0])
            for b in event_branches:
                E[b].append(ev[b][sel])
    Pl, Gl = np.concatenate(P), np.mean(G, 0)
    Pd = np.zeros_like(Pl); Gd = np.ones((4, 32))
    for i in range(4):
        sp = MAP['sim_plane'][i]; d = daq_of_local(sp, MAP['mirror'][i])
        Pd[:, i, d] = Pl[:, sp, :]; Gd[i, d] = Gl[sp, :]
    return Pd, Gd, {b: np.concatenate(v) for b, v in E.items()}


def sim_q(Pd, Gd, SPE, R, noise_pool, f, rng):
    """One noise overlay of data-like Q for the simulation with light fraction f (per plane)."""
    Q0 = Pd * (SPE[:, None] / Gd * R[:, None])[None]
    npe = np.rint(Pd / Gd[None]).astype(np.int64)
    thin = rng.binomial(npe, np.broadcast_to(np.asarray(f, float)[None, :, None], npe.shape))
    return Q0 * np.where(npe > 0, thin / np.maximum(npe, 1), 0.) + noise_pool[rng.integers(0, len(noise_pool), len(Pd))]


def positions_mm(stagger=(1, -1)):
    """Physical position (mm) along each plane in increasing fibre number, 0.5 mm per half pitch."""
    cm = list(csv.DictReader(open(CALIB / 'channel_map.csv')))
    rf = np.array([int(r['round_fibre_1_based']) for r in cm])
    sf = np.array([int(r['square_fibre_1_based']) if r['square_has_fibre'] == '1' else -1 for r in cm])
    first = rf <= 16
    j = np.where(first, rf, rf - 16)
    return [0.5 * np.where(first, 2 * j, 2 * j + stagger[0]), 0.5 * np.where(first, 2 * j, 2 * j + stagger[1]),
            0.5 * 2.0 * sf, 0.5 * 2.0 * sf]
