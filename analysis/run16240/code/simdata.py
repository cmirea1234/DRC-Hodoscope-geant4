"""Shared loaders for steps 18+: data Q with the step-12 criterion, and the simulation in the step-16/17 convention.

Simulation convention (steps 16-17): 'swapped' plane mapping (MID3=H1Y, MID13=H1X, MID5=H2Y, MID7=H2X; planes read as
MID13/MID7 mirrored), measured gain (step 15), data Q/peak ratio, real noise from cleaned noise windows (step 12),
optional light fraction f per plane (step 17).
"""
import collections
import csv
import json
import numpy as np
import uproot
from config import RESULTS, MIDS, NEV, PED, SIG, EVENT_CSV, CALIB, PE_PLANE, SIM_CAMPAIGNS, F_SUMMARY
from inputs import campaign_jobs, read_wave

CAMPAIGNS = list(SIM_CAMPAIGNS)
CMAP = json.loads((CALIB / 'RUN16240_CHANNEL_MAP.json').read_text())
MAP = dict(sim_plane=(1, 0, 3, 2), mirror=(False, True, False, True))
SIM_AXIS = ('x', 'y', 'x', 'y')   # coordinate measured by data plane MID3, MID13, MID5, MID7 (sim 'H1Y' measures x)
NOISE = {'A': (560, 700), 'B': (700, 840), 'C': (840, 980)}
PE = np.array(PE_PLANE)   # per plane, step 62 (was 1628.0)


def calibration():
    """Load the data calibration without requiring a completed fit from step 17."""
    with (RESULTS / '12_per_channel_threshold/channel_thresholds.csv').open(newline='') as stream:
        rows = {(int(r['mid']), int(r['channel'])): r for r in csv.DictReader(stream)}
    threshold = np.array([[float(rows[m, c]['threshold']) for c in range(32)] for m in MIDS])
    use = np.array([[rows[m, c]['used_in_plane'] == '1' for c in range(32)] for m in MIDS])
    planes = json.loads((RESULTS / '15_dark_count_gain/summary.json').read_text())['planes']
    spe = np.array([planes[f'MID{m}']['spe_amplitude_adc'] for m in MIDS])
    return threshold, use, spe


def criterion():
    planes = json.loads(F_SUMMARY.read_text())['f_per_plane']
    fractions = np.array([planes[f'MID{m}']['f'] for m in MIDS])
    return (*calibration(), fractions)


def load_data(USE):
    pmt = np.zeros(NEV, bool)
    with EVENT_CSV.open(newline='') as stream:
        for r in csv.DictReader(stream):
            pmt[int(r['event'])] = r['PMT_selected'] == '1'
    QS = np.zeros((NEV, 4, 32)); QN = {k: np.zeros((NEV, 4, 32)) for k in NOISE}; R = np.zeros(4)
    for i, m in enumerate(MIDS):
        raw = read_wave(m)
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


def load_local(campaigns, event_branches=None):
    """Return channels in simulation order. Read event truth only when requested."""
    peaks, gains, events = [], [], collections.defaultdict(list)
    for campaign in campaigns:
        start = len(peaks)
        for job in campaign_jobs(campaign):
            with uproot.open(job / 'result.root') as root:
                ch = root['channels'].arrays(
                    ['event', 'plane', 'local_channel', 'noiseless_adc', 'gain_adc_per_pe'], library='np')
                if event_branches is not None:
                    ev = root['events'].arrays(['event', 't1', 't2', *event_branches], library='np')
            order = np.lexsort((ch['local_channel'], ch['plane'], ch['event']))
            n, extra = divmod(len(order), 128)
            if extra:
                raise ValueError(f'{job}: incomplete channel data (expected 128 rows per trigger)')
            ids = ch['event'][order].reshape(n, 128)
            if event_branches is not None:
                sel = (ev['t1'] > 0) & (ev['t2'] > 0)
                if not np.array_equal(ev['event'][sel], ids[:, 0]):
                    raise ValueError(f'{job}: channels and selected events do not match')
            if n == 0:
                continue
            planes = ch['plane'][order].reshape(n, 4, 32)
            local = ch['local_channel'][order].reshape(n, 4, 32)
            if (not np.all(ids == ids[:, :1]) or not np.all(planes == np.arange(4)[:, None])
                    or not np.all(local == np.arange(32))):
                raise ValueError(f'{job}: expected four complete planes per trigger')
            peaks.append(ch['noiseless_adc'][order].reshape(n, 4, 32))
            gains.append(ch['gain_adc_per_pe'][order].reshape(n, 4, 32)[0])
            for branch in event_branches or ():
                events[branch].append(ev[branch][sel])
        if len(peaks) == start:
            raise ValueError(f'{campaign}: no T1/T2 coincidences in validated tasks')
    return np.concatenate(peaks), np.mean(gains, 0), {b: np.concatenate(v) for b, v in events.items()}


def to_daq(Pl, Gl, mapping):
    Pd = np.zeros_like(Pl)
    Gd = np.ones((4, 32))
    for i in range(4):
        sp = mapping['sim_plane'][i]
        d = daq_of_local(sp, mapping['mirror'][i])
        Pd[:, i, d] = Pl[:, sp, :]
        Gd[i, d] = Gl[sp, :]
    return Pd, Gd


def load_sim(event_branches=()):
    peaks, gains, events = load_local(CAMPAIGNS, event_branches)
    return (*to_daq(peaks, gains, MAP), events)


def sim_q(Pd, Gd, SPE, R, noise_pool, f, rng):
    """One noise overlay of data-like Q for the simulation with light fraction f (per plane)."""
    Q0 = Pd * (SPE[:, None] / Gd * R[:, None])[None]
    npe = np.rint(Pd / Gd[None]).astype(np.int64)
    thin = rng.binomial(npe, np.broadcast_to(np.asarray(f, float)[None, :, None], npe.shape))
    return Q0 * np.where(npe > 0, thin / np.maximum(npe, 1), 0.) + noise_pool[rng.integers(0, len(noise_pool), len(Pd))]


def positions_mm(stagger=(1, -1)):
    """Physical position (mm) along each plane in increasing fibre number, 0.5 mm per half pitch."""
    with (CALIB / 'channel_map.csv').open(newline='') as stream:
        cm = list(csv.DictReader(stream))
    rf = np.array([int(r['round_fibre_1_based']) for r in cm])
    sf = np.array([int(r['square_fibre_1_based']) if r['square_has_fibre'] == '1' else -1 for r in cm])
    first = rf <= 16
    j = np.where(first, rf, rf - 16)
    return [0.5 * np.where(first, 2 * j, 2 * j + stagger[0]), 0.5 * np.where(first, 2 * j, 2 * j + stagger[1]),
            0.5 * 2.0 * sf, 0.5 * 2.0 * sf]
