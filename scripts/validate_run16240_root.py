"""Validate a closed Run 16240 job: closure checks of validate_root.py plus channel-map checks.

Passing means the output is internally consistent and the DAQ map/calibration
were applied as intended.  It is not a data-vs-simulation agreement test.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import uproot
from uproot.source.file import MemmapSource

PLANE_MIDS = (3, 13, 5, 7)

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('job', type=Path)
p.add_argument('--channel-map', type=Path, required=True, help='RUN16240_CHANNEL_MAP.json of the build')
a = p.parse_args()
job = a.job.resolve()
state = json.loads((job/'STATUS.json').read_text())
assert state['status'] == 'PROCESS_COMPLETE_ROOT_VALIDATION_REQUIRED', 'Do not read active or failed ROOT'
cmap = json.loads(a.channel_map.read_text())
daq_of_local = np.array([cmap['round_daq_of_local']]*2 + [cmap['square_daq_of_local']]*2)


def calib(name, column):
    out = np.full((4, 32), np.nan)
    with (job/name).open() as f:
        for r in csv.DictReader(f):
            out[PLANE_MIDS.index(int(r['mid'])), int(r['channel'])-1] = float(r[column])
    return out


try:
    with uproot.open(job/'result.root', handler=MemmapSource) as root:
        e = root['events'].arrays(library='np')
        sel = (e['t1'] > 0) & (e['t2'] > 0)
        n = int(sel.sum())
        assert n == state['target'] and np.array_equal(e['event'], np.arange(len(sel)))
        assert np.array_equal(e['accepted_t1t2_cumulative'], np.cumsum(sel))
        assert np.all(e['primary_z_mm'] == (2000 if state.get('use_building') else 150))   # building: source at z = 2 m
        measured = state['electronics_mode'] == 'local_calibration'
        assert np.all(e['measured_noise_enabled'] == int(measured))
        assert 'RUN16240_WORLD material=G4_Galactic rindex_2p70eV=1' in (job/'run.log').read_text()
        for key in ['waveform_digitization_enabled', 'scintillation_yield_scale',
                    'pde_scale', 'coupling_efficiency']:
            assert np.all(e[key] == 1), key
        assert root['v21_configuration'].arrays(library='np')['h2_square_fibre_count'][0] == 29

        # Channel map: the geometry routes every local channel to the sheet's DAQ pixel.
        g = root['v21_geometry_map'].arrays(['plane', 'local_channel', 'fanout_row', 'fanout_column'], library='np')
        daq = np.full((4, 32), -1)
        daq[g['plane'], g['local_channel']] = g['fanout_row']*8 + g['fanout_column']
        assert np.array_equal(daq, daq_of_local), 'geometry route differs from RUN16240_CHANNEL_MAP'
        assert all(sorted(r) == list(range(32)) for r in daq)

        ch = root['channels'].arrays(library='np')
        assert len(ch['event']) == 128*n
        assert np.all(ch['event'].reshape(-1, 128) == e['event'][sel, None])
        assert np.all(ch['global_channel'].reshape(-1, 128) == np.arange(128)[None, :])
        # Calibration lands on the fibre wired to its DAQ channel.
        if measured:
            noise_daq = calib('run16240_channel_noise.csv', 'pedestal_rms_median')
            expect_noise = np.take_along_axis(noise_daq, daq_of_local, axis=1).ravel()
            assert np.allclose(ch['noise_rms_adc'][:128], expect_noise, rtol=0, atol=1e-6), 'noise not DAQ-keyed'
        else:
            assert np.all(ch['noise_only_adc'] == 0), 'electronics smoke must not add measured noise'
        thr_daq = calib('run16240_thresholds.csv', 'threshold')
        expect_thr = np.take_along_axis(thr_daq, daq_of_local, axis=1).ravel()
        assert np.allclose(ch['threshold_adc'][:128], expect_thr, rtol=0, atol=1e-9), 'threshold not DAQ-keyed'

        hit = (ch['final_adc'] > ch['threshold_adc']).reshape(-1, 4, 32).any(axis=2)
        for i, k in enumerate(['round_x', 'round_y', 'square_x', 'square_y']):
            assert np.array_equal(hit[:, i], e[f'park_{k}_hit'][sel] > 0), k
        loss = root['loss_summary'].arrays(library='np')
        assert len(loss['event']) == 4*n
        for key in ['unclassified', 'duplicate_terminal_marks', 'terminal_minus_registered',
                    'registered_minus_legacy_produced']:
            assert np.all(loss[key] == 0), key
        counts = {f'MID{m}': int(h.sum()) for m, h in zip(PLANE_MIDS, hit.T)}
        h1, h2 = hit[:, 0] & hit[:, 1], hit[:, 2] & hit[:, 3]
        counts.update(H1=int(h1.sum()), H2=int(h2.sum()), all_four=int((h1 & h2).sum()))
        result = dict(status='PASS', generated=len(sel), T1T2=n, counts=counts,
                      produced=int(e['produced'][sel].sum()), detected=int(e['detected'][sel].sum()),
                      root_sha256=hashlib.sha256((job/'result.root').read_bytes()).hexdigest())
    (job/'VALIDATION.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
except BaseException as exc:
    (job/'VALIDATION.json').write_text(json.dumps(dict(status='FAIL', error=repr(exc)), indent=2)+'\n')
    raise
