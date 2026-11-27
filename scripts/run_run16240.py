"""Run one Run 16240 cosmic-muon job with the hodoscope-run16240 binary.

Physics, geometry and cosmic source are those of macros/original.mac (same
trigger/hodoscope spacing and offsets as Run 16240).  Overrides are limited to:
  * local DAQ-keyed calibration, or zero noise and a fixed 80 ADC cut for the smoke run
  * pedestal/peak windows of the Run 16240 data analysis (150 / 281 samples)
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import time

from verify_bundle import BASE, verify

OVERRIDES = '''
# ---- Run 16240 overrides (scripts/run_run16240.py) ----
/hodo/pedestalWindowSamples 150
/hodo/peakWindowSamples 281
'''

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--seed', type=int, required=True)
p.add_argument('--target', type=int, default=5)
p.add_argument('--binary', type=Path, required=True)
p.add_argument('--output', type=Path, required=True)
p.add_argument('--timeout-hours', type=float, default=12)
p.add_argument('--source-model', choices=['target_backproject', 'uniform_source_plane'],
               default='target_backproject',
               help='target_backproject forces every muon through +/-16 mm at T1 z (biased: '
                    'T1 spans x=-55..5 mm); uniform_source_plane samples position independently')
p.add_argument('--source-half-mm', type=float, default=140.,
               help='uniform_source_plane half size at z=150 mm; must cover T1 +/- 70 mm (45 deg)')
p.add_argument('--h1-bend-from-far-end-mm', type=float, default=0.,
               help='measured fibre length from taped far end to H1 bend start (0 = original geometry)')
p.add_argument('--h2-bend-from-far-end-mm', type=float, default=0.,
               help='measured fibre length from taped far end to H2 bend start (0 = original geometry)')
p.add_argument('--fanout-length-mm', type=float, default=0.,
               help='axial fan-out length from bend start to SiPM face (0 = original 100 mm)')
p.add_argument('--use-building', action='store_true',
               help='three concrete slabs (z = 50, 75, 100 cm, 2.4 x 2.4 m) + blackout sheet; source plane moves to z = 2 m')
p.add_argument('--concrete-mm', type=float, default=150.,
               help='thickness of EACH of the three slabs (only with --use-building)')
p.add_argument('--calibration-dir', type=Path, help='Directory containing private Run 16240 noise and threshold calibration CSV files; omit for a no-noise, 80 ADC smoke run.')
a = p.parse_args()
assert 0 < a.target <= 500 and 0 < a.seed < 2000000000-17
lengths = (a.h1_bend_from_far_end_mm, a.h2_bend_from_far_end_mm, a.fanout_length_mm)
if any(lengths):
    assert all(0. <= v <= 200. for v in lengths), 'fibre lengths out of range'
    OVERRIDES += f'''/hodo/run16240BendFromFarEndH1 {a.h1_bend_from_far_end_mm} mm
/hodo/run16240BendFromFarEndH2 {a.h2_bend_from_far_end_mm} mm
/hodo/run16240FanoutLength {a.fanout_length_mm} mm
'''
if a.source_model == 'uniform_source_plane':
    if a.use_building:   # source at z = 2 m, world half 2.5 m: cover T1 up to ~43 deg
        assert 1000. <= a.source_half_mm <= 2400., 'building: source plane must cover T1 at z=2 m and stay inside world'
    else:
        assert 125. <= a.source_half_mm < 250., 'source plane must cover T1 footprint and stay inside world'
    OVERRIDES += f'''/hodo/cosmicPositionModel uniform_source_plane
/hodo/cosmicSourceHalfX {a.source_half_mm} mm
/hodo/cosmicSourceHalfY {a.source_half_mm} mm
'''
if a.use_building:
    assert 50. <= a.concrete_mm <= 240., 'slabs are 25 cm apart'
    OVERRIDES += f'''/hodo/useBuilding true
/hodo/concreteThickness {a.concrete_mm} mm
'''
verify()
out = a.output.resolve()
out.mkdir(parents=True, exist_ok=False)
for name in ('SiPM_channel_gain_vs_bias.dat', *(f'single_pe_template_group{i}.csv' for i in range(1, 5))):
    shutil.copy2(BASE/'data/runtime'/name, out/name)
if a.calibration_dir is None:
    OVERRIDES += '/hodo/useMeasuredNoise false\n'
    with (out/'run16240_thresholds.csv').open('w', newline='') as stream:
        rows = csv.writer(stream)
        rows.writerow(('mid', 'channel', 'ped_mean', 'ped_rms', 'threshold'))
        for mid in (3, 13, 5, 7):
            for channel in range(1, 33):
                rows.writerow((mid, channel, 0, 0, 80))
else:
    for name in ('run16240_channel_noise.csv', 'run16240_thresholds.csv'):
        shutil.copy2(a.calibration_dir/name, out/name)
macro = (BASE/'macros/original.mac').read_text() + OVERRIDES + f'''
/random/setSeeds {a.seed} {a.seed+17}
/hodo/cosmicSeed {a.seed}
/hodo/targetCoincidences {a.target}
/hodo/diagnosticRootFile result
/run/initialize
/process/inactivate Cerenkov
/geometry/navigator/check_mode true
/geometry/navigator/push_notify true
/run/beamOn 20000000
/control/echo RUN16240_JOB_COMPLETE
'''
(out/'run.mac').write_text(macro)
exe = a.binary.resolve()
record = dict(electronics_mode='local_calibration' if a.calibration_dir is not None else 'noise_disabled',
              required_world_material='G4_Galactic', model='run16240', seed=a.seed, target=a.target, status='RUNNING', root='result.root',
              source_model=a.source_model, source_half_mm=a.source_half_mm,
              use_building=a.use_building, concrete_mm_each=a.concrete_mm if a.use_building else None,
              fibre_lengths_mm=dict(h1_bend_from_far_end=lengths[0], h2_bend_from_far_end=lengths[1], fanout=lengths[2]),
              macro_sha256=hashlib.sha256(macro.encode()).hexdigest(), started=time.time(),
              binary=str(exe), binary_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
              inputs_sha256={f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                             for f in sorted(out.iterdir()) if f.suffix in ('.csv', '.dat')})


def save():
    tmp = out/'STATUS.json.tmp'
    tmp.write_text(json.dumps(record, indent=2)+'\n')
    tmp.replace(out/'STATUS.json')


save()
bad = re.compile(r'G4Exception-START|Stuck Track|GeomNav\d|GeomVol\d|Segmentation fault|COMMAND NOT FOUND|Illegal application state')
proc = None
try:
    with (out/'run.log').open('w') as log:
        proc = subprocess.Popen([str(exe), 'run.mac'], cwd=out, stdout=log, stderr=subprocess.STDOUT)
        start = time.monotonic()
        while proc.poll() is None:
            assert time.monotonic()-start < a.timeout_hours*3600, 'job timeout'
            time.sleep(5)
    text = (out/'run.log').read_text(errors='replace')
    assert not bad.search(text), 'Runtime diagnostic: inspect run.log'
    assert proc.returncode == 0, f'process exited {proc.returncode}'
    assert 'RUN16240_JOB_COMPLETE' in text
    expected = 128 if a.calibration_dir is not None else 0
    for key in ('RUN16240_WORLD material=G4_Galactic rindex_2p70eV=1', f'measured noise RMS channels loaded={expected} ', 'mean+5RMS thresholds loaded=128',
                'Run16240 MID3,13,5,7', f'COSMIC_POSITION model={a.source_model}',
                *(['RUN16240_FIBRE_LENGTHS'] if any(lengths) else [])):
        assert key in text, f'missing log line: {key}'
    record.update(status='PROCESS_COMPLETE_ROOT_VALIDATION_REQUIRED', elapsed_seconds=time.time()-record['started'])
except BaseException as exc:
    if proc is not None and proc.poll() is None:
        proc.kill()
        proc.wait()
    record.update(status='FAILED', error=repr(exc))
    raise
finally:
    save()
print(record['status'], out)
