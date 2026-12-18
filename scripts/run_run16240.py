"""Run one Run 16240 cosmic-muon job with the hodoscope-run16240 binary.

The default geometry and source come from macros/original.mac. For the
paper geometry and unbiased source use the options in run16240_campaign.sub.
The simulation's 150/281-sample settings are independent of the 140-sample
data integration window used in the analysis.
"""
import argparse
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
p.add_argument('--trigger-extend-mm', type=float, default=0.,
               help='lengthen both trigger bars toward their PMT end (T1: -x, T2: -y) by this many mm')
p.add_argument('--straight-fanout', action='store_true',
               help='fan-out fibres run straight from bend start to SiPM, all planes spreading uniformly '
                    '(fanoutLinearFanout + run16240FanoutUniformSpread; needs a build with the latter)')
p.add_argument('--fibre-shift-mm', type=float, default=0.,
               help='move every fibre d mm toward its SiPM (far-end extension 40-d mm; bend and SiPM move with it, crossing region fixed)')
p.add_argument('--world-galactic', action='store_true',
               help='world volume G4_Galactic instead of G4_AIR (needs a build with run16240WorldGalactic)')
p.add_argument('--use-building', action='store_true',
               help='three concrete slabs (z = 50, 75, 100 cm, 2.4 x 2.4 m) + blackout sheet; source plane moves to z = 2 m')
p.add_argument('--concrete-mm', type=float, default=150.,
               help='thickness of EACH of the three slabs (only with --use-building)')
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
if a.straight_fanout:
    OVERRIDES += '/hodo/fanoutLinearFanout true\n/hodo/run16240FanoutUniformSpread true\n'
if a.fibre_shift_mm:
    assert 0. < a.fibre_shift_mm < 40., 'fibre shift must leave a far-end extension > 0'
    OVERRIDES += f'/hodo/fibreFarEndExtension {40. - a.fibre_shift_mm} mm\n'
if a.world_galactic:
    OVERRIDES += '/hodo/run16240WorldGalactic true\n'
if a.trigger_extend_mm:
    assert 0. < a.trigger_extend_mm <= 50., 'trigger extension out of range'
    L = a.trigger_extend_mm
    OVERRIDES += f'''/hodo/triggerLength {60. + L} mm
/hodo/trigger1OffsetX {-25. - L / 2} mm
/hodo/trigger2OffsetY {-25. - L / 2} mm
'''
if a.use_building:
    assert 50. <= a.concrete_mm <= 240., 'slabs are 25 cm apart'
    OVERRIDES += f'''/hodo/useBuilding true
/hodo/concreteThickness {a.concrete_mm} mm
'''
verify()
exe = a.binary.resolve()
if not exe.is_file():
    p.error(f'Run the smoke build first. Binary not found: {exe}')
out = a.output.resolve()
out.mkdir(parents=True, exist_ok=False)
for name in ('SiPM_channel_gain_vs_bias.dat', *(f'single_pe_template_group{i}.csv' for i in range(1, 5))):
    shutil.copy2(BASE/'data/runtime'/name, out/name)
for name in ('run16240_channel_noise.csv', 'run16240_thresholds.csv'):
    shutil.copy2(BASE/'data/run16240'/name, out/name)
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
record = dict(model='run16240', seed=a.seed, target=a.target, status='RUNNING', root='result.root',
              source_model=a.source_model, source_half_mm=a.source_half_mm,
              use_building=a.use_building, world_galactic=a.world_galactic, straight_fanout=a.straight_fanout, fibre_shift_mm=a.fibre_shift_mm, trigger_extend_mm=a.trigger_extend_mm, concrete_mm_each=a.concrete_mm if a.use_building else None,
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
    for key in ('measured noise RMS channels loaded=128', 'mean+5RMS thresholds loaded=128',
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
