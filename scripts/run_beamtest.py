"""Run one beam-test job with the hodoscope-beamtest binary (scripts/build_beamtest_source.py).

Detector: Run 16240 final hodoscope and triggers unchanged
  (trigger 10 x 80 x 5 mm, fibre 160 mm = 100 mm straight + 60 mm straight fan-out, fibre shift 20 mm).
Layout along the beam (beam goes -z; z = centre of each element):
  source -> T1 -> T2 (crossed, 1 mm apart) -> H1 -> H2
  T2-H1 = --trigger-gap-mm (default 50), H1-H2 = --hodo-spacing-mm (default 50), H1/H2 centred on z = 0.
Beam: e- (default), parallel along -z, Gaussian x/y around the trigger crossing centre (0, 0).
  sigma_x, sigma_y from data/beamtest/kek2026_wc_beam_sigma.csv for --energy-gev,
  or given with --sigma-x-mm/--sigma-y-mm.
Beam profile: --beam-profile gaussian (default, sigma table) or wc: each event samples one measured
  WC (x, y) row of data/beamtest/wc_profile/E<energy>GeV.txt (analysis/kek2026_beam_profile/make_wc_profile_files.py).
World: G4_Galactic as in the Run 16240 final simulation; --world-air for G4_AIR.
Event count: --target T1&T2 coincidences (as Run 16240).
Exit scoring: --exit-scoring records every non-optical particle crossing z = H2 centre - 5 mm downward
  (beam_exit ntuple) and kills optical-photon transport (/hodo/generationOnlyKill true): charged-particle
  transport, triggers (energy deposit) and scintillation generation unchanged, fibre signals NOT simulated.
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

SIGMA_TABLE = BASE/'data/beamtest/kek2026_wc_beam_sigma.csv'
TRIGGER_THICKNESS = 5.
TRIGGER_PAIR_GAP = 1.      # T1-T2 face gap (mm)
SOURCE_BEFORE_T1 = 30.     # mm upstream of the T1 centre

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--seed', type=int, required=True)
p.add_argument('--target', type=int, default=5, help='number of T1&T2 coincidences')
p.add_argument('--binary', type=Path, required=True)
p.add_argument('--output', type=Path, required=True)
p.add_argument('--timeout-hours', type=float, default=12)
p.add_argument('--energy-gev', type=float, required=True)
p.add_argument('--particle', default='e-')
p.add_argument('--sigma-x-mm', type=float, default=None, help='override the table value')
p.add_argument('--sigma-y-mm', type=float, default=None, help='override the table value')
p.add_argument('--mean-x-mm', type=float, default=0.)
p.add_argument('--mean-y-mm', type=float, default=0.)
p.add_argument('--trigger-gap-mm', type=float, default=50., help='T2 centre to H1 centre')
p.add_argument('--hodo-spacing-mm', type=float, default=50., help='H1 centre to H2 centre')
p.add_argument('--fibre-shift-mm', type=float, default=20.)
p.add_argument('--beam-profile', choices=('gaussian', 'wc'), default='gaussian')
p.add_argument('--exit-scoring', action='store_true', help='kinematics-only run with the beam_exit plane after H2')
p.add_argument('--world-air', action='store_true', help='G4_AIR world instead of the Run 16240 G4_Galactic')
a = p.parse_args()
assert 0 < a.target <= 100000 and 0 < a.seed < 2000000000-17
assert 0. < a.energy_gev <= 100.

sx, sy = a.sigma_x_mm, a.sigma_y_mm
table_row = None
if sx is None or sy is None:
    rows = [r for r in csv.DictReader(l for l in SIGMA_TABLE.read_text().splitlines() if not l.startswith('#'))]
    match = [r for r in rows if abs(float(r['energy_gev'])-a.energy_gev) < 1e-6]
    assert match, f'energy {a.energy_gev} GeV not in {SIGMA_TABLE.name}; give --sigma-x-mm/--sigma-y-mm'
    table_row = match[0]
    sx = float(table_row['sigma_x_mm']) if sx is None else sx
    sy = float(table_row['sigma_y_mm']) if sy is None else sy
assert sx >= 0. and sy >= 0.
profile_src = None
if a.beam_profile == 'wc':
    profile_src = BASE/f'data/beamtest/wc_profile/E{a.energy_gev:g}GeV.txt'
    assert profile_src.exists(), (f'missing {profile_src}: the WC profiles are not in the repository; make them with '
                                  'analysis/kek2026_beam_profile/make_wc_profile_files.py (needs the KEK 2026 WC data), or use --beam-profile gaussian')
    sx = sy = 0.

assert 20. <= a.hodo_spacing_mm <= 150. and 20. <= a.trigger_gap_mm <= 100.
h1_z, h2_z = a.hodo_spacing_mm/2, -a.hodo_spacing_mm/2
t2_z = h1_z+a.trigger_gap_mm
t1_z = t2_z+TRIGGER_THICKNESS+TRIGGER_PAIR_GAP
src_z = t1_z+SOURCE_BEFORE_T1
assert src_z < 245., 'layout does not fit the 250 mm world'
assert 0. < a.fibre_shift_mm < 40.

L = 20.   # trigger bars 60 -> 80 mm toward the PMT end (Run 16240 final)
OVERRIDES = f'''
# ---- Beam test (scripts/run_beamtest.py) ----
/hodo/pedestalWindowSamples 150
/hodo/peakWindowSamples 281
/hodo/run16240BendFromFarEndH1 100 mm
/hodo/run16240BendFromFarEndH2 100 mm
/hodo/run16240FanoutLength 60 mm
/hodo/fanoutLinearFanout true
/hodo/run16240FanoutUniformSpread true
/hodo/fibreFarEndExtension {40.-a.fibre_shift_mm} mm
/hodo/triggerLength {60.+L} mm
/hodo/trigger1OffsetX {-25.-L/2} mm
/hodo/trigger2OffsetY {-25.-L/2} mm
/hodo/trigger1Z {t1_z} mm
/hodo/trigger2Z {t2_z} mm
/hodo/h1FanoutZ {h1_z} mm
/hodo/h2FanoutZ {h2_z} mm
/hodo/cosmicBeam false
/hodo/beamTestMode true
/hodo/beamParticle {a.particle}
/hodo/beamEnergy {a.energy_gev} GeV
/hodo/beamMeanX {a.mean_x_mm} mm
/hodo/beamMeanY {a.mean_y_mm} mm
/hodo/beamSigmaX {sx} mm
/hodo/beamSigmaY {sy} mm
/hodo/beamSourceZ {src_z} mm
'''
if not a.world_air:
    OVERRIDES += '/hodo/run16240WorldGalactic true\n'
if profile_src is not None:
    OVERRIDES += '/hodo/beamProfileFile beam_profile.txt\n'
exit_z = h2_z-5. if a.exit_scoring else None
if a.exit_scoring:
    OVERRIDES += f'/hodo/beamExitScoring true\n/hodo/beamExitZ {exit_z} mm\n/hodo/generationOnlyKill true\n'

verify()
out = a.output.resolve()
out.mkdir(parents=True, exist_ok=False)
for name in ('SiPM_channel_gain_vs_bias.dat', *(f'single_pe_template_group{i}.csv' for i in range(1, 5))):
    shutil.copy2(BASE/'data/runtime'/name, out/name)
for name in ('run16240_channel_noise.csv', 'run16240_thresholds.csv'):
    shutil.copy2(BASE/'data/run16240'/name, out/name)
if profile_src is not None:
    shutil.copy2(profile_src, out/'beam_profile.txt')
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
/control/echo BEAMTEST_JOB_COMPLETE
'''
(out/'run.mac').write_text(macro)
exe = a.binary.resolve()
record = dict(model='beamtest', seed=a.seed, target=a.target, status='RUNNING', root='result.root',
              particle=a.particle, energy_gev=a.energy_gev, sigma_x_mm=sx, sigma_y_mm=sy,
              beam_profile=a.beam_profile, beam_profile_source=str(profile_src) if profile_src else None,
              mean_x_mm=a.mean_x_mm, mean_y_mm=a.mean_y_mm, sigma_source=dict(table_row) if table_row else 'command line',
              layout_z_mm=dict(source=src_z, t1=t1_z, t2=t2_z, h1=h1_z, h2=h2_z), beam_source_z_mm=src_z,
              fibre_shift_mm=a.fibre_shift_mm, trigger_extend_mm=L, world_galactic=not a.world_air,
              exit_scoring=a.exit_scoring, exit_z_mm=exit_z,
              macro_sha256=hashlib.sha256(macro.encode()).hexdigest(), started=time.time(),
              binary=str(exe), binary_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
              inputs_sha256={f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                             for f in sorted(out.iterdir()) if f.suffix in ('.csv', '.dat', '.txt')})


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
    assert 'BEAMTEST_JOB_COMPLETE' in text
    for key in ('measured noise RMS channels loaded=128', 'mean+5RMS thresholds loaded=128',
                'Run16240 MID3,13,5,7', 'RUN16240_FIBRE_LENGTHS', 'BEAMTEST_BEAM', 'BEAMTEST_LAYOUT'):
        assert key in text, f'missing log line: {key}'
    if profile_src is not None:
        rows = sum(1 for l in profile_src.read_text().splitlines() if l and not l.startswith('#'))
        assert f'BEAMTEST_PROFILE file=beam_profile.txt rows={rows}' in text, 'beam profile not loaded'
    if a.exit_scoring:
        assert f'BEAMTEST_EXIT z_mm={exit_z:g}' in text, 'exit plane not configured'
    world = 'G4_AIR' if a.world_air else 'G4_Galactic'
    assert f'RUN16240_WORLD_MATERIAL {world}' in text, f'world material is not {world}'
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
