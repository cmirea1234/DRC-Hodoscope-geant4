"""Check external inputs or run the Run 16240 paper analysis in dependency order."""
import argparse
import importlib.util
import subprocess
import sys

from config import BASE, F_SUMMARY, MIDS, REPO, RESULTS, SIM_CAMPAIGNS
from inputs import campaign_jobs, wave_files

CODE = BASE / 'code'
DATA_STEPS = (
    '15_dark_count_gain', '62_spe_charge', '12_per_channel_threshold', '14_channel_order',
)
PAPER_STEPS = (
    '17_light_yield_f', '16_sim_compare', '18_angle', '19_trigger_acceptance',
    '21_f_scan_and_normal_efficiency', '21b_paper_figure', '22_sim_track_geometry_figure',
    '23_paper_figures', '24_paper_figures_b', '26_trigger_quality_vs_hodoscope',
    '26b_nohit_by_ch1_group', '27_trigger_quality_figure', '39_paper_figures_planes',
)


def check_inputs(data_only):
    missing = [name for name in ('numpy', 'scipy', 'matplotlib', 'uproot')
               if importlib.util.find_spec(name) is None]
    if missing:
        raise ValueError(f"Missing {', '.join(missing)}. Install requirements-analysis.txt.")
    mids = MIDS if data_only else (*MIDS, 18)
    for mid in mids:
        files = wave_files(mid)
        print(f'MID{mid}: {len(files)} Wave file(s) in {files[0].parent}')
    if data_only:
        return
    for campaign in SIM_CAMPAIGNS:
        jobs = campaign_jobs(campaign)
        total = sum(p.is_dir() for p in (REPO / 'runs' / campaign).glob('task_*'))
        print(f'{campaign}: {len(jobs)}/{total} PASS, {total - len(jobs)} excluded')
        for name in ('run.log', 'run.mac'):
            if not (jobs[0] / name).is_file():
                raise FileNotFoundError(f'Step 22 needs {jobs[0] / name}')
    if F_SUMMARY != RESULTS / '17_light_yield_f/summary.json':
        for path in (F_SUMMARY, F_SUMMARY.with_name('f_scan.csv')):
            if not path.is_file():
                raise FileNotFoundError(f'Check RUN16240_F_SUMMARY: missing {path}')
        print(f'Using external fit for downstream figures: {F_SUMMARY}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='check paths and sizes without running analysis')
    parser.add_argument('--data-only', action='store_true', help='only steps 15, 62, 12 and 14, without simulation')
    args = parser.parse_args()
    try:
        check_inputs(args.data_only)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    if args.check:
        return
    print(f'Results: {RESULTS}', flush=True)
    for step in DATA_STEPS + (() if args.data_only else PAPER_STEPS):
        print(f'== {step}', flush=True)
        result = subprocess.run([sys.executable, str(CODE / (step + '.py'))])
        if result.returncode:
            sys.exit(f'Analysis stopped at {step} (exit {result.returncode}).')
    print('RUN16240_ANALYSIS_PASS')


if __name__ == '__main__':
    main()
