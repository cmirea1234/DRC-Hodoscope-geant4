"""Fast, offline checks for a checkout without DRS data or a Geant4 installation."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import uproot

ROOT = Path(__file__).resolve().parents[1]
CODE = ROOT / 'analysis/run16240/code'
sys.path.insert(0, str(CODE))

import config
import figure_options
import inputs
import run_analysis
import simdata


def rows(name):
    with (config.CALIB / name).open(newline='') as table:
        return list(csv.DictReader(table))


class CheckoutTests(unittest.TestCase):
    def test_analysis_steps(self):
        for name in run_analysis.DATA_STEPS + run_analysis.PAPER_STEPS:
            self.assertTrue((CODE / (name + '.py')).is_file(), name)
        for directory in (ROOT / 'scripts', CODE):
            for path in directory.glob('*.py'):
                compile(path.read_bytes(), str(path), 'exec')

    def test_bundled_selections(self):
        pmt = rows('pmt_selected_events.csv')
        trigger = rows('trigger_events.csv')
        for table in (pmt, trigger):
            self.assertEqual([int(r['event']) for r in table], list(range(config.NEV)))
        flags = [int(r['PMT_selected']) for r in pmt]
        self.assertEqual(flags, [int(r['trigger_selected']) for r in trigger])
        self.assertEqual(sum(flags), 1344)
        for name in ('thresholds_mu6.65sigma.csv', 'channel_thresholds_submitted_p0.05.csv'):
            self.assertCountEqual([(int(r['mid']), int(r['channel'])) for r in rows(name)],
                                  [(m, ch) for m in config.MIDS for ch in range(32)])

    def test_generated_map_matches_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'source'
            subprocess.run([sys.executable, str(ROOT / 'scripts/build_run16240_source.py'),
                            '--output', str(path)], check=True)
            self.assertEqual(json.loads((path / 'RUN16240_CHANNEL_MAP.json').read_text()), simdata.CMAP)
        self.assertEqual(simdata.MAP['sim_plane'], (1, 0, 3, 2))
        self.assertEqual(simdata.MAP['mirror'], (False, True, False, True))
        for plane in range(4):
            direct = simdata.daq_of_local(plane, False)
            self.assertCountEqual(direct, range(32))
            n = 32 if plane < 2 else 29
            self.assertEqual(simdata.daq_of_local(plane, True), direct[:n][::-1] + direct[n:])
        self.assertEqual(direct[29:], [7, 15, 20])

    def test_wave_checks(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(inputs, 'WAVE', Path(tmp)), \
                patch.object(inputs, 'NEV', 2):
            directory = Path(tmp) / 'Run_16240_Wave_MID_3'
            directory.mkdir()
            with self.assertRaisesRegex(FileNotFoundError, 'RUN16240_WAVE'):
                inputs.read_wave(3)
            path = directory / 'example.dat'
            path.write_bytes(b'short')
            with self.assertRaisesRegex(ValueError, '65536'):
                inputs.read_wave(3)
            raw = np.zeros((2, inputs.RECORD_BYTES), dtype='u1')
            raw[:, 18] = 3
            raw.tofile(path)
            with self.assertRaisesRegex(ValueError, 'consecutive'):
                inputs.read_wave(3)
            raw[1, 7] = 1
            raw.tofile(path)
            np.testing.assert_array_equal(inputs.read_wave(3), raw)
            np.testing.assert_array_equal(inputs.read_wave_event(3, 1), raw[1])

    def test_paper_figures(self):
        folder, summary, formats, names = figure_options.figure_options('23_paper_figures', [])
        self.assertEqual((folder.name, summary, formats, names[13]),
                         ('23_paper_figures', 'summary.json', ('pdf', 'png'), 'MID13'))
        for step in ('23_paper_figures', '24_paper_figures_b'):
            folder, summary, formats, names = figure_options.figure_options(step, ['--plane-labels'])
            self.assertEqual((folder.name, summary, formats, names[13]),
                             ('39_paper_figures_planes', f'summary_from{step[:2]}.json', ('pdf',), 'H1 Y'))
        hit, used = np.zeros(32, bool), np.ones(32, bool)
        hit[17] = True
        self.assertEqual(figure_options.nearest_quiet_channel(13, 17, hit, used), 18)
        used[18] = False
        self.assertEqual(figure_options.nearest_quiet_channel(13, 17, hit, used), 16)

    def test_campaign_validation_and_mapping(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(inputs, 'REPO', Path(tmp)), \
                patch.object(simdata, 'CAMPAIGNS', ['test']):
            task = Path(tmp) / 'runs/test/task_1'
            task.mkdir(parents=True)
            record = task / 'VALIDATION.json'
            record.write_text('{"status":"FAIL"}')
            self.assertEqual(inputs.campaign_jobs('test', required=False), [])
            with self.assertRaisesRegex(FileNotFoundError, 'PASS'):
                inputs.campaign_jobs('test')
            record.write_text('{"status":"PASS"}')
            with self.assertRaisesRegex(FileNotFoundError, 'result.root'):
                inputs.campaign_jobs('test')
            with uproot.recreate(task / 'result.root') as root:
                events = dict(event=np.arange(2), t1=np.array([0, 1]), t2=np.ones(2),
                              fixture=np.array([12, 34]))
                index = np.arange(128)[::-1].copy()
                channels = dict(event=np.ones(128), plane=index // 32, local_channel=index % 32,
                                noiseless_adc=index.astype(float), gain_adc_per_pe=np.ones(128))
                for name, arrays in [('events', events), ('channels', channels)]:
                    root.mktree(name, {key: values.dtype for key, values in arrays.items()})
                    root[name].extend(arrays)
            peaks, gain, events = simdata.load_sim(['fixture'])
            self.assertEqual(peaks.shape, (1, 4, 32))
            self.assertEqual(events['fixture'].tolist(), [34])
            np.testing.assert_array_equal(gain, np.ones((4, 32)))
            for i, plane in enumerate((1, 0, 3, 2)):
                daq = simdata.daq_of_local(plane, i in (1, 3))
                np.testing.assert_array_equal(peaks[0, i, daq], 32 * plane + np.arange(32))
            with patch.object(simdata, 'CAMPAIGNS', ['test', 'missing']):
                with self.assertRaisesRegex(FileNotFoundError, 'missing'):
                    simdata.load_sim()


if __name__ == '__main__':
    unittest.main()
