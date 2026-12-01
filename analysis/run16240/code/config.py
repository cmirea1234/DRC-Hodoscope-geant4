"""Final analysis choices (agreed 2026-11-13). Every step imports these, so they live in one place."""
from pathlib import Path

import os as _os
BASE = Path(__file__).resolve().parents[1]                     # analysis/run16240
RESULTS = BASE / 'results'
CALIB = BASE / 'calibration'                                   # channel map, PMT-selected events, p.e. scale
# Server locations (KNU). Override with environment variables on another machine.
RUN = Path(_os.environ.get('RUN16240_DIR', '/u/user/chjoung/Run_16240'))            # raw data and legacy inputs
WAVE = Path(_os.environ.get('RUN16240_WAVE', str(RUN / 'data' / 'Run_16240_Wave')))  # raw DRS Wave files
REPO = Path(_os.environ.get('DRC_REPO', str(BASE.parents[1])))                       # this repository (runs/ = Geant4 output)
EVENT_CSV = CALIB / 'pmt_selected_events.csv'                  # PMT_selected flag (1,344 of 1,599 triggers)

MIDS = (3, 13, 5, 7)
NEV = 1599
NO_FIBRE = {5: (7, 15, 20), 7: (7, 15, 20)}     # H2 DAQ CH7/15/20 = sheet SiPM 8/16/21; H1 has no empty position

PED = (1, 151)            # pedestal = mean(raw[1:151])
SIG = (260, 400)          # integration window [260, 400): 140 samples (chosen in step 4, was [219, 500))
OFF = (700, 840)          # noise-only control window of the same length
LEGACY_SIG = (219, 500)   # previous definition, kept for comparison
TARGET_FAKE_PCT = 2.0     # threshold N chosen so the plane fake-hit rate (mean of 4 planes, PMT 1,344) = 2 %
PE_LEGACY = 1770.0        # 1 p.e. in the legacy window (gain ~29 ADC/p.e. x single-p.e. template area)

# Simulation <-> data plane correspondence (simulation has channel_order_confirmed = 0; MID3/13 X/Y marked provisional).
# 2026-11-13: (a) the N-1 asymmetry of H1 is reversed between data and simulation -> H1 X/Y swapped (confirmed by the
#     user): data MID3 = simulated H1Y, data MID13 = simulated H1X;
# (b) the channel-occupancy profiles then match only if the simulated planes read as data MID13 and MID7 (the data Y
#     planes) are mirrored about the plane centre. Both are applied at analysis level; the Geant4 output is unchanged.
import os as _os
SIM_SWAP_H1_XY = _os.environ.get('SIM_SWAP_H1_XY', '1') == '1'
SIM_MIRROR_Y = _os.environ.get('SIM_MIRROR_Y', '1') == '1'
SIM_PLANE_OF_DATA = (1, 0, 2, 3) if SIM_SWAP_H1_XY else (0, 1, 2, 3)   # data plane i (MID3,13,5,7) <- simulated plane
SIM_PLANE_NAMES = ('H1X', 'H1Y', 'H2X', 'H2Y')                         # simulated plane index 0..3


def sim_daq_of_local(cmap, mirror_y=SIM_MIRROR_Y):
    """d[i, local] = DAQ channel for data plane i (MID3, 13, 5, 7) of the local fibre k of simulated plane
    SIM_PLANE_OF_DATA[i]. Mirror about the plane centre for the data Y planes (MID13, MID7):
    round 2x16 staggered k -> 31-k (= Geant4 'descending'), square 29 fibres k -> 28-k."""
    import numpy as np
    d = np.array([cmap['round_daq_of_local']] * 2 + [cmap['square_daq_of_local']] * 2)
    if mirror_y:
        d[1] = [cmap['round_daq_of_local'][31 - k] for k in range(32)]
        d[3] = [cmap['square_daq_of_local'][28 - k] if k < 29 else cmap['square_daq_of_local'][k] for k in range(32)]
    return d
