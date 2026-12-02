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
# 1 p.e. charge per plane (MID3, 13, 5, 7) in the 140-sample window, measured from isolated dark-count pulses
# (step 62, 2026-12-02). Replaces the inherited single value 1,628 (= PE_LEGACY x 0.92), never checked against Run 16240.
PE_PLANE = (2161.3, 2339.8, 2305.0, 2324.9)
PE_OLD = 1628.0
PE_LEGACY = 1770.0        # 1 p.e. in the legacy window (gain ~29 ADC/p.e. x single-p.e. template area)

# Simulation <-> data plane correspondence (used in simdata.MAP and step 16 'swapped'; nothing else).
# The Geant4 build labels planes H1X/H1Y/H2X/H2Y as MID3/13/5/7 - that label is PROVISIONAL and wrong.
# Data (step 14, H1-H2 position correlation; user-confirmed 2026-11-13) give the real assignment:
#     MID3 = H1Y, MID13 = H1X, MID5 = H2Y, MID7 = H2X,
# with the planes read as MID13 and MID7 mirrored about the plane centre. Applied at analysis level only:
#     data plane i (MID3, 13, 5, 7) <- simulated plane (1, 0, 3, 2), mirror (False, True, False, True).
# The Geant4 output is unchanged; its in-simulation noise/threshold (keyed by MID) are therefore on the wrong plane
# and are not used - the analysis reads only noiseless_adc and gain_adc_per_pe and adds real data noise/thresholds.
