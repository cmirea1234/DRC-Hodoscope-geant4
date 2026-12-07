"""Validate a closed --exit-scoring beam-test job (kinematics only; no fibre-signal checks)."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import uproot
from uproot.source.file import MemmapSource

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('job', type=Path)
a = p.parse_args()
job = a.job.resolve()
state = json.loads((job/'STATUS.json').read_text())
assert state['status'] == 'PROCESS_COMPLETE_ROOT_VALIDATION_REQUIRED', 'Do not read active or failed ROOT'
assert state.get('exit_scoring'), 'not an exit-scoring job'
try:
    with uproot.open(job/'result.root', handler=MemmapSource) as root:
        e = root['events'].arrays(['event', 't1', 't2', 'accepted_t1t2_cumulative', 'primary_z_mm'], library='np')
        sel = (e['t1'] > 0) & (e['t2'] > 0)
        n = int(sel.sum())
        assert n == state['target'] and np.array_equal(e['event'], np.arange(len(sel)))
        assert np.array_equal(e['accepted_t1t2_cumulative'], np.cumsum(sel))
        assert np.allclose(e['primary_z_mm'], state['beam_source_z_mm'])
        x = root['beam_exit'].arrays(library='np')
        assert len(x['event']) > 0
        assert x['event'].min() >= 0 and x['event'].max() < len(sel)
        assert np.all(x['dir_z'] < 0) and np.all(x['ekin_mev'] >= 0) and np.all(np.isfinite(x['x_mm']))
        prim = x['track'] == 1
        assert np.all(x['parent'][prim] == 0) and len(np.unique(x['event'][prim])) == prim.sum(), 'primary crosses twice'
        result = dict(status='PASS', generated=len(sel), T1T2=n, exit_rows=len(x['event']),
                      primary_exits_triggered=int(np.isin(x['event'][prim], np.flatnonzero(sel)).sum()),
                      root_sha256=hashlib.sha256((job/'result.root').read_bytes()).hexdigest())
    (job/'VALIDATION.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
except BaseException as exc:
    (job/'VALIDATION.json').write_text(json.dumps(dict(status='FAIL', error=repr(exc)), indent=2)+'\n')
    raise
