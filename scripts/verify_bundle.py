"""Check payload hashes and the intended effective configuration of the original model."""
import hashlib
import json
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]

def verify():
    if not __debug__:
        raise RuntimeError('Run without -O or PYTHONOPTIMIZE to enable model validation')
    entries=json.loads((BASE/'PAYLOAD_SHA256.json').read_text())
    for relative,expected in entries.items():
        p=BASE/relative
        assert p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==expected, relative
    for model in ['original']:
        text=(BASE/'macros'/f'{model}.mac').read_text()
        assert '/home/' not in text and '/control/execute' not in text
        commands={s.split()[0]:' '.join(s.split()[1:]) for s in text.splitlines() if s.startswith('/')}
        for key,value in {'useBuilding':'false','h2SquareFibreCount':'29',
                          'cosmicPositionModel':'target_backproject','cosmicAngularDistribution':'modified_gaisser_joint',
                          'cosmicMinEnergy':'0.2 GeV','cosmicMaxEnergy':'1000 GeV',
                          'cosmicTargetHalfX':'16 mm','cosmicTargetHalfY':'16 mm',
                          'maxZenith':'45 deg','scintillationYieldScale':'1',
                          'useWaveformDigitization':'true','useMeasuredNoise':'true',
                          'recordPhotonNtuple':'false','recordChannelNtuple':'true'}.items():
            assert commands['/hodo/'+key]==value,(model,key)
        assert commands['/hodo/roundSweepRepresentation']=='native_balanced_union'
    print('BUNDLE_INTEGRITY_PASS',len(entries),'files')

if __name__=='__main__':verify()
