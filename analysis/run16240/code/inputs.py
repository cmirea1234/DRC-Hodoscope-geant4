"""Input discovery shared by the Run 16240 analysis and its preflight checks."""
import json

from config import NEV, REPO, WAVE

RECORD_BYTES = 65536


def wave_files(mid):
    directory = WAVE / f'Run_16240_Wave_MID_{mid}'
    files = sorted(directory.glob('*.dat'))
    if not files:
        raise FileNotFoundError(f'No .dat files in {directory}. Set RUN16240_WAVE to its parent directory.')
    count = 0
    for path in files:
        records, remainder = divmod(path.stat().st_size, RECORD_BYTES)
        if remainder or not records:
            raise ValueError(f'{path}: expected complete {RECORD_BYTES}-byte Wave records')
        count += records
    if count != NEV:
        raise ValueError(f'{directory}: expected {NEV} events, found {count}')
    return files


def read_wave(mid):
    """Keep file order and verify the event alignment before combining planes."""
    import numpy as np

    files = wave_files(mid)
    raw = np.concatenate([np.fromfile(f, 'u1').reshape(-1, RECORD_BYTES) for f in files])
    ids = raw[:, 7:11].copy().view('<u4').ravel()
    if not np.all(raw[:, 18] == mid) or not np.array_equal(ids, np.arange(NEV)):
        raise ValueError(f'{files[0].parent}: expected MID {mid} with consecutive events 0..{NEV - 1}')
    return raw


def read_wave_event(mid, event):
    """Read just the record needed for the waveform figure."""
    import numpy as np

    if not 0 <= event < NEV:
        raise IndexError(f'Event {event} outside 0..{NEV - 1}')
    offset = event
    for path in wave_files(mid):
        n = path.stat().st_size // RECORD_BYTES
        if offset < n:
            raw = np.fromfile(path, 'u1', count=RECORD_BYTES, offset=offset * RECORD_BYTES)
            if len(raw) != RECORD_BYTES or raw[18] != mid or int.from_bytes(raw[7:11], 'little') != event:
                raise ValueError(f'{path}: invalid record for MID {mid}, event {event}')
            return raw
        offset -= n
    raise ValueError(f'Missing event {event} for MID {mid}')


def campaign_jobs(campaign, *, required=True):
    """Use only validated tasks, in a stable order for the seeded analyses."""
    directory = REPO / 'runs' / campaign
    jobs = []
    for validation in sorted(directory.glob('task_*/VALIDATION.json')):
        try:
            status = json.loads(validation.read_text())['status']
        except (ValueError, KeyError, TypeError) as exc:
            raise ValueError(f'Invalid validation record: {validation}') from exc
        if status != 'PASS':
            continue
        job = validation.parent
        if not (job / 'result.root').is_file():
            raise FileNotFoundError(f'{job}: PASS task is missing result.root')
        jobs.append(job)
    if required and not jobs:
        raise FileNotFoundError(
            f'No PASS tasks in {directory}. Check DRC_REPO and RUN16240_CAMPAIGNS '
            'or run the campaign and validate its ROOT output first.'
        )
    return jobs
