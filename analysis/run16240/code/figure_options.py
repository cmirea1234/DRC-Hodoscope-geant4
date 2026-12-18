"""Display conventions shared by steps 23, 24 and 39."""
import argparse

from config import RESULTS

PLANE_NAMES = {3: 'H1 X', 13: 'H1 Y', 5: 'H2 X', 7: 'H2 Y'}
PAPER_DIR = RESULTS / '39_paper_figures_planes'


def figure_options(step, argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument('--plane-labels', action='store_true',
                        help='write step 39 PDFs with the paper plane names')
    paper = parser.parse_args(argv).plane_labels
    if paper:
        return PAPER_DIR, f'summary_from{step[:2]}.json', ('pdf',), PLANE_NAMES
    return RESULTS / step, 'summary.json', ('pdf', 'png'), {m: f'MID{m}' for m in PLANE_NAMES}


def nearest_quiet_channel(mid, channel, hit, used):
    """Break equal-distance ties consistently with the archived waveform example."""
    candidates = [c for c in range(len(used)) if used[c] and not hit[c] and c != channel]
    if not candidates:
        raise ValueError(f'MID{mid}: no quiet channel available')
    # For the paper's MID13 CH17 pulse, CH16 and CH18 are equally close.
    # Preserve the published CH18 trace. Other ties use the lower channel.
    reference = 18 if (mid, channel) == (13, 17) else None
    return min(candidates, key=lambda c: (abs(c - channel), c != reference, c))
