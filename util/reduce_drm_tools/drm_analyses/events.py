r'''events: Extract certain event information (slew, char, and det integration times) from DRM.'''

import warnings
import numpy as np

from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec, QUANTILE_STATS
from ..drm_format import is_det, det_entry, is_char, char_entries, get_char_time
from ..utils import strip_units


class EventAnalysis(Analysis):
    r'''Extract certain event information (slew, char, and det integration times) from DRM.

    Usage is binned by event duration.  This is distinct from resource_analysis(), which 
    bins according to mission elapsed time.
    The processing here is (presently) simple, and could have been folded in to another 
    loop over DRM events, but we preferred to factor this out for modularity.

    Algorithm:
    For each event class, keep a list of the duration of each event of that
    type across the DRM.  After scanning the full DRM, make a histogram of
    the durations.  This histogram will be averaged across the ensemble.
    '''
    name = 'events'
    tables = [
        TableSpec('events', Flavor.BINNED, stats=QUANTILE_STATS, bin_columns=B.duration_columns),
        ]

    def analyze(self, ctx):
        # keep track of all event durations as a list
        event_det_duration = []
        event_char_duration = []
        event_slew_duration = []
        for obs in ctx.drm:
            # Process a detection
            if is_det(obs):
                obs_det = det_entry(obs)
                det_time = strip_units(obs_det['det_time'])
                event_det_duration.append(det_time)
            # Process a characterization
            if is_char(obs):
                char_info_1 = char_entries(obs)[0]
                char_time = strip_units(get_char_time(obs)) # in days
                slew_time = strip_units(char_info_1.get('slew_time', 0.0)) # may not exist
                # skip "time = 0" chars: they are an artifact
                if char_time == 0: continue
                event_char_duration.append(char_time)
                event_slew_duration.append(slew_time)

        # bin the durations ("h_" is mnemonic for histogrammed)
        # We make densities out of these -- normalized so they integrate to unity.
        # The densities will be more useful than raw counts.  We have added, at the right endpoint,
        # a catch-all bin to contain very large durations so the true density will integrate to one.  
        # Then, for export, we chop off that last bin value (the trailing [:-1] below).
        # Empty lists (e.g., no slews) will throw a RuntimeWarning due to /0, which we suppress.
        # These lists will come through as all-NaN, and be eliminated from cross-ensemble
        # averages, which are computed with np.nanmean()
        durations = dict(det=event_det_duration, char=event_char_duration, slew=event_slew_duration)
        # event kinds histogrammed at each resolution
        kinds_by_res = (('b0', ('char', 'slew')),
                        ('b1', ('det', 'char', 'slew')),
                        ('b2', ('det', 'char', 'slew')))
        rv = {}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            for res, kinds in kinds_by_res:
                edges = getattr(ctx.bins, 'duration_' + res)
                for kind in kinds:
                    rv[f'h_event_{kind}_{res}_duration'] = np.histogram(
                        durations[kind], edges, density=True)[0][:-1]
        return rv
