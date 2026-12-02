r'''event_counts: Extract event counts (#slew, #char, and #det) from DRM.'''

from collections import Counter

import numpy as np

from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec
from ..drm_format import is_det, is_char, char_entries, get_char_time
from ..utils import strip_units


class EventCountAnalysis(Analysis):
    r'''Extract event counts (#slew, #char, and #det) from DRM.

    The return value starts out as just a count (integer), and is then
    converted into a one-bin-on histogram, suitable for averaging
    across the ensemble.

    Algorithm:
    For each event class, keep a count of each event of that
    type across the DRM.  That count is then made into a one-bin-on
    histogram in the last lines.
    '''
    name = 'event_counts'
    tables = [
        TableSpec('event-counts', Flavor.BINNED, bin_columns=B.event_count_columns),
        ]

    def analyze(self, ctx):
        all_fields = ['det', 'char', 'slew', 'detp', 'det_rvplan', 'char_rvplan']
        # may not always be in the SPC dict
        promoted_stars = ctx.spc.get('promoted_stars', [])
        rv_plans = np.array(ctx.spc.get('known_earths', [])) # planet indexes
        # keep track of all event counts as a list
        events = Counter()
        for obs in ctx.drm:
            # Process a detection
            if is_det(obs):
                events['det'] += 1
                if obs['star_ind'] in promoted_stars:
                    events['detp'] += 1
                # we don't care if more than 1 planet, or success/fail
                p_detected = np.array(obs['plan_inds'])
                if len(np.intersect1d(rv_plans, p_detected)) > 0:
                    events['det_rvplan'] += 1
            # Process a characterization
            if is_char(obs):
                p_detected = np.array(obs['plan_inds'])
                char_info_1 = char_entries(obs)[0]
                char_time = strip_units(get_char_time(obs))
                slew_time = strip_units(char_info_1.get('slew_time', 0.0)) # may not exist
                # skip "time = 0" chars: they are an artifact
                if char_time > 0:
                    events['char'] += 1
                    if len(np.intersect1d(rv_plans, p_detected)) > 0:
                        events['char_rvplan'] += 1
                # if slew_time was not there, it will have been set to 0 above
                if slew_time > 0:
                    events['slew'] += 1
        # make a dict of 0/1 histograms, which is convenient to average over DRMs later
        rv = {}
        for event_name in all_fields:
            field = 'h_event_count_%s' % event_name
            rv[field] = np.zeros(ctx.bins.event_count_nbins)
            rv[field][min(events[event_name], ctx.bins.event_count_nbins-1)] = 1.0
        # return value = above dict
        return rv
