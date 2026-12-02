r'''visit_time: Extracts visits-vs-time information from a DRM structure, for a SINGLE Exosims run.'''

import numpy as np

from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec
from ..drm_format import is_det, is_char
from ..utils import strip_units


class VisitTimeAnalysis(Analysis):
    r'''Extracts visits-vs-time information from a DRM structure, for a SINGLE Exosims run.

    Method handles mission-time-related detection/characterization information,
    counting by stars (visits) not counting by planets (yield).'''
    name = 'visit_time'
    tables = [
        TableSpec('visit-time', Flavor.BINNED, bin_columns=B.mission_time_columns),
        ]

    def analyze(self, ctx):
        # visit accumulator - a dictionary of lists of arrival-times
        names = [f'{typ}_{status}'
                     for typ in ('det', 'char')
                     for status in ('visit', 'revi', 'uniq')]
        vac = {key: [] for key in names}

        # allow us to track revisits
        stars_visited_det  = set()
        stars_visited_char = set()

        for obs_num, obs in enumerate(ctx.drm):
            sind = obs['star_ind']
            plan_inds = np.array(obs['plan_inds'])
            arrival_time = strip_units(obs['arrival_time']) # [day]
            # Process a detection:
            #   condition: 'det_time' for starshade DRMs, 'det_info' for coronagraph-only
            if is_det(obs):
                # record cumulative, unique, and revisits
                vac['det_visit'].append(arrival_time)
                if sind in stars_visited_det:
                    vac['det_revi'].append(arrival_time)
                else:
                    vac['det_uniq'].append(arrival_time)
                    stars_visited_det.add(sind)
            # Process a characterization
            if is_char(obs):
                # record cumulative, unique, and revisits
                vac['char_visit'].append(arrival_time)
                if sind in stars_visited_char:
                    vac['char_revi'].append(arrival_time)
                else:
                    vac['char_uniq'].append(arrival_time)
                    stars_visited_char.add(sind)

        # accumulate the returned value (rv) by binning the visit-times
        # ("h_" is mnemonic for histogrammed)
        rv = {}
        for n in names:
            rv['h_visit_' + n] = np.histogram(vac[n], ctx.bins.mission_time)[0]
        # return the pooled result
        return rv
