r'''revisits: Compute revisit-count summary statistics (for one DRM).'''

import numpy as np

from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec, QUANTILE_STATS
from ..PlanetBins import RpLBins
from ..drm_format import is_det


class RevisitAnalysis(Analysis):
    r'''Compute revisit-count summary statistics (for one DRM).

    Returns the number of stars with the number of total visits falling into
    each visit-count bin (all stars, and stars with an Earth).  The bins are
    bins.visit_count; the table's bin column, h_visit_bins, gives their lower
    boundaries.'''
    name = 'revisits'
    tables = [
        TableSpec('visits', Flavor.BINNED, stats=QUANTILE_STATS, bin_columns=B.visit_count_columns),
        ]

    def analyze(self, ctx):
        # bin-boundaries -- includes upper boundary, the maximum number of
        # visits to histogram (25), so visit_bins[-1] == N_visit_max
        visit_bins = ctx.bins.visit_count
        # for later, to determine if earthlike planet or not
        binner = RpLBins()
        # accumulate star indexes
        stars_visited_all   = []
        stars_visited_earth = []
        for obs in ctx.drm:
            # if it's a starshade DRM, and not a detection observation, then skip.
            if not is_det(obs):
                continue 
            # record all stars-visited
            stars_visited_all.append(obs['star_ind'])
            # filter down to stars-with-any-earthlike
            if np.any(binner.is_earthlike(ctx.spc, np.array(obs['plan_inds']), obs['star_ind'])):
                stars_visited_earth.append(obs['star_ind'])
        # visit count, indexed by star (star index starts at 0)
        #  (replaced former np.int->np.int32 to silence warnings from np v1.19)
        visit_by_star_all   = np.bincount(np.array(stars_visited_all,   dtype=np.int32), minlength=ctx.Nstar)
        visit_by_star_earth = np.bincount(np.array(stars_visited_earth, dtype=np.int32), minlength=ctx.Nstar)
        # stars visited zero times, once, twice, etc., index from 0 to N_visit_max
        h_visit_all   = np.histogram(visit_by_star_all,   visit_bins)[0]
        h_visit_earth = np.histogram(visit_by_star_earth, visit_bins)[0]
        # adjust the final count to add in everything (strictly) above the top endpoint
        #  note, the top endpoint itself is already included in h_visit[-1]
        h_visit_all  [-1] += len(visit_by_star_all  [visit_by_star_all   > visit_bins[-1]])
        h_visit_earth[-1] += len(visit_by_star_earth[visit_by_star_earth > visit_bins[-1]])
        # return a dict of results
        rv = {
            'h_visit_all':   h_visit_all,
            'h_visit_earth': h_visit_earth,
            }
        return rv
