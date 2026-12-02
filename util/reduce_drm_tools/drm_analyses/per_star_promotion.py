r'''per_star_promotion: Compute per-star summaries relating to promotions.'''

import numpy as np

from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec
from ..PlanetBins import RpLBins


class PerStarPromotionAnalysis(Analysis):
    r'''Compute per-star summaries relating to promotions.

    Note: All of these summaries are itemized by star.
    '''
    name = 'per_star_promotion'
    tables = [
        TableSpec('star-target', Flavor.BINNED, bin_columns=B.star_columns),
        ]

    def analyze(self, ctx):
        # for is_earthlike()
        binner = RpLBins()
        # Accumulate counts into these variables - all indexed by star number
        n_star = ctx.Nstar
        # count promoted stars
        promo_allplan = np.zeros(n_star)
        promo_hzone   = np.zeros(n_star)
        promo_earth   = np.zeros(n_star)

        # may not always be in the SPC dict
        promoted_stars = ctx.spc.get('promoted_stars', [])
        for sind in promoted_stars:
            # planets for star #sind
            plan_inds = np.where(ctx.spc['plan2star'] == sind)[0]
            hzones = binner.is_hab_zone (ctx.spc, plan_inds, sind)
            earths = binner.is_earthlike(ctx.spc, plan_inds, sind)
            promo_allplan[sind] = 1.0
            promo_hzone[sind]   = 1.0 * np.any(hzones)
            promo_earth[sind]   = 1.0 * np.any(earths)

        # return a dict of results for this DRM
        # Note: enforce consistency with naming conventions from here forward
        rv = {
            'h_star_promo_allplan':  promo_allplan,
            'h_star_promo_hzone':    promo_hzone,
            'h_star_promo_earth':    promo_earth,
            }
        return rv
