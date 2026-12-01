r'''per_star_yield: Compute yield, tInt, etc., binned by target star (for one DRM).'''

import numpy as np

from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec
from ..PlanetBins import RpLBins
from ..drm_format import is_det, det_entry, is_char, char_entries, get_char_time
from ..utils import strip_units


class PerStarYieldAnalysis(Analysis):
    r'''Compute yield, tInt, etc., binned by target star (for one DRM).

    We currently account for detections (all), detections (Earth), 
    total integration time (detection, characterization),
    time-of-first observation (det/char), and a few other similar
    per-star summaries.
    Note: All of these summaries are itemized by star, not binned
    by radius and luminosity.
    '''
    name = 'per_star_yield'
    tables = [
        TableSpec('star-target', Flavor.BINNED, bin_columns=B.star_columns),
        ]

    def analyze(self, ctx):
        # needed for is_earthlike()
        binner = RpLBins()
        # Accumulate counts into these variables - all indexed by star number
        # All are accumulators of various sorts - some work by addition and others by
        # maximum/minimum.
        # Implementation notes:
        # (1) Yield counts encompass the categories of:
        #   {det,char} X {plan,earth} X {cume,uniq}
        # (2) Yields are stored as vectors-of-vectors (VoV), and represent
        # *per-planet* yield counts for that star.  The VoV is a numpy 1xNstar
        # vector of numpy "Objects", each of which is a per-planet yield count.
        # (3) When a new set of detections is made at a star, we can do something like:
        #     yield[sind] += obs['det_status'], or
        #     yield[sind] = np.maximum(yield[sind], obs['det_status']),
        # and the per-planet detection counts will be updated.  By starting counts
        # at (scalar) zero, we don't have to special-case the first visit.
        # [A] detection = "det"
        n_star = ctx.Nstar
        dtime_ctr = np.zeros(n_star)
        tried_det_obs_time = np.nan + np.zeros(n_star) # time of first observation, or nan
        tried_det_ctr = np.zeros(n_star)
        det_comp = np.nan + np.zeros(n_star) # completeness, or nan
        # [A1] accumulators, across the DRM - for both cume and uniq
        yield_det_plan_ctr  = np.zeros(n_star, 'O') # VoV
        yield_det_earth_ctr = np.zeros(n_star, 'O') # VoV
        # [A2] Found after the DRM scan
        yield_det_plan_cume  = np.zeros(n_star)
        yield_det_plan_uniq  = np.zeros(n_star)
        yield_det_earth_cume = np.zeros(n_star)
        yield_det_earth_uniq = np.zeros(n_star)
        # [B] characterization = "char"
        ctime_ctr = np.zeros(n_star)
        tried_char_obs_time = np.nan + np.zeros(n_star) # time of first observation, or nan
        tried_char_ctr = np.zeros(n_star)
        char_comp = np.nan + np.zeros(n_star) # completeness, or nan
        # [B1] accumulators, across the DRM - for both cume and uniq
        yield_char_plan_ctr  = np.zeros(n_star, 'O') # VoV
        yield_char_earth_ctr = np.zeros(n_star, 'O') # VoV
        # [B2] Found after the DRM scan
        yield_char_plan_cume  = np.zeros(n_star)
        yield_char_plan_uniq  = np.zeros(n_star)
        yield_char_earth_cume = np.zeros(n_star)
        yield_char_earth_uniq = np.zeros(n_star)

        for obs in ctx.drm:
            sind = obs['star_ind']
            earths = binner.is_earthlike(ctx.spc, np.array(obs['plan_inds']), sind) # vector
            # catch detections in this clause
            if is_det(obs):
                obs_det = det_entry(obs)
                # attempts-to-detect
                tried_det_ctr[sind] += 1
                # plug in this completeness (it may over-write an earlier one)
                if 'det_comp' in obs:
                    det_comp[sind] = obs['det_comp'] # no planets -> no comp
                # time of first detection attempt
                if tried_det_ctr[sind] == 1:
                    tried_det_obs_time[sind] = strip_units(obs['arrival_time'])
                # accumulate integration time, whether successful or not
                dtime_ctr[sind] += obs_det['det_time'].value
                # add 1 to the corresponding per-star planet count if detected
                yield_det_plan_ctr[sind] += (np.array(obs_det['det_status']) > 0)
                yield_det_earth_ctr[sind] += np.logical_and(earths, np.array(obs_det['det_status']) > 0)
            # catch characterizations in this clause
            if is_char(obs):
                # make "char_info" or a proxy of it ["char_info" is used in newer DRMs]
                #  char_info = [dict(char_time = X, char_status = Y) ...]
                char_info = char_entries(obs)
                # attempts-to-char
                tried_char_ctr[sind] += 1
                # plug in this completeness (it may over-write an earlier one)
                if 'char_comp' in obs:
                    char_comp[sind] = obs['char_comp'] # no planets -> no comp
                # time of first characterization attempt
                if tried_char_ctr[sind] == 1:
                    tried_char_obs_time[sind] = strip_units(obs['arrival_time'])
                # get just the first char in the list - don't double-count red + blue
                # TODO 6/2019: may need generalization to handle both coro-only + red/blue starshade cases?
                ## Formerly:
                ## ctime_ctr[sind] += strip_units(char_info[0]['char_time'])
                ctime_ctr[sind] += strip_units(get_char_time(obs))
                # find cumulative yield across multiple bands (for each planet)
                this_char_yield = np.zeros(1, 'bool') # i.e., false - loop will expand to vector
                for char in char_info:
                    char_status = np.array(char['char_status'])
                    # full-char (+1) or partial-char (-1) both count as a char
                    # multiple chars around one star are tracked separately
                    # accumulate here by "or"-ing all bands together
                    this_char_yield  = np.logical_or(this_char_yield, char_status != 0)
                # add the yield-vector (a 0/1 for each planet) to the per-star count vector
                yield_char_plan_ctr [sind] += this_char_yield
                yield_char_earth_ctr[sind] += np.logical_and(this_char_yield, earths)


        # summarize detections and characterizations, over whole DRM
        for sind in range(n_star):
            # sum *all* dets/chars of each planet around sind: [0, 1, 5, 2] -> 8
            yield_det_plan_cume [sind]  = np.sum(yield_det_plan_ctr[sind])
            yield_det_earth_cume[sind]  = np.sum(yield_det_earth_ctr[sind])
            yield_char_plan_cume [sind] = np.sum(yield_char_plan_ctr[sind])
            yield_char_earth_cume[sind] = np.sum(yield_char_earth_ctr[sind])
            # +1 for each planet around sind that has >0 dets/chars: [0, 1, 5, 2] -> 3
            yield_det_plan_uniq [sind]  = np.sum(yield_det_plan_ctr[sind]   > 0)
            yield_det_earth_uniq[sind]  = np.sum(yield_det_earth_ctr[sind]  > 0)
            yield_char_plan_uniq [sind] = np.sum(yield_char_plan_ctr[sind]  > 0)
            yield_char_earth_uniq[sind] = np.sum(yield_char_earth_ctr[sind] > 0)

        # count of #planets/star
        plan_per_star = 1.0*np.bincount(ctx.spc['plan2star'], minlength=n_star)
        earth_per_star = np.zeros(n_star)
        for sind in range(n_star):
            # all planets around star #sind
            plan_inds = np.where(ctx.spc['plan2star'] == sind)[0]
            # number of earthlike ones
            earth_per_star[sind] = np.sum(binner.is_earthlike(ctx.spc, plan_inds, sind))

        # "value" = (total yield) / (total time)
        # "frac" = (unique yield) / (# planets)
        # Suppress warnings on 0/0's here - NaN results are OK
        # In particular, NaNs in this DRM will be excluded from the overall average "value"
        # when we take the mean-across-DRMs later
        with np.errstate(divide='ignore', invalid='ignore'):
            det_plan_value   = yield_det_plan_cume   / dtime_ctr
            det_earth_value  = yield_det_earth_cume  / dtime_ctr
            char_plan_value  = yield_char_plan_cume  / ctime_ctr
            char_earth_value = yield_char_earth_cume / ctime_ctr
            det_plan_frac    = yield_det_plan_uniq   / plan_per_star
            det_earth_frac   = yield_det_earth_uniq  / earth_per_star
            char_plan_frac   = yield_char_plan_uniq  / plan_per_star
            char_earth_frac  = yield_char_earth_uniq / earth_per_star
            # turmon 2024/07: the average integration time, or NaN
            # (of course, != cumulative time on the target star)
            dtime_avg = dtime_ctr / tried_det_ctr
            ctime_avg = ctime_ctr / tried_char_ctr
        
        # return a dict of results for this DRM
        # Note: names from here forward do not change
        rv = {
            # det
            'h_star_det_visit':        tried_det_ctr,
            'h_star_det_tobs1':        tried_det_obs_time,
            'h_star_det_tInt':         dtime_ctr,
            'h_star_det_tIntAvg':      dtime_avg,
            'h_star_det_comp':         det_comp,
            'h_star_det_plan_cume':    yield_det_plan_cume,
            'h_star_det_plan_uniq':    yield_det_plan_uniq,
            'h_star_det_plan_value':   det_plan_value,
            'h_star_det_plan_frac':    det_plan_frac,
            'h_star_det_earth_cume':   yield_det_earth_cume,
            'h_star_det_earth_uniq':   yield_det_earth_uniq,
            'h_star_det_earth_value':  det_earth_value,
            'h_star_det_earth_frac':   det_earth_frac,
            # char
            'h_star_char_visit':       tried_char_ctr,
            'h_star_char_tobs1':       tried_char_obs_time,
            'h_star_char_tInt':        ctime_ctr,
            'h_star_char_tIntAvg':     ctime_avg,
            'h_star_char_comp':        char_comp,
            'h_star_char_plan_cume':   yield_char_plan_cume,
            'h_star_char_plan_uniq':   yield_char_plan_uniq,
            'h_star_char_plan_value':  char_plan_value,
            'h_star_char_plan_frac':   char_plan_frac,
            'h_star_char_earth_cume':  yield_char_earth_cume,
            'h_star_char_earth_uniq':  yield_char_earth_uniq,
            'h_star_char_earth_value': char_earth_value,
            'h_star_char_earth_frac':  char_earth_frac,
            # other
            'h_star_plan_per_star':    plan_per_star,
            'h_star_earth_per_star':   earth_per_star,
            }
        return rv
