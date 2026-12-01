r'''yield_time: Extracts yield-vs-time information from a DRM structure, for a SINGLE Exosims run.'''

import numpy as np

from .yield_accumulator import YieldAccumulator
from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec
from ..PlanetBins import RpLBins
from ..drm_format import CHAR_BANDS, is_det, det_entry, is_char, char_entries, char_within_band
from ..utils import strip_units


class YieldTimeAnalysis(Analysis):
    r'''Extracts yield-vs-time information from a DRM structure, for a SINGLE Exosims run.

    Uses the associated star-planet config ("spc") to identify exo-Earths.
    This method handles only mission-time-related detection/characterization information, 
    while yield_analysis() handles non-time information.'''
    name = 'yield_time'
    tables = [
        TableSpec('yield-time', Flavor.BINNED, keys=['h_time_*'], bin_columns=B.mission_time_columns),
        TableSpec('target-depletion', Flavor.SCALAR, keys=['tdep_*']),
        ]

    def analyze(self, ctx):
        binner = RpLBins()

        # yield accumulator - a dictionary of (mostly) lists, and counters and sets, one for each band
        yac = YieldAccumulator()
        yac_bands_seen = set()

        # these are defined as sets, but they could have been Nplanet-length vectors
        set_dets_uniq = set()
        set_chars_uniq = set()

        for obs_num, obs in enumerate(ctx.drm):
            plan_inds = np.array(obs['plan_inds'])
            arrival_time = strip_units(obs['arrival_time']) # [day]
            # Process a detection:
            #   condition: 'det_time' for starshade DRMs, 'det_info' for coronagraph-only
            if is_det(obs):
                obs_det = det_entry(obs)
                det_status = obs_det['det_status']
                detections = np.where(np.array(det_status) == 1)[0]
                detected = plan_inds[detections]
                # new planet IDs at this obs.
                dets_new = set(detected).difference(set_dets_uniq)
                set_dets_uniq.update(set(detected)) # accumulate all known planet IDs
                # record cumulative, unique, and revisit detections, for all-planets and Earths
                for plan_id in detected:
                    is_earth = binner.is_earthlike(ctx.spc, plan_id, obs['star_ind'])
                    yac['time_det_allplan_cume'].append(arrival_time)
                    if is_earth:
                        yac['time_det_earth_cume'].append(arrival_time)
                    if plan_id in dets_new:
                        # add in this unique detection
                        yac['time_det_allplan_uniq'].append(arrival_time)
                        if is_earth:
                            yac['time_det_earth_uniq'].append(arrival_time)
                    else:
                        yac['time_det_allplan_revi'].append(arrival_time)
                        if is_earth:
                            yac['time_det_earth_revi'].append(arrival_time)

            # Process a characterization
            if is_char(obs):
                # make "char_info" or a proxy of it ["char_info" is used in newer DRMs]
                #  char_info = [dict(char_time = X, char_status = Y) ...]
                char_info = char_entries(obs)
                # accumulate across multiple bands (e.g., red + blue)
                for char in char_info:
                    char_status = char['char_status']
                    charizations_full = np.where(np.array(char_status) ==  1)[0]
                    charizations_part = np.where(np.array(char_status) == -1)[0]
                    charized_full = plan_inds[charizations_full]
                    charized_part = plan_inds[charizations_part]
                    # for this plot, part = strict_partial UNION full
                    charized_part = np.append(charized_part, charized_full)
                    # per-band quantities: set_chars_uniq_{band}
                    # time_char_{full,part}_{allplan,earth}_{cume,uniq,revi}_{band}
                    for band in CHAR_BANDS:
                        if not char_within_band(char, band): continue
                        yac_bands_seen.add(band)
                        _band = '_' + band # for ease of naming
                        # new full chars *in this band*
                        chars_new_full = set(charized_full).difference(yac['set_chars_full_uniq'+_band])
                        for plan_id in charized_full:
                            is_earth = binner.is_earthlike(ctx.spc, plan_id, obs['star_ind'])
                            yac['time_char_full_allplan_cume'+_band].append(arrival_time)
                            if is_earth:
                                yac['time_char_full_earth_cume'+_band].append(arrival_time)
                            if plan_id in chars_new_full:
                                yac['time_char_full_allplan_uniq'+_band].append(arrival_time)
                                if is_earth:
                                    yac['time_char_full_earth_uniq'+_band].append(arrival_time)
                            else:
                                yac['time_char_full_allplan_revi'+_band].append(arrival_time)
                                if is_earth:
                                    yac['time_char_full_earth_revi'+_band].append(arrival_time)
                        # partial chars *in this band*
                        # NB: if full char was done already, this is not a new partial char
                        chars_new_part = set(charized_part).difference(yac['set_chars_part_uniq'+_band])
                        for plan_id in charized_part:
                            is_earth = binner.is_earthlike(ctx.spc, plan_id, obs['star_ind'])
                            yac['time_char_part_allplan_cume'+_band].append(arrival_time)
                            if is_earth:
                                yac['time_char_part_earth_cume'+_band].append(arrival_time)
                            if plan_id in chars_new_part:
                                yac['time_char_part_allplan_uniq'+_band].append(arrival_time)
                                if is_earth:
                                    yac['time_char_part_earth_uniq'+_band].append(arrival_time)
                            else:
                                yac['time_char_part_allplan_revi'+_band].append(arrival_time)
                                if is_earth:
                                    yac['time_char_part_earth_revi'+_band].append(arrival_time)

                        # keep a running tabulation of all characterizations so far in this band
                        yac['set_chars_full_uniq'+_band].update(set(charized_full))
                        yac['set_chars_part_uniq'+_band].update(set(charized_part))

        # name of each time-list within yac[] to convert to a histogram
        names = []
        names.extend(['time_det_%s_%s' % (target, status)
                        for target in ('allplan', 'earth')
                        for status in ('cume', 'uniq', 'revi')])
        names.extend(['time_char_%s_%s_%s_%s' % (success, target, status, band)
                        for success in ('full', 'part')
                        for target in ('allplan', 'earth')
                        for status in ('cume', 'uniq', 'revi')
                        for band in yac_bands_seen])
                    
        # accumulate the returned value (rv) by binning the detection-times
        # ("h_" is mnemonic for histogrammed)
        rv = {}
        for n in names:
            rv['h_' + n] = np.histogram(yac[n], ctx.bins.mission_time)[0]

        # make an index of target depletion using the events-vs-time accumulator
        # that we already have; they will be injected in the final result
        rv2 = target_depletion(ctx, names, yac)

        # return the pooled result
        return {**rv, **rv2}


def target_depletion(ctx, names, yac):
    r'''
    Uses the yield accumulator (list of times of yield events) to
    find metrics for target depletion
    Note: the most chacteristic field of interest is:
      'time_char_%s_%s_%s_%s' % ('full', 'allplan', 'uniq', 'union')
    '''
    rv = dict()
    for n in names:
        # 1: Filter. These keys will not be used to find any
        # target depletion value, not even a placeholder.
        # filter down to just chars
        if 'time_char' not in n:
            continue # skip detections
        # filter out some others that don't seem interesting
        # revisits, red/blue bands
        if ('_revi' in n or
            '_red' in n or
            '_blue' in n):
            continue
        # 2: Compute metrics. All keys below here will have a metric.
        # define the names: n_orig is the source name, and we strip off
        # the leading time_ to make the destination name
        n_orig = n
        n_dest = n[5:]
        # no yield at all in that category => yac[n_orig] will not have anything
        # filled in - but yac is a list-accumulator, so the slot will materialize
        # as empty. Fill in a dummy value if the materialized list is [].
        if len(yac[n_orig]) == 0:
            slope0, slope1, slope2 = np.array(0.0), np.array(0.0), np.array(0.0)
            t80 = np.array(np.nan)
        else:
            ycn = yac[n_orig]
            # Note: this automatically adapts to changing missionLife
            # ratio: (last year yield) / (full yield), and friends
            c_sta_1 = len([y1 for y1 in ycn if y1 < (1*365.25)])
            c_fin_1 = len([y1 for y1 in ycn if y1 > (ctx.bins.mission_time[-1] - 1*365.25)])
            c_fin_2 = len([y1 for y1 in ycn if y1 > (ctx.bins.mission_time[-1] - 2*365.25)])
            c_total = len(ycn)
            slope0 = np.array(c_sta_1 / c_total) if c_total > 0 else np.array(0.0)
            slope1 = np.array(c_fin_1 / c_total) if c_total > 0 else np.array(0.0)
            slope2 = np.array((c_fin_2-c_fin_1) / c_total) if c_total > 0 else np.array(0.0)
            # time-to-yield: mission time where we reach 80% of full yield
            # t80: we round down, and we are not interpolating -- if yield = 7
            # then n80 = 0.80 * 7 = 5.6 -> 5 and we take the time of the
            # 5'th successful char, at index = 4.
            # If yield = 1, n80 = 0.8 -> 0 and we want index (-1). We cheat
            # this one and take the time of the first and only char.
            N_yield = len(ycn)
            n80 = int(np.floor(0.80 * N_yield))
            t80 = np.array(ycn[max(n80 - 1, 0)])
        rv[f'tdep_slope_yp1_{n_dest}'] = slope0 # year 1
        rv[f'tdep_slope_ym1_{n_dest}'] = slope1 # final year
        rv[f'tdep_slope_ym2_{n_dest}'] = slope2 # final-but-one year
        rv[f'tdep_t80_{n_dest}'] = t80 # time-to-80%
    return rv
