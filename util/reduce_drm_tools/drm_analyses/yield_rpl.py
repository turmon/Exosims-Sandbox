r'''yield: Extracts yield information from a DRM structure, for a SINGLE Exosims run.'''

import warnings
import numpy as np
from scipy import stats

from .yield_accumulator import YieldAccumulator
from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec, QUANTILE_STATS
from ..PlanetBins import RpLBins
from ..drm_format import CHAR_BANDS, is_det, det_entry, is_char, char_entries, char_within_band


class YieldAnalysis(Analysis):
    r'''Extracts yield information from a DRM structure, for a SINGLE Exosims run.
    Uses the associated star-planet config ("spc") to classify into radius/luminosity bins
    Although the intent is to extract only yield information, some time info is found too.'''
    name = 'yield'
    tables = [
        TableSpec('earth', Flavor.SCALAR, keys=['exoE_*'], stats=QUANTILE_STATS),
        TableSpec('radlum', Flavor.BINNED, keys=['h_RpL_*'], stats=QUANTILE_STATS,
                  bin_columns=B.radlum_columns),
        TableSpec('earth-char-count', Flavor.BINNED, keys=['h_earth_*'],
                  bin_columns=B.earth_char_count_columns),
        ]

    def analyze(self, ctx):
        binner = RpLBins()

        # yield accumulator - a dictionary of (mostly) lists, and counters and sets, one for each band
        yac = YieldAccumulator()
        yac_bands_seen = set()

        # these are defined as sets, but they could have been Nplanet-length vectors
        set_dets_uniq    = set()
        set_chars_uniq   = set()
        set_chars_strict = set()
        # primary and alternate bin list for unique detections
        RpL_det_main = []
        RpL_det_alt  = []
        # primary and alternate bin list for all detections (mnemonic: extra detections)
        RpL_xdet_main = []
        RpL_xdet_alt  = []
        # exo-Earth counters, same scheme as RpL histograms
        exoE_det_main = 0
        exoE_det_alt = 0
        exoE_xdet_main = 0
        exoE_xdet_alt = 0
        exoE_char_strict = 0 # no SNR for strict
        exoE_char_full = 0
        exoE_char_part = 0
        exoE_xchar_full = 0 # xchar -> counts repeat chars (like xdet)
        exoE_xchar_part = 0
        SNR_exoE_char_full = []
        SNR_exoE_char_part = []
        SNR_exoE_xchar_full = []
        SNR_exoE_xchar_part = []
        # radius/luminosity for characterized targets, binned
        RpL_char_strict = []
        RpL_char_full   = []
        RpL_char_part   = []
        RpL_xchar_full  = []
        RpL_xchar_part  = []
        SNR_char_full   = []
        SNR_char_part   = []
        SNR_xchar_full   = []
        SNR_xchar_part   = []

        for obs_num, obs in enumerate(ctx.drm):
            plan_inds = np.array(obs['plan_inds'])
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

                # record new detections
                for plan_id in dets_new:
                    # add in this unique detection, in whichever mode was used
                    if ('det_mode' not in obs_det) or ('combined' not in obs_det['det_mode']['instName']):
                        RpL_det_main.append(binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                        if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']): exoE_det_main += 1
                    else:
                        RpL_det_alt.append( binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                        if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']): exoE_det_alt += 1
                    ### TEMPORARY: a diagnostic
                    if ctx.verbosity > 1 and binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']):
                        if (exoE_det_main + exoE_det_alt) == 1: print('----') # new DRM
                        print('Earthlike planet %4d, star %4d, total -> (%2d, %2d) = %2d' % (
                            plan_id, obs['star_ind'], exoE_det_main, exoE_det_alt, exoE_det_main+exoE_det_alt))
                # record all detections
                for plan_id in detected:
                    # add in the detection, in whichever mode was used
                    if ('det_mode' not in obs_det) or ('combined' not in obs_det['det_mode']['instName']):
                        RpL_xdet_main.append(binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                        if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']): exoE_xdet_main += 1
                    else:
                        RpL_xdet_alt.append( binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                        if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']): exoE_xdet_alt += 1

            # Process a characterization
            if is_char(obs):
                # make "char_info" or a proxy of it ["char_info" is used in newer DRMs]
                #  char_info = [dict(char_time = X, char_status = Y) ...]
                char_info = char_entries(obs)
                # iterate across all detector bands that were used (e.g., 500nm, 750nm, ...)
                charizations_strict = np.array(0)
                for char in char_info:
                    char_status = char['char_status']
                    char_SNR = char['char_SNR']
                    # map from planet-id -> characterization SNR
                    plan_SNR = {p:char_SNR[i] for (i,p) in enumerate(plan_inds)}
                    # 1: The reported variable:
                    #     chars_earth_unique = exoE_char_full + exoE_char_part
                    #    it includes both full and partial chars
                    # 2: exoE_char_full will increment when *any* char_status in the char_info list
                    #    (i.e., any spectral band) has a "1"
                    #    remark: so, in multi-mode char, sometimes the red char will be partial
                    #    but a blue one would be full; this still counts as a "full" char
                    # 3: charizations_strict var insists that *all* bands (entries in char_info)
                    #    have char_status == "1"
                    #    exoE_char_strict counts these "strict" chars
                    #    So in the above scenario, a partial red char but successful blue char would
                    #    not +1 to exoE_char_strict
                    # 4: there is no strict_snr, b/c snr will differ across bands
                    # 5: set_chars_strict - strict is always "unique" and "full"
                    # strict takes the "full/part" distinction to the next level of strictness --
                    #   exoE_char_strict <= exoE_char_full <= chars_earth_unique
                    
                    charizations_strict = charizations_strict + (np.array(char_status) == 1)
                    charizations_full = np.where(np.array(char_status) ==  1)[0]
                    charizations_part = np.where(np.array(char_status) == -1)[0]
                    charized_full = plan_inds[charizations_full]
                    charized_part = plan_inds[charizations_part]

                    # per-band quantities:
                    # set_chars_uniq, chars_new_{full,part}, RpL_char_{full,part}, SNR_char_{full,part},
                    # exoE_char_{full,part}, SNR_exoE_char_{full,part}

                    for band in CHAR_BANDS:
                        if not char_within_band(char, band): continue
                        yac_bands_seen.add(band)
                        _band = '_' + band # for ease of naming
                        # full chars in this band
                        chars_new_full = set(charized_full).difference(yac['set_chars_uniq'+_band])
                        for plan_id in chars_new_full:
                            yac['RpL_char_full'+_band].append(binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                            yac['SNR_char_full'+_band].append(plan_SNR[plan_id])
                            if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']):
                                yac['exoE_char_full'+_band] += 1
                                yac['SNR_exoE_char_full'+_band].append(plan_SNR[plan_id])
                        # partial chars in this band
                        chars_new_part = set(charized_part).difference(yac['set_chars_uniq'+_band])
                        for plan_id in chars_new_part:
                            yac['RpL_char_part'+_band].append(binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                            yac['SNR_char_part'+_band].append(plan_SNR[plan_id])
                            if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']):
                                yac['exoE_char_part'+_band] += 1
                                yac['SNR_exoE_char_part'+_band].append(plan_SNR[plan_id])
                        # keep a running tabulation of all characterizations so far in this band
                        yac['set_chars_uniq'+_band].update(set(charized_full))
                        yac['set_chars_uniq'+_band].update(set(charized_part))

                    # new chars for this obs, found by removing all prior chars (full OR partial)
                    chars_new_full = set(charized_full).difference(set_chars_uniq)
                    chars_new_part = set(charized_part).difference(set_chars_uniq)
                    # binned characterizations (new at this obs), full and partial
                    # plus, the characterization SNR corresponding to each
                    for plan_id in chars_new_full:
                        RpL_char_full.append(binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                        SNR_char_full.append(plan_SNR[plan_id])
                        if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']):
                            exoE_char_full += 1
                            SNR_exoE_char_full.append(plan_SNR[plan_id])
                    for plan_id in chars_new_part:
                        RpL_char_part.append(binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                        SNR_char_part.append(plan_SNR[plan_id])
                        if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']):
                            exoE_char_part += 1
                            SNR_exoE_char_part.append(plan_SNR[plan_id])
                    # binned chars (new or repeat at this obs), full + partial
                    # (note, xchar is analogous to xdet)
                    for plan_id in charized_full:
                        RpL_xchar_full.append(binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                        SNR_xchar_full.append(plan_SNR[plan_id])
                        if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']):
                            exoE_xchar_full += 1
                            SNR_exoE_xchar_full.append(plan_SNR[plan_id])
                    for plan_id in charized_part:
                        RpL_xchar_part.append(binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                        SNR_xchar_part.append(plan_SNR[plan_id])
                        if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']):
                            exoE_xchar_part += 1
                            SNR_exoE_xchar_part.append(plan_SNR[plan_id])
                    # keep a running tabulation of all characterizations so far
                    set_chars_uniq.update(set(charized_full))
                    set_chars_uniq.update(set(charized_part))
                # (end of for-loop over detector integration bands -- handle strict chars)
                # planets that were characterized in every one of the detector bands above
                charized_strict = plan_inds[charizations_strict == len(char_info)]
                chars_new_strict = set(charized_strict).difference(set_chars_strict)
                for plan_id in chars_new_strict:
                    RpL_char_strict.append(binner.quantize(ctx.spc, plan_id, obs['star_ind']))
                    if binner.is_earthlike(ctx.spc, plan_id, obs['star_ind']):
                        exoE_char_strict += 1 # (no SNR in this case)
                set_chars_strict.update(set(charized_strict))

        # Earth histograms -- just a single count, actually
        h_earth_char_all    = np.histogram(np.array([exoE_char_full + exoE_char_part]),
                                            ctx.bins.earth_char_count)[0]
        h_earth_xchar_all   = np.histogram(np.array([exoE_xchar_full + exoE_xchar_part]),
                                            ctx.bins.earth_char_count)[0]
        h_earth_char_strict = np.histogram(np.array([exoE_char_strict]),
                                            ctx.bins.earth_char_count)[0]

        # Find radius/luminosity histograms
        RpL_bin_edges = binner.RpL_bin_edge_list
        # [1] unique detections
        h_RpL_det_main = np.histogram(RpL_det_main, RpL_bin_edges)[0]
        h_RpL_det_alt  = np.histogram(RpL_det_alt,  RpL_bin_edges)[0]
        # [2] all detections
        h_RpL_xdet_main = np.histogram(RpL_xdet_main, RpL_bin_edges)[0]
        h_RpL_xdet_alt  = np.histogram(RpL_xdet_alt,  RpL_bin_edges)[0]
        # [3] full-population histograms -- as a check on the simulated universe/target list
        # [3a] for the RpL bins
        nPlans = ctx.spc['nPlans']
        # quantizer is not vectorized, so must loop
        RpL_population = np.zeros((nPlans,), dtype=int)
        for p in range(nPlans):
            RpL_population[p] = binner.quantize(ctx.spc, p, ctx.spc['plan2star'][p])
        # planet counts within each bin / #stars
        # NB: there can be out-of-range planets in the Rp,L space
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning) # ignore 0/0 -> nan
            h_RpL_population = np.histogram(RpL_population, RpL_bin_edges)[0] / (1.0 * ctx.Nstar)
        # [3b] for Earthlike; this the empirical eta-Earth
        earthlike = binner.is_earthlike(ctx.spc, np.arange(nPlans), ctx.spc['plan2star'])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning) # ignore 0/0 -> nan
            exoE_population = np.sum(earthlike) / (1.0 * ctx.Nstar)

        # returned value
        rv = {}
        # per-band returned values
        for band in yac_bands_seen:
            _band = '_' + band
            # radius/luminosity histograms: characterization
            rv['h_RpL_char_full'+_band] = np.histogram(yac['RpL_char_full'+_band], RpL_bin_edges)[0]
            rv['h_RpL_char_part'+_band] = np.histogram(yac['RpL_char_part'+_band], RpL_bin_edges)[0]
            # characterization SNR
            rv['h_RpL_char_snr' +_band] = stats.binned_statistic(x=yac['RpL_char_full'+_band],
                                                    values=yac['SNR_char_full'+_band],
                                                    statistic='mean',
                                                    bins=RpL_bin_edges,
                                                    range=(RpL_bin_edges[0],RpL_bin_edges[-1]))[0]
            # exo-Earth counts
            rv['exoE_char_full'+_band] = yac['exoE_char_full'+_band]
            rv['exoE_char_part'+_band] = yac['exoE_char_part'+_band]
            # exo-Earth SNR
            snr_list = yac['SNR_exoE_char_full'+_band]
            rv['exoE_char_snr' +_band] = np.mean(snr_list) if snr_list else np.nan

        # radius/luminosity histograms: characterization
        #  this histogram drops the "0", or out-of-range, RpL region
        h_RpL_char_strict = np.histogram(RpL_char_strict, RpL_bin_edges)[0]
        h_RpL_char_full   = np.histogram(RpL_char_full,   RpL_bin_edges)[0]
        h_RpL_char_part   = np.histogram(RpL_char_part,   RpL_bin_edges)[0]
        h_RpL_xchar_full  = np.histogram(RpL_xchar_full,  RpL_bin_edges)[0]
        h_RpL_xchar_part  = np.histogram(RpL_xchar_part,  RpL_bin_edges)[0]
        # throughput: #(char) / #(there)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning) # ignore 0/0 -> nan
            h_RpL_char_tput_strict = h_RpL_char_strict / (1.0*ctx.Nstar*h_RpL_population)
            h_RpL_char_tput_full   = h_RpL_char_full   / (1.0*ctx.Nstar*h_RpL_population)
            h_RpL_xchar_tput_full  = h_RpL_xchar_full  / (1.0*ctx.Nstar*h_RpL_population)
            # 10/2020: 0/0 has been promoted from RuntimeWarning to ZeroDivisionError, must special-case
            if np.sum(earthlike) > 0:
                exoE_char_tput_strict  = exoE_char_strict  / (1.0 * np.sum(earthlike)) # scalar, nan OK
                exoE_char_tput_full    = exoE_char_full    / (1.0 * np.sum(earthlike)) # scalar, nan OK
                exoE_xchar_tput_full   = exoE_xchar_full   / (1.0 * np.sum(earthlike)) # scalar, nan OK
            else:
                exoE_char_tput_strict  = np.nan * exoE_char_strict
                exoE_char_tput_full    = np.nan * exoE_char_full
                exoE_xchar_tput_full   = np.nan * exoE_xchar_full
        # compute the mean of SNRs within each of the RpL characterization bins
        #   Note: empty bins are filled with NaN
        #   Note: this is using only full characterizations
        #   Note: the explicit range cutoff seems unnecessary, but the python docs are ambiguous
        #   Note: Later on, we find the mean (across DRMs) of *these* means.
        h_RpL_char_snr = stats.binned_statistic(x=RpL_char_full,
                                                    values=SNR_char_full,
                                                    statistic='mean',
                                                    bins=RpL_bin_edges,
                                                    range=(RpL_bin_edges[0],RpL_bin_edges[-1]))[0]
        h_RpL_xchar_snr = stats.binned_statistic(x=RpL_xchar_full,
                                                    values=SNR_xchar_full,
                                                    statistic='mean',
                                                    bins=RpL_bin_edges,
                                                    range=(RpL_bin_edges[0],RpL_bin_edges[-1]))[0]
        # scalar for exo-earths
        exoE_char_snr  = np.mean(SNR_exoE_char_full)  if SNR_exoE_char_full  else np.nan
        exoE_xchar_snr = np.mean(SNR_exoE_xchar_full) if SNR_exoE_xchar_full else np.nan

        # some portions of the return value are automated
        namespace = locals()
        # Rp/L histograms -- "radlum" family
        qoi_radlum = [
            'h_RpL_det_main',
            'h_RpL_det_alt',
            'h_RpL_xdet_main',
            'h_RpL_xdet_alt',
            'h_RpL_char_strict',
            'h_RpL_char_full',
            'h_RpL_char_part',
            'h_RpL_char_snr',
            'h_RpL_xchar_full',
            'h_RpL_xchar_part',
            'h_RpL_xchar_snr',
            'h_RpL_population',
            'h_RpL_char_tput_strict',
            'h_RpL_char_tput_full',
            'h_RpL_xchar_tput_full',
            ]
        rv_radlum = {qoi: namespace[qoi] for qoi in qoi_radlum}
        rv.update(rv_radlum)
        # counts for exo-Earths -- "earth" family
        qoi_earth = [
            'exoE_det_main',
            'exoE_det_alt',
            'exoE_xdet_main',
            'exoE_xdet_alt',
            'exoE_char_strict',
            'exoE_char_full',
            'exoE_char_part',
            'exoE_xchar_full',
            'exoE_xchar_part',
            'exoE_char_snr',
            'exoE_xchar_snr',
            'exoE_population',
            'exoE_char_tput_strict',
            'exoE_char_tput_full',
            'exoE_xchar_tput_full',
            ]
        rv_earth = {qoi: namespace[qoi] for qoi in qoi_earth}
        rv.update(rv_earth)
        # unique detections and characterizations: the number of distinct planets
        rv['dets_unique'] = len(set_dets_uniq)
        rv['chars_unique'] = len(set_chars_uniq)
        rv['chars_strict'] = len(set_chars_strict)
        # histogram for exo-Earths -- the earth-char-count table
        rv['h_earth_char_all'] = h_earth_char_all
        rv['h_earth_xchar_all'] = h_earth_xchar_all
        rv['h_earth_char_strict'] = h_earth_char_strict
        return rv
