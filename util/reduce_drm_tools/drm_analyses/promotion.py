r'''promotion: Extract time-binned target promotion candidate numbers from DRM.'''

from collections import OrderedDict, defaultdict, namedtuple

import numpy as np
import astropy.units as u
import astropy.constants as const

from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec, QUANTILE_STATS
from ..PlanetBins import RpLBins
from ..drm_format import is_det, det_entry
from ..utils import strip_units


class PromotionAnalysis(Analysis):
    r'''Extract time-binned target promotion candidate numbers from DRM.

    Planet-counts are binned by instrument observing time used.
    At selected times, densities of planet-counts are also found.'''
    name = 'promotion'
    tables = [
        TableSpec('promote', Flavor.BINNED, keys=['h_promo_*'], stats=QUANTILE_STATS,
                  bin_columns=B.promotion_time_columns),
        TableSpec('promote-hist', Flavor.BINNED, keys=['h_phist_*'], stats=('mean',),
                  bin_columns=B.promotion_phist_columns),
        ]

    def analyze(self, ctx):
        # Do not error-out if:
        #  (a) given an old SPC without an MsTrue field;
        #  (b) sim load did not work, resulting in sim_info being None
        # This will result in the promotion analysis not being done.
        if 'MsTrue' not in ctx.spc or not ctx.sim_info:
            return {}

        # Find "earthlike" and "hzone" for each planet in the simulation, for general use later
        binner = RpLBins()
        earthlike = binner.is_earthlike(ctx.spc, np.arange(ctx.spc['nPlans']), ctx.spc['plan2star'])
        hzone     = binner.is_hab_zone( ctx.spc, np.arange(ctx.spc['nPlans']), ctx.spc['plan2star'])
        # Determine planet period
        # M_star = stellar mass corresp. to each planet
        #   Old:
        #     M_star = 1.0*u.M_sun
        # expand MsTrue via indexing to correspond 1:1 with planets
        M_star = ctx.spc['MsTrue'][ctx.spc['plan2star']]
        # T = planet period in days
        T = np.sqrt((ctx.spc['a']**3 * 4 * np.pi)/(const.G * (M_star + ctx.spc['Mp']))).to('d')
        # T_hz{0,1} = period of {closest,farthest} HZ planet [days] (0.95,1.67 AU, rescaled by luminosity)
        # T_hz{0,1} indexed by star, because it refers to a fictional planet
        a_hz0 = 0.95*u.au * np.sqrt(ctx.spc['L'])
        a_hz1 = 1.67*u.au * np.sqrt(ctx.spc['L'])
        T_hz0 = np.sqrt((a_hz0**3 * 4 * np.pi)/(const.G * (ctx.spc['MsTrue'] + 0.0))).to('d')
        T_hz1 = np.sqrt((a_hz1**3 * 4 * np.pi)/(const.G * (ctx.spc['MsTrue'] + 0.0))).to('d')
        if 'promo-1' in ctx.debug:
            print('T_hz(inner) is', T_hz0)

        # Algorithm:
        # We track 4 metrics, per-planet, vs. time:
        #   M1, count: #detections >= 3?
        #   M2, span:  detection time-span > 0.5 * planet_period
        #   M3, hzone: unique detection in the habitable zone
        #   M4, earth: unique detection of earthlike planet,
        # plus these "intersection" metrics:
        #   M3u, promo_hzone: unique planets satisfying M1 and M2 and M3.
        #   M4u, promo_earth: unique planets satisfying M1 and M2 and M4.
        # We also track a time measure, inst_time = detection_time + overhead_time,
        # which is different from wall-clock time.
        # Our output is a temporal graph, binned in time, of the number of (unique) planets
        # satisfying the above metrics at that time.

        # maintain a running tally of instrument time - detection mode only
        # these side variables are from the script, not the DRM/SPC
        ohTime_by_syst = ctx.sim_info['ohTime_by_syst'] # [days] -- overhead time, per system
        ohTime = ctx.sim_info['ohTime'] # [days] -- fallback overhead time
        settlingTime = ctx.sim_info['settlingTime'] # [days] -- settling time
        my_inst_time = 0.0 # [days]
        
        # observation information: star, planets, arrival time, inst_time
        ObsInfo = namedtuple('ObsInfo', ['sind', 'pinds', 'arrival_time', 'inst_time'])
        ### [1] Accumulate per-planet and per-star detection sequences
        # planet (or star) observation times, indexed by planet number, containing list of ObsInfo tuples
        #   p_times[p] = [ObsInfo1, ..., ObsInfoN] or []
        p_times = defaultdict(list)
        s_times = defaultdict(list)
        # accumulate planet observations into p_times, star obs. into s_times
        for obs in ctx.drm:
            arrival_time = strip_units(obs['arrival_time'])
            sind = obs['star_ind']
            if not is_det(obs):
                continue
            obs_det = det_entry(obs)
            # track the accumulated observational time
            ## NB: exoplanetObsTime includes detection + char time, we want det only, so don't use
            ## elapsed_obs_time = strip_units(obs['exoplanetObsTime'])
            # Match Exosims observation_detection(), which allocates:
            #   intTime*timeMultiplier + settlingTime + ohTime(of the det mode's system)
            # DRM det_time is intTime alone. det_mode (minus its 'syst') is in the DRM.
            det_mode = obs.get('det_mode', {})
            time_mult = det_mode.get('timeMultiplier', 1.0)
            obs_ohTime = ohTime_by_syst.get(det_mode.get('systName'), ohTime)
            my_inst_time += strip_units(obs['det_time']) * time_mult + obs_ohTime + settlingTime
            elapsed_obs_time = my_inst_time
            # detected planets
            p_detected = np.array(obs['plan_inds'])[np.where(obs_det['det_status']==1)[0]]
            # track the times we saw a planet at the star, and it could have been earthlike
            # NB: do not enforce that a *detected* planet was indeed earthlike
            if np.any(p_detected) and np.any(earthlike[obs['plan_inds']]):
                n_earth = np.sum(earthlike[obs['plan_inds']])
                s_times[sind].extend([ObsInfo(sind, obs['plan_inds'], arrival_time, elapsed_obs_time)]*n_earth)
            # track the times we saw each planet - repeats included
            # NB: a tuple is pushed: arrival_time, and cumulative-observation-time
            for p in p_detected:
                p_times[p].append(ObsInfo(sind, [p], arrival_time, elapsed_obs_time))

        if 'promo-2' in ctx.debug:
            DB_p_quant = np.zeros((ctx.spc['nPlans'],), dtype=int)
            for p in range(ctx.spc['nPlans']):
                DB_p_quant[p] = binner.quantize(ctx.spc, p, ctx.spc['plan2star'][p])
            # bin boundaries -0.5, 0.5, ..., 14.5, 15.5
            DB_h_p_quant = np.histogram(DB_p_quant, bins=(np.arange(17)-0.5))[0]
            DB_earth = sum(earthlike[p] for p in p_times.keys())
            print('Total planets = %d, earths = %d, earths/stars = %.3f' % (
                earthlike.shape[0], np.sum(earthlike), np.sum(earthlike)/(1.0*ctx.Nstar)))
            print('Number of distinct planets detected = %d, distinct earths = %d' % (len(p_times), DB_earth))
            print('Hist:', DB_h_p_quant/np.sum(DB_h_p_quant))

        ### [2A] Compute metrics for planet promotion using p_times
        obs_thresh = 3 # this many observations is enough for the "count" metric
        # lists of times that any planet satisfied the above metrics
        # (we store the ObsInfo to allow keeping track of instrument and mission time)
        p_count_allplan, p_count_hzone, p_count_earth = [], [], []
        p_span_allplan,  p_span_hzone,  p_span_earth  = [], [], []
        p_promo_allplan, p_promo_hzone, p_promo_earth = [], [], []
        for p, p_time in p_times.items():
            # accumulate both HZ vs. earthlike
            EARTH = earthlike[p]
            IN_HZONE = hzone[p]
            if 'promo-2' in ctx.debug:
                if EARTH:
                    print('#obs of earth %d = %d' % (p, len(p_time)))
            # set up p_count --
            #   if >= obs_thresh visits: plunk on the time of the obs_thresh'th visit
            if len(p_time) >= obs_thresh:
                p_count_allplan.append(p_time[obs_thresh-1])
                if IN_HZONE:
                    p_count_hzone.append(p_time[obs_thresh-1])
                if EARTH:
                    p_count_earth.append(p_time[obs_thresh-1])
            # set up p_span, p_promo --
            #   if span > T/2: plunk on the first time it happened
            if len(p_time) > 1:
                t0 = p_time[0].arrival_time # initial arrival
                found_span_already = False
                for obs_inx, obs_info in enumerate(p_time):
                    # is the (wall clock) time-span between the first and present obs > T/2?
                    spanned = (obs_info.arrival_time - t0) > (T[p].value*0.5)
                    if spanned and not found_span_already:
                        p_span_allplan.append(obs_info)
                        if IN_HZONE:
                            p_span_hzone.append(obs_info)
                        if EARTH:
                            p_span_earth.append(obs_info)
                        found_span_already = True
                    # is the time-span sufficient, *and* >= obs_thresh visits?
                    if spanned and obs_inx >= (obs_thresh-1):
                        p_promo_allplan.append(obs_info)
                        if IN_HZONE:
                            p_promo_hzone.append(obs_info)
                        if EARTH:
                            p_promo_earth.append(obs_info)
                        break # stop now to ensure no duplicates
                        
        ### [2B] Compute per-star metrics for promotion using s_times
        # lists of times that any star satisfied the above metrics
        p_count_star, p_span_star, p_promo_star = [], [], []
        # Note: this case finds several related span metrics instead of the default, namely:
        # list of times a star satisfied several "span" metrics (depending on the T used):
        #   spanPlan:  period = min(period of planets around star) [current default]
        #   spanHZ0:   period = minimal period of a HZ planet (0.95AU)
        #   spanHZ1:   period = maximal period of a HZ planet (1.67AU)
        #   spanEarth: period = minimal period of an as-realized Earthlike planet
        p_spanPlan_star, p_spanHZ0_star, p_spanHZ1_star, p_spanEarth_star = [], [], [], []
        for s, s_time in s_times.items():
            # set up p_count_star --
            #   if >= obs_thresh visits: plunk on the time of the obs_thresh'th visit
            if len(s_time) >= obs_thresh:
                p_count_star.append(s_time[obs_thresh-1])
            # set up p_span, p_promo --
            #   if span > T/2: plunk on the time it first happened
            if len(s_time) > 1:
                t0 = s_time[0].arrival_time # initial arrival
                # did we find a span of the above types,
                # or the default span-type ('default'), or the full promotion ('promo')
                found_span_already = {}
                for obs_inx, obs_info in enumerate(s_time):
                    # elapsed time from t0 to current obs (scalar)
                    delta_t = obs_info.arrival_time - t0
                    # 7/2019: TESTING THESE CRITERIA
                    # is the (wall clock) time-span between the first and present obs > T/2?
                    # spanPlan: any period in the star system (in effect, the smallest)
                    T_spanPlan = T[obs_info.pinds]
                    # spanHZ{0,1}: shortest/longest HZ period around star indexed s
                    T_spanHZ0 = T_hz0[s]
                    T_spanHZ1 = T_hz1[s]
                    # spanEarth: earthlike-planet periods
                    T_spanEarth = T[np.where(earthlike[obs_info.pinds])[0]]
                    # multi-pronged span check - somewhat duplicative
                    if np.any(delta_t > (0.5 * T_spanPlan.value)) and 'Plan' not in found_span_already:
                        p_spanPlan_star.append(obs_info)
                        found_span_already['Plan'] = True
                    if np.any(delta_t > (0.5 * T_spanHZ0.value)) and 'HZ0' not in found_span_already:
                        p_spanHZ0_star.append(obs_info)
                        found_span_already['HZ0'] = True
                    if np.any(delta_t > (0.5 * T_spanHZ1.value)) and 'HZ1' not in found_span_already:
                        p_spanHZ1_star.append(obs_info)
                        found_span_already['HZ1'] = True
                    if np.any(delta_t > (0.5 * T_spanEarth.value)) and 'Earth' not in found_span_already:
                        p_spanEarth_star.append(obs_info)
                        found_span_already['Earth'] = True
                    # by default: use spanPlan, the most lenient
                    spanned = np.any(delta_t > (0.5 * T_spanPlan.value))
                    if spanned and 'default' not in found_span_already:
                        p_span_star.append(obs_info)
                        found_span_already['default'] = True
                    # is the time-span sufficient, *and* >= obs_thresh visits?
                    if spanned and obs_inx >= (obs_thresh-1) and 'promo' not in found_span_already:
                        p_promo_star.append(obs_info)
                        found_span_already['promo'] = True # ensures no duplicates

        # Want to find the probability mass function of planet-count metrics at certain times
        # Compute by storing (for one sim) an indicator (0/1) vector on 0...max#planets.
        # Below: Count the first 0..cutoff-1 histogram bins, and turn it into an indicator
        # vector (with exactly 1 nonzero entry) on 0...PROMOTION_PHIST_NBINS-1
        def count_to_indicator(count, cutoff):
            return np.histogram(np.sum(count[:cutoff]), bins=ctx.bins.promotion_phist)[0]

        # [3] Find temporal histograms from these lists-of-times
        # Recall: p_{count,span,promo}_{allplan,hzone,earth,star} are lists of times.
        # Using these, we now, in bulk fashion:
        #   [a] bin these lists-of-times into histograms of counts-per-month;
        #   [b] make probability mass functions ("promo_phist") of these planet-counts at specific times
        # This is the list of all such histograms
        all_keys = ['%s_%s' % (k1, k2)
                        for k1 in ('count', 'span', 'promo') for k2 in ('allplan', 'hzone', 'earth', 'star')]
        # add in our family of span metrics, for the per-star case only
        all_keys.extend(['span%s_star' % metric for metric in ['Plan', 'HZ0', 'HZ1', 'Earth']])
        # compose two dictionaries holding result types [a] and [b] (maintain key order)
        promo_counts = OrderedDict()
        promo_phists = OrderedDict()
        sources = locals()
        for key in all_keys:
            # find histogram of counts, binned by time -- both instrument time (ctx.bins.promotion_time),
            # and mission clock time (ctx.bins.mission_time)
            key_source = 'p_%s' % key
            hist_vs_itime = np.histogram([i.inst_time    for i in sources[key_source]], bins=ctx.bins.promotion_time)[0]
            hist_vs_mtime = np.histogram([i.arrival_time for i in sources[key_source]], bins=ctx.bins.mission_time)[0]
            # save this "incremental" histogram and its cumulative version - instrument time
            promo_counts['h_promo_%s_incr' % key] = hist_vs_itime
            promo_counts['h_promo_%s_cume' % key] = np.cumsum(hist_vs_itime)
            if key != 'allplan':
                # converts the number of detections in "hist_vs_time" to an indicator vector over planet-counts
                # do not make this for allplanets (irrelevant, and will fall outside indicator max range)
                # one source, two destinations for two different temporal ranges (0..T_MAX)
                promo_phists['h_phist_t1_%s' % key] = count_to_indicator(hist_vs_mtime, ctx.bins.promotion_phist_t1_inx)
                promo_phists['h_phist_t2_%s' % key] = count_to_indicator(hist_vs_mtime, ctx.bins.promotion_phist_t2_inx)
                
        if 'promo-2' in ctx.debug:
            print('Earth promo:')
            print(p_promo_earth)

        # [4] Compose return value: both of the just-constructed dictionaries
        #  (h_promo_* feed the promote table, h_phist_* the promote-hist table)
        return {**promo_counts, **promo_phists}
