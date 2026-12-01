r'''planet_pop: Tabulate the planet population and its yield, planet-by-planet (for one DRM).'''

from collections import OrderedDict

import numpy as np
from ..framework import Analysis, Flavor, TableSpec
from ..drm_format import is_det, det_entry, is_char, char_entries
from ..utils import strip_units, round_sigfig


class PlanetPopAnalysis(Analysis):
    r'''Tabulate the planet population and its yield, planet-by-planet (for one DRM).

    One record per planet of the simulated universe, giving the planet's
    physical properties and whether it was ever detected or characterized.
    Restricted to planets around stars the mission actually visited: the
    rest would all read det_ok = char_ok = 0, and there are many of them.

    Unlike per_star_yield(), which must keep per-star vectors-of-vectors,
    the flags here index directly: obs['plan_inds'] holds .spc planet
    indices, so a scan of the DRM fills two length-nPlans arrays, and the
    records are composed from them afterward.

    The returned list is concatenated across the ensemble without further
    processing, because it feeds a LIST-flavor table.
    '''
    name = 'planet_pop'
    tables = [
        TableSpec('planet-population', Flavor.LIST, keys=['planet_pop_list']),
        ]

    def analyze(self, ctx):
        rv = dict()
        rv['planet_pop_list'] = []
        # the dummy SimulationRun has no planets, and nothing to say
        n_plan = int(ctx.spc['nPlans']) if 'nPlans' in ctx.spc else 0
        if n_plan == 0:
            return rv

        ## 1: one scan of the DRM for detections, chars, and stars visited
        det_ok = np.zeros(n_plan, dtype=bool)
        char_ok = np.zeros(n_plan, dtype=bool)
        seen_star = np.zeros(ctx.Nstar, dtype=bool)
        # Star-level: was this star *observed* that way, whatever came of it.
        # Separating this from the planet-level flags separates the scheduler's
        # choice of target from the response to a planet at a given radius/SMA:
        # P(planet char'd | present) = P(star observed) x P(planet | observed).
        seen_star_det = np.zeros(ctx.Nstar, dtype=bool)
        seen_star_char = np.zeros(ctx.Nstar, dtype=bool)
        for obs in ctx.drm:
            sind = obs['star_ind']
            seen_star[sind] = True
            if is_det(obs):
                seen_star_det[sind] = True
            if is_char(obs):
                seen_star_char[sind] = True
            plan_inds = np.array(obs['plan_inds'], dtype=int)
            if plan_inds.size == 0:
                continue # star was visited, but has no planets to flag
            # detections: same det_info/det_time split as per_star_yield()
            if is_det(obs):
                obs_det = det_entry(obs)
                det_ok[plan_inds] |= (np.array(obs_det['det_status']) > 0)
            # chars: full (+1) or partial (-1) both count, OR-ed across bands
            if is_char(obs):
                char_info = char_entries(obs)
                this_char = np.zeros(1, dtype=bool) # loop will expand to vector
                for char in char_info:
                    this_char = np.logical_or(this_char,
                                                  np.array(char['char_status']) != 0)
                char_ok[plan_inds] |= this_char

        ## 2: compose one record per planet around a visited star
        ensemble_num = ctx.ensemble_number()
        plan2star = np.asarray(ctx.spc['plan2star'])
        #star_name = np_force_string(ctx.spc['Name'])
        # units: AU, earth radii, earth masses -- as is_earthlike() reads them
        sma_all = strip_units(ctx.spc['a'])
        Rp_all = strip_units(ctx.spc['Rp'])
        L_star = ctx.spc['L']
        for pind in np.where(seen_star[plan2star])[0]:
            sind = int(plan2star[pind])
            sma = sma_all[pind]
            # the luminosity-scaled SMA is what the Rp/SMA bins are defined on
            sma_scaled = sma / np.sqrt(L_star[sind])
            rv['planet_pop_list'].append(OrderedDict([
                ('ensemble',   ensemble_num),
                ('pind',       int(pind)),
                ('sind',       sind),
                ('sma',        round_sigfig(sma)),
                ('sma_scaled', round_sigfig(sma_scaled)),
                ('radius',     round_sigfig(Rp_all[pind])),
                ('det_ok',     int(det_ok[pind])),
                ('char_ok',    int(char_ok[pind])),
                ('star_det_obs',  int(seen_star_det[sind])),
                ('star_char_obs', int(seen_star_char[sind])),
                ]))
        return rv
