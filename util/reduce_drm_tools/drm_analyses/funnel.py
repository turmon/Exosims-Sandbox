r'''funnel: Extract promotion and characterization counts from DRM.'''

from collections import OrderedDict
import os
import numpy as np

from ..framework import Analysis, Flavor, TableSpec
from ..PlanetBins import RpLBins
from ..drm_format import char_entries, has_char_info, get_char_time
from ..utils import strip_units, round_sigfig, np_force_string


class FunnelAnalysis(Analysis):
    r'''Extract promotion and characterization counts from DRM.

    For each sim, these are scalar quantities.'''
    name = 'funnel'
    tables = [
        TableSpec('funnel', Flavor.SCALAR, keys=['funnel_*']),
        TableSpec('earth-char-list', Flavor.LIST, keys=['earth_char_list']),
        ]

    def analyze(self, ctx):
        ## 0: set up return value
        rv = dict()
        # initialize counters -- force them to exist
        for list_name in ('promo', 'deep'):
            for target in ('star', 'allplan', 'hzone', 'earth'):
                rv['funnel_%s_%s' % (list_name, target)] = 0.0
                for outcome in ('tries', 'chars'):
                    for count in ('cume', 'uniq'):
                        rv['funnel_%s_%s_%s_%s' % (list_name, outcome, target, count)] = 0.0
        # record all the above keys for later use -- needs to be an explicit list
        # add in the list of earth char attempts
        rv['earth_char_list'] = []
        # Do not error-out if sim load did not work, resulting in sim_info being not present or None
        if not getattr(ctx, 'sim_info', False):
            return rv
        binner = RpLBins() # for is_earthlike()
        # earthlike = binner.is_earthlike(ctx.spc, np.arange(ctx.spc['nPlans']), ctx.spc['plan2star'])
        # hzone = binner.is_hab_zone(ctx.spc, np.arange(ctx.spc['nPlans']), ctx.spc['plan2star'])

        # Apparent magnitude of stars (from info in the .spc)
        #  4.83 is the absolute visual magnitude of the Sun (mag for L = 1, d = 10pc)
        #  The other two terms correct for luminosity and distance
        #  L is in solar luminosity units (L increases -> Vmag decreases)
        #  distance: 2.5*log10(dist^2/10pc) = 5 * [log10(dist) - 1]  (dist incr. -> Vmag incr.)
        #  (we do not have a bolometric correction for each star, so by using 4.83, we are in effect
        #  using the Sun's bolometric correction for all stars)
        Vmag = 4.83 - 2.5 * np.log10(ctx.spc['L']) + 5.0 * (np.log10(ctx.spc['dist'].to('pc').value) - 1.0)

        # Up here so it's available throughout
        # 'promoted_stars' may not always be in the SPC dict
        promoted_stars = ctx.spc.get('promoted_stars', [])
        # deep-dive stars
        top_HIPs = ctx.sim_info['top_HIPs'] # list of hipparcos names of deep-dive stars
        top_sInds = np.where(np.isin(ctx.spc['Name'], top_HIPs))[0]

        ## 1: Find char yield at each star, for each planet, across the DRM
        # -- Some yields are stored as vectors-of-vectors (VoV), and represent
        # *per-planet* yield counts for that star.  The VoV is a numpy 1xNstar
        # vector of numpy "Objects", each of which is a per-planet yield count.
        # -- When a new set of chars (1xNplan) is made at a star, we:
        #     yield[sind] += this_char_yield
        # and the per-planet char counts will be updated.  By starting counts
        # at (scalar) zero, we don't have to special-case the first visit.
        n_star = ctx.Nstar
        tried_char_ctr = np.zeros(n_star)
        yield_char_ctr = np.zeros(n_star)
        yield_char_plan_ctr  = np.zeros(n_star, 'O') # VoV
        yield_char_hzone_ctr = np.zeros(n_star, 'O') # VoV
        yield_char_earth_ctr = np.zeros(n_star, 'O') # VoV
        for obs in ctx.drm:
            # skip detections
            #if is_det(obs):
            if not has_char_info(obs):
                continue
            # skip chars that were cancelled
            if get_char_time(obs) == 0.0:
                continue
            # (only chars below here)
            sind = obs['star_ind']
            plan_inds = np.array(obs['plan_inds']) # vector
            earths = binner.is_earthlike(ctx.spc, plan_inds, sind) # vector
            hzones = binner.is_hab_zone( ctx.spc, plan_inds, sind) # vector

            if ('yield' in ctx.debug) and (sind in top_sInds):
                print('Observed a DD target %3d -- #EEC = %d -- chartime = %g ' % (
                    sind, np.sum(earths), get_char_time(obs).value))

            # make "char_info" or a proxy of it ["char_info" is used in newer DRMs]
            #  char_info = [dict(char_time = X, char_status = Y) ...]
            char_info = char_entries(obs)
            # attempts-to-char
            tried_char_ctr[sind] += 1
            # find cumulative yield across multiple bands (for each planet)
            this_char_yield = np.zeros(1, 'bool') # i.e., false - loop will expand to vector
            for char in char_info:
                char_status = np.array(char['char_status'])
                # full-char (+1) or partial-char (-1) both count as a char
                # multiple chars around one star are tracked separately
                # accumulate here by "or"-ing all bands together
                this_char_yield  = np.logical_or(this_char_yield, char_status != 0)
            # adds 1 if any planet had a successful char
            yield_char_ctr[sind] += np.any(this_char_yield)
            # add the yield-vector (a 0/1 for each planet) to the per-star count vector
            yield_char_plan_ctr [sind] += this_char_yield
            yield_char_hzone_ctr[sind] += np.logical_and(this_char_yield, hzones)
            yield_char_earth_ctr[sind] += np.logical_and(this_char_yield, earths)
            # report on earth characterization attempts
            # short-circuit this if no earths
            if np.any(earths):
                sind_promo = sind in promoted_stars
                sind_deep  = sind in top_sInds
                # NB: obs[char_params][WA] != obs[char_WA] (5/2019: believe fixed in Exosims?)
                parms = obs['char_params'] if 'char_params' in obs else char_info[0]['char_params']
                earth_inxs = np.where(earths)[0]
                # one output record per earth
                for earth_inx in earth_inxs:
                    ensemble_num = ctx.ensemble_number()
                    if 'char_SNR' in obs:
                        char_SNR_1 = obs['char_SNR'][earth_inx]
                    else:
                        char_SNR_1 = char_info[0]['char_SNR'][earth_inx]
                    # planet properties: earth_inx indexes plan_inds (and the
                    # char_params above), so the spc index is plan_inds[earth_inx]
                    pind_spc = plan_inds[earth_inx]
                    Rp_1  = strip_units(ctx.spc['Rp'][pind_spc]) # earth radii
                    sma_1 = strip_units(ctx.spc['a'] [pind_spc]) # AU
                    # is_earthlike() bins on the luminosity-scaled SMA, not the raw one
                    sma_scaled_1 = sma_1 / np.sqrt(ctx.spc['L'][sind])
                    # spc['Name'][] is a bytes sequence: decode into string for output
                    char_dict = OrderedDict([
                        ('ensemble', ensemble_num),
                        ('obsnum', obs['Obs#'] if 'Obs#' in obs else obs['ObsNum']),
                        ('name', np_force_string(ctx.spc['Name'][sind])), # .decode('utf-8')
                        ('sind', sind),
                        ('pind', earth_inx),
                        ('n_earth',    int(np.sum(earths))),
                        ('n_success',  int(np.sum(this_char_yield[earth_inxs]))),
                        ('is_success', int(this_char_yield[earth_inx])),
                        ('is_deep', int(sind_deep)),
                        ('is_promo', int(sind_promo)),
                        # rounded (round_sigfig) because full repr precision here
                        # is meaningless and is most of the file's bytes
                        ('Rp',         round_sigfig(Rp_1)),
                        ('sma',        round_sigfig(sma_1)),
                        ('sma_scaled', round_sigfig(sma_scaled_1)),
                        ('WA',   round_sigfig(parms['WA'][earth_inx].to('mas').value)),
                        ('dMag', round_sigfig(parms['dMag'] [earth_inx])),
                        ('phi',  round_sigfig(parms['phi']  [earth_inx])),
                        ('char_SNR', round_sigfig(char_SNR_1)),
                        ('MV', round_sigfig(Vmag[sind])),
                        ])
                    rv['earth_char_list'].append(char_dict)
                    # FIXME: temporary, for investigating char fails (2/2019)
                    if 'yield' in ctx.debug:
                        if (sind in top_sInds):
                            print('%s,%s,%d,%d,%d,%d,%f,%f,%f,%f' % (ctx.spc['Name'][sind],
                                                    os.path.splitext(os.path.basename(ctx.name))[0],
                                                    obs['Obs#'] if 'Obs#' in obs else obs['ObsNum'],
                                                    1 if this_char_yield[earth_inx] else 0,
                                                    sind, earth_inx,
                                                    parms['WA']    [earth_inx].to('mas').value,
                                                    parms['dMag']  [earth_inx],
                                                    parms['phi']   [earth_inx],
                                                    char_SNR_1,
                                                          ))
        
        ## 2: Use above yields to compile metrics for promoted stars
        for star_list, list_name in ((promoted_stars, 'promo'), (top_sInds, 'deep')):
            for sind in star_list:
                # put the list_name into the template where indicated
                def n(template):
                    return template % list_name
                # planets for star #sind
                plan_inds = np.where(ctx.spc['plan2star'] == sind)[0]
                hzones = binner.is_hab_zone (ctx.spc, plan_inds, sind)
                earths = binner.is_earthlike(ctx.spc, plan_inds, sind)

                ## FIXME: temporary, for testing deep-dive chars (2/2019)
                if False and list_name == 'deep':
                    print(",".join((os.path.basename(ctx.name),
                                        ctx.spc['Name'][sind], '%d' % np.sum(earths), '%d' % len(plan_inds))))

                ## 2A: promotion counts
                rv[n('funnel_%s_star')]    += 1.0
                rv[n('funnel_%s_allplan')] += 1.0 * len(plan_inds)
                rv[n('funnel_%s_hzone')]   += 1.0 * np.sum(hzones)
                rv[n('funnel_%s_earth')]   += 1.0 * np.sum(earths)

                ## 2B: char attempts
                # char attempt/star
                rv[n('funnel_%s_tries_star_cume')] += tried_char_ctr[sind]
                rv[n('funnel_%s_tries_star_uniq')] += np.minimum(1, tried_char_ctr[sind])
                # char attempt/allplan
                rv[n('funnel_%s_tries_allplan_cume')] += tried_char_ctr[sind] * len(plan_inds)
                rv[n('funnel_%s_tries_allplan_uniq')] += np.minimum(1, tried_char_ctr[sind]) * len(plan_inds)
                # char attempt/hzone
                rv[n('funnel_%s_tries_hzone_cume')] += tried_char_ctr[sind] * np.sum(hzones)
                rv[n('funnel_%s_tries_hzone_uniq')] += np.minimum(1, tried_char_ctr[sind]) * np.sum(hzones)
                # char attempt/earth
                #   (if 2 earths X 3 tries, uniq = 2; unique means at least one success across tries)
                rv[n('funnel_%s_tries_earth_cume')] += tried_char_ctr[sind] * np.sum(earths)
                rv[n('funnel_%s_tries_earth_uniq')] += np.minimum(1, tried_char_ctr[sind]) * np.sum(earths)

                ## 2B: char success
                # char success/star
                rv[n('funnel_%s_chars_star_cume')]  += yield_char_ctr[sind]
                rv[n('funnel_%s_chars_star_uniq')]  += np.minimum(1, yield_char_ctr[sind])
                # char success/allplan
                rv[n('funnel_%s_chars_allplan_cume')] += np.sum(yield_char_plan_ctr[sind])
                rv[n('funnel_%s_chars_allplan_uniq')] += np.sum(yield_char_plan_ctr[sind] > 0)
                # char success/hzone
                rv[n('funnel_%s_chars_hzone_cume')] += np.sum(yield_char_hzone_ctr[sind])
                rv[n('funnel_%s_chars_hzone_uniq')] += np.sum(yield_char_hzone_ctr[sind] > 0)
                # char success/earth
                rv[n('funnel_%s_chars_earth_cume')] += np.sum(yield_char_earth_ctr[sind])
                rv[n('funnel_%s_chars_earth_uniq')] += np.sum(yield_char_earth_ctr[sind] > 0)

        ## 3: return the dict of results for this DRM
        return rv
