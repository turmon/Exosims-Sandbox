r'''delta_v: Extract time-binned delta-V information.'''

from collections import OrderedDict

import numpy as np

from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec
from ..drm_format import get_char_time
from ..utils import strip_units


class DeltaVAnalysis(Analysis):
    r'''Extract time-binned delta-V information.

    This analysis is handled differently than the earlier resource_analysis() algorithm.
    That setup used a linear ramp of fuel expenditure across the observation window,
    which proved difficult to manage because sometimes windows could overlap or be
    very narrow.  So here, we parcel delta-v into a discrete number of chunks that 
    associated with an observation window, and later bin those chunks into a histogram.
    '''
    name = 'delta_v'
    tables = [
        TableSpec('times', Flavor.BINNED, bin_columns=B.mission_time_columns),
        ]

    def analyze(self, ctx):
        def parcel_delta_v(t0, dt, dv):
            r'''Split dv into a given number of parcels, spread over "dt" time units.'''
            dv_m_s = strip_units(dv)
            # let the #parcels scale with dt -- figuring 2-day bins is the most we need
            N_parcel = max(3, int(np.ceil(dt / 2.0)))
            # parcel out time and dv
            t_parcel = np.linspace(t0, t0+max(0.0, dt), N_parcel)
            dv_parcel = dv_m_s/float(N_parcel) + np.zeros(t_parcel.shape)
            return t_parcel, dv_parcel

        # compose lists of times and corresponding delta-v
        slew_times, slew_dvs = [], []
        det_times,  det_dvs  = [], []
        char_times, char_dvs = [], []
        for obs in ctx.drm:
            arrival_time = strip_units(obs['arrival_time'])
            if 'slew_dV' in obs and 'slew_time' in obs:
                slew_time = strip_units(obs['slew_time'])
                # TODO: should be parceled over (arrival_time-slew_time, arrival_time)
                t1, dv1 = parcel_delta_v(arrival_time, slew_time, obs['slew_dV'])
                slew_times.extend(t1)
                slew_dvs.extend(dv1)
            if 'det_dV' in obs and 'det_time' in obs:
                det_time = strip_units(obs['det_time'])
                t1, dv1 = parcel_delta_v(arrival_time, det_time, obs['det_dV'])
                det_times.extend(t1)
                det_dvs.extend(dv1)
            if 'char_dV' in obs:
                char_time = strip_units(get_char_time(obs)) # char_time can be in a list under obs
                t1, dv1 = parcel_delta_v(arrival_time, char_time, obs['char_dV'])
                char_times.extend(t1)
                char_dvs.extend(dv1)

        # these histograms are all incremental (per-month)
        # ...binned by time, weighted by delta-v
        edges = ctx.bins.mission_time
        h_incr = OrderedDict()
        h_incr['slew'] = np.histogram(slew_times, bins=edges, weights=slew_dvs)[0]
        h_incr['det']  = np.histogram(det_times,  bins=edges, weights=det_dvs) [0]
        h_incr['char'] = np.histogram(char_times, bins=edges, weights=char_dvs)[0]
        # combined delta-v for observations taken by the telescope bus
        h_incr['obs'] = h_incr['det'] + h_incr['char']
        # each "incremental" histogram, and its cumulative version
        rv = {}
        for kind, h1 in h_incr.items():
            rv[f'h_time_delta_v_{kind}_incr'] = h1
            rv[f'h_time_delta_v_{kind}_cume'] = np.cumsum(h1)
        return rv
