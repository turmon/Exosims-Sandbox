r'''resources: Extract time-binned resource usage (fuel and integration time) from DRM.'''

import numpy as np
from scipy.interpolate import interp1d

from .. import bins as B
from ..framework import Analysis, Flavor, TableSpec
from ..drm_format import is_det, det_entry, is_char, char_entries, get_char_time
from ..utils import strip_units


class ResourceAnalysis(Analysis):
    r'''Extract time-binned resource usage (fuel and integration time) from DRM.

    Usage is binned by mission elapsed time.  This routine is written so that 
    long-duration events, with resource usage linear over the event, have the usage
    spread out evenly over the duration of the event.  This includes fuel usage and 
    integration time. 
    In progress:
    We also keep track of detections, but we do not spread these out over time.'''
    name = 'resources'
    tables = [
        TableSpec('times', Flavor.BINNED, bin_columns=B.mission_time_columns),
        ]

    def analyze(self, ctx):
        mismatch = 0
        n_slew = 0
        # initialize station-keeping:
        #   (sk_time, sk_fuel) earliest point = (-1,0)
        #   (sk_time, char_time_cume) earliest point = (-1,0)
        sk_time_tiepoint = [-1.0]
        sk_fuel_tiepoint = [ 0.0]
        char_time_cume_tiepoint = [0.0]
        # initialize slew:
        #   (slew_time, slew_fuel) earliest point = (-1,0)
        #   (slew_time, slew_time_cume) earliest point = (-1,0)
        slew_time_tiepoint = [-1.0]
        slew_fuel_tiepoint = [ 0.0]
        slew_time_cume_tiepoint = [0.0]
        # initialize detections:
        #   (det_time, det_time_cume) earliest point = (-1,0)
        det_time_tiepoint = [-1.0]
        det_time_cume_tiepoint = [0.0]

        # Algorithm:
        # For fuel usage for both slew and station-keeping, make a list of tie points of
        # cumulative fuel usage.  Then interpolate linearly between these tie points.
        # For SK, the tie points are (arrival_time, arrival_time + char_time).
        # For slew, tie points are  (arrival_time - slew_time, arrival_time)
        # Fuel is expended linearly in the tie point interval, and the value for the
        # left end of the tie point is taken from the prior value.
        # Obtain monthly usage by making a linear interpolator governed by these time
        # points.  This allows a consistent "time axis" for averaging across DRMs.

        # a small time (in days), to prevent instantaneous jumps in fuel use
        tiny_time = 1e-6
        for obs in ctx.drm:
            arrival_time = strip_units(obs['arrival_time'])
            if is_det(obs):
                obs_det = det_entry(obs)
                det_time_1 = strip_units(obs_det['det_time'])
                prior_time = det_time_tiepoint[-1]
                assert arrival_time >= prior_time, 'detection time sequence mismatch'
                det_time_0 = det_time_cume_tiepoint[-1]
                det_time_tiepoint.extend([arrival_time, arrival_time + max(tiny_time,det_time_1)])
                det_time_cume_tiepoint.extend([det_time_0, det_time_0 + det_time_1])

            # Process a characterization
            if is_char(obs):
                # for multi-mode char (Luvoir), obs may be a list - take the first
                char_info_1 = char_entries(obs)[0]
                n_slew = n_slew + 1
                slew_time = strip_units(char_info_1.get('slew_time', 0.0))
                char_time = strip_units(get_char_time(obs)) # in days
                # fuel use for slew
                #   ramp from arrival_time-slew_time to arrival_time
                #   max(...) ensures no instantaneous jump, because slew_time = 0 at start
                prior_time = slew_time_tiepoint[-1]
                slew_time_cume_0 = slew_time_cume_tiepoint[-1]
                slew_fuel_0 = slew_fuel_tiepoint[-1]
                slew_fuel = strip_units(char_info_1.get('slew_mass_used', 0.0))
                slew_time_tiepoint.extend([max(arrival_time - slew_time, prior_time+tiny_time), arrival_time])
                slew_fuel_tiepoint.extend([slew_fuel_0, slew_fuel_0 + slew_fuel])
                slew_time_cume_tiepoint.extend([slew_time_cume_0, slew_time_cume_0 + slew_time])
                # assert that this pair of tie points lies after the prior one
                # FIXME: should not happen (?)
                if (arrival_time - slew_time) < prior_time:
                    mismatch += 1
                #assert (arrival_time - slew_time) >= prior_time, 'slew time sequence mismatch'
                # fuel use for station-keeping
                #   ramp over course of observation
                #   max(...) ensures no instantaneous jump
                prior_time = sk_time_tiepoint[-1]
                #assert arrival_time >= prior_time, 'station-keeping time sequence mismatch'
                char_time_0 = char_time_cume_tiepoint[-1]
                sk_fuel_0 = sk_fuel_tiepoint[-1]
                # if the char_mass is not recorded, just use 0
                # (we keep track of char_time_cume + char_mass using the same tiepoints)
                sk_fuel = strip_units(char_info_1.get('char_mass_used', 0.0))
                sk_time_tiepoint.extend([arrival_time, arrival_time + max(tiny_time,char_time)])
                sk_fuel_tiepoint.extend([sk_fuel_0, sk_fuel_0 + sk_fuel])
                char_time_cume_tiepoint.extend([char_time_0, char_time_0 + char_time])

        # account for empty DRMs by adding a final tiepoint
        if len(slew_time_tiepoint) == 1:
            slew_time_tiepoint.append(ctx.bins.mission_time[-1])
            slew_fuel_tiepoint.append(0.0)
            slew_time_cume_tiepoint.append(0.0)
        if len(sk_time_tiepoint) == 1:
            sk_time_tiepoint.append(ctx.bins.mission_time[-1])
            sk_fuel_tiepoint.append(0.0)
            char_time_cume_tiepoint.append(0.0)
        if len(det_time_tiepoint) == 1:
            det_time_tiepoint.append(ctx.bins.mission_time[-1])
            det_time_cume_tiepoint.append(0.0)
        # extend to end of mission timeline - py 2.7.14 interp1d does not support fill values consistently
        final_time = ctx.bins.mission_time[-1]
        det_time_tiepoint.append(final_time) # i1
        slew_time_tiepoint.append(final_time) # i2, i4
        sk_time_tiepoint.append(final_time) # i3, i5
        det_time_cume_tiepoint.append(det_time_cume_tiepoint[-1]) # i1
        slew_time_cume_tiepoint.append(slew_time_cume_tiepoint[-1]) # i2
        char_time_cume_tiepoint.append(char_time_cume_tiepoint[-1]) # i3
        slew_fuel_tiepoint.append(slew_fuel_tiepoint[-1]) # i4
        sk_fuel_tiepoint.append(sk_fuel_tiepoint[-1]) # i5
        # i1: linear interpolator for time-spent-detecting
        det_time_interp_func = interp1d(det_time_tiepoint, det_time_cume_tiepoint)
        h_time_det = det_time_interp_func(ctx.bins.mission_time)
        # i2: linear interpolator for time-spent-slewing
        slew_time_interp_func = interp1d(slew_time_tiepoint, slew_time_cume_tiepoint)
        h_time_slew = slew_time_interp_func(ctx.bins.mission_time)
        # i3: linear interpolator for time-spent-characterizing
        char_time_interp_func = interp1d(sk_time_tiepoint, char_time_cume_tiepoint)
        h_time_char = char_time_interp_func(ctx.bins.mission_time)
        # i4: linear interpolator for slew fuel
        slew_fuel_interp_func = interp1d(slew_time_tiepoint, slew_fuel_tiepoint)
        h_time_fuel_slew = slew_fuel_interp_func(ctx.bins.mission_time)
        # i5: linear interpolator for station-keeping fuel
        sk_fuel_interp_func = interp1d(sk_time_tiepoint, sk_fuel_tiepoint)
        h_time_fuel_keep = sk_fuel_interp_func(ctx.bins.mission_time)
        # combined fuel use
        h_time_fuel_all = h_time_fuel_slew + h_time_fuel_keep
        # return value
        rv = {
            'h_time_det_cume':  h_time_det,
            'h_time_det_incr':  np.ediff1d(h_time_det, to_begin=0.0),
            'h_time_char_cume': h_time_char,
            'h_time_char_incr': np.ediff1d(h_time_char, to_begin=0.0),
            'h_time_slew_cume': h_time_slew,
            'h_time_slew_incr': np.ediff1d(h_time_slew, to_begin=0.0),
            'h_time_fuel_slew': h_time_fuel_slew,
            'h_time_fuel_keep': h_time_fuel_keep,
            'h_time_fuel_all':  h_time_fuel_all,
            }
        return rv
