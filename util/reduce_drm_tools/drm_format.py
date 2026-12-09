r'''drm_format.py: uniform access to the two ways a DRM records an observation

An EXOSIMS DRM is a list of observation dicts ("obs").  Two layouts occur:

* Starshade-style: detection and characterization fields sit in obs itself
  (obs['det_time'], obs['det_status'], obs['char_mode'], obs['char_time'], ...).
* Coronagraph-style (incl. multi-band, e.g. LUVOIR): detection fields are in
  obs['det_info'][0], and characterization fields are in obs['char_info'], a list
  with one entry per band, whose integration times add up (they run serially).
  Exception: if obs['char_parallel'] is set (by coroSchedulerFSM), the bands were
  observed at the same time, so their integration times overlap.

In both layouts, obs['star_ind'], obs['plan_inds'], and obs['arrival_time'] are
in obs itself.  The helpers here hide the difference.
'''

import astropy.units as u
import numpy as np

# bands we are collecting characterization info on (see char_within_band)
CHAR_BANDS = ['union', 'blue', 'red']


def is_det(obs):
    r'''Is this observation a detection?'''
    return ('det_time' in obs) or ('det_info' in obs)


def det_entry(obs):
    r'''The dict holding the detection fields (det_time, det_status, det_mode, ...).'''
    return obs['det_info'][0] if 'det_info' in obs else obs


def is_char(obs):
    r'''Is this observation a characterization?'''
    return ('char_mode' in obs) or ('char_info' in obs)


def char_entries(obs):
    r'''List of dicts holding per-band characterization fields (char_status, char_SNR, ...).

    For starshade-style DRMs, this is [obs].'''
    return obs['char_info'] if 'char_info' in obs else [obs]


def has_char_info(obs):
    r'''Does the observation have characterization info (char_time or char_info)?

    Subtly different from is_char(), which keys on char_mode; kept distinct
    because funnel_analysis() has always used this test.'''
    return ('char_time' in obs) or ('char_info' in obs)


def get_char_time(obs):
    r'''Characterization time of an observation.

    Some characterizations (with starshade) have an embedded char_time key, and
    others (coronagraph + filters) have a list of char_info's with a series of
    char_times, which must be added up since they occur serially -- unless the
    observation is flagged char_parallel, when they overlap and the longest counts.'''
    if 'char_time' in obs:
        # starshade char - has a unitary char_time key
        return obs['char_time']
    elif obs.get('char_parallel'):
        # bands observed simultaneously - integration windows overlap
        return max(cslice['char_time'] for cslice in obs['char_info'])
    else:
        # coronagraph-only char - sum integration windows
        return sum(cslice['char_time'] for cslice in obs['char_info'])


def get_char_status(obs):
    r'''Characterization status of an observation, per planet.

    Not yet used.'''
    if 'char_status' in obs:
        # starshade char - has a unitary char_status key
        # FIXME: is this the right place to find this key?  Is it not in char_info also?
        return obs['char_status']
    else:
        # coronagraph-only - get per-planet char status by combining channels
        # Each char status is a vector of -1, 0, +1 for each planet.
        # Planets are combined separately: 2 planets -> return a length-2 array.
        # There are 3x3 values to specify in combining 2 status values across
        # channels (wavelengths).  We combine according to these rules,
        # where s, s' are statuses {-1 (partial), 0 (fail), +1 (success)} --
        #   c(s,s) = s; c(s,s') = c(s',s); c(1, s) = 1; c(0, s) = s.
        # This turns out to be the same as the following:
        c = lambda s1, s2: np.sign(s1 + s2 + np.maximum(s1, s2))
        rv = 0.0 # start with the identity element
        for islice in obs['char_info']:
            rv = c(rv, islice['char_status'])
        return rv


def char_within_band(char, band):
    r'''Does a particular characterization (a char_entries() element) fall within the band?'''
    if band == 'union':
        return True
    if (band == 'blue') and (char['char_mode']['lam'] <= 600*u.nm):
        return True
    elif (band == 'red') and (char['char_mode']['lam'] > 600*u.nm):
        return True
    return False
