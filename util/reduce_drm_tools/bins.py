r'''bins.py: the fixed binnings used by the DRM reductions

A ReductionBins instance holds every bin-boundary array (and bin-related constant)
that the reductions use, so they need not be module globals.  The time axes depend
on the mission length, so the instance is made from the simulation info:

    bins = ReductionBins.from_sim_info(sim_info)

The object is plain data (numpy arrays and numbers), so it pickles, and is handed
to each worker process along with the other arguments.  Replaces the former
MISSION_TIME_BINS, etc., globals in reduce_drms.py and their UPDATE_GLOBALS().
'''

from collections import OrderedDict
from dataclasses import dataclass, field

import numpy as np

from .PlanetBins import RpLBins
from .utils import np_force_string, strip_units

# Exosims default mission length, used when the script does not say [years]
DEFAULT_MISSION_LIFE = 5.0


def _duration_bins(stop, step):
    r'''Event-duration bins, plus a catch-all final bin for long outliers.

    The duration histograms are normalized to integrate to unity, so the extra
    bin catches the outliers to make the normalization correct.  The extra bin
    is not output (see event_analysis).'''
    return np.concatenate((np.arange(0.0, stop, step), [1e4]))


@dataclass
class ReductionBins:
    r'''Bin boundaries for the reductions.  Times are in days.'''

    # mission length this binning was made for [years]
    mission_life: float = DEFAULT_MISSION_LIFE

    # Temporal binning of mission elapsed time: monthly bins
    # (yield, visit, time-usage, fuel, and delta-v histograms)
    mission_time: np.ndarray = None

    # Temporal binning of promotion candidates.  Covers <= 80% utilization of
    # the mission; it is in units of instrument (detector) time.
    promotion_time: np.ndarray = None

    # Temporal binning of event (slew, char, det) durations, at 3 resolutions,
    # each with a catch-all final bin.  All have the same length.
    duration_b0: np.ndarray = field(default_factory=lambda: _duration_bins(62.0, 2.0))
    duration_b1: np.ndarray = field(default_factory=lambda: _duration_bins(31.0, 1.0))
    duration_b2: np.ndarray = field(default_factory=lambda: _duration_bins(1.26, 1.0/24.0))

    # Binning for Earth-char counts
    #   size is: "anticipated upper bound on number of Earth chars/mission"
    earth_char_count: np.ndarray = field(default_factory=lambda: np.arange(0.0, 61.0, 1.0))

    # Number of bins in slew/char/det count histograms (bins are integers
    # 0..event_count_nbins-1); "anticipated upper bound on detections/mission"
    event_count_nbins: int = 2000

    # Promotion planet-count histograms: taken at two times T1 and T2, given as
    # indexes (month numbers) into mission_time (mission clock time); the
    # histograms go up to promotion_phist_nbins planets
    promotion_phist_t1_inx: int = 24
    promotion_phist_t2_inx: int = 36
    promotion_phist_nbins: int = 40
    promotion_phist: np.ndarray = None

    # Star-visit counts: number of stars visited 0, 1, ..., N times, with the
    # last bin also holding everything above it (see summarize_revisits)
    visit_count: np.ndarray = field(default_factory=lambda: np.arange(25 + 1))

    def __post_init__(self):
        life = self.mission_life
        if self.mission_time is None:
            self.mission_time = np.arange(0.0, 366*life, 30.5)
        if self.promotion_time is None:
            self.promotion_time = np.arange(0.0, 366*life*0.80, 30.5)
        if self.promotion_phist is None:
            self.promotion_phist = np.arange(self.promotion_phist_nbins + 1)
        assert len(self.duration_b1) == len(self.duration_b2), 'Bins must be of same length (B1/B2)'
        assert len(self.duration_b0) == len(self.duration_b1), 'Bins must be of same length (B0/B1)'

    @classmethod
    def from_sim_info(cls, sim_info):
        r'''Bins for the simulation described by sim_info (which may be None).'''
        life = (sim_info or {}).get('missionLife', DEFAULT_MISSION_LIFE)
        return cls(mission_life=life)


########################################
###
###  Bin columns for the output tables
###
########################################

# Each function below gives the leading ("bin") columns of one or more output
# tables, as an ordered dict mapping column name -> array, one entry per row.
# They take an EnsembleInfo (see framework.py), for its .bins and, for the
# star table, its .spc.  An output table names one of these as its bin_columns;
# tables that share a function (e.g., the mission-time tables) share a row axis.

def _lo_hi(prefix, lo, hi):
    return OrderedDict([(prefix + '_lo', lo), (prefix + '_hi', hi)])


def mission_time_columns(env):
    r'''Monthly mission-time bins (times, yield-time, visit-time tables).'''
    t = env.bins.mission_time
    return _lo_hi('h_det_time', t[:-1], t[1:])


def duration_columns(env):
    r'''Event-duration bins, 3 resolutions, without the catch-all bin (events table).'''
    rv = OrderedDict()
    for name in ('b0', 'b1', 'b2'):
        t = getattr(env.bins, 'duration_' + name)
        rv.update(_lo_hi(f'h_event_{name}_duration', t[:-2], t[1:-1]))
    return rv


def event_count_columns(env):
    r'''Integer event-count bins (event-counts table).'''
    n = np.arange(env.bins.event_count_nbins)
    return _lo_hi('h_event_count', n, n + 1)


def promotion_time_columns(env):
    r'''Instrument-time bins (promote table).'''
    t = env.bins.promotion_time
    return _lo_hi('h_promo_time', t[:-1], t[1:])


def promotion_phist_columns(env):
    r'''Planet-count bins (promote-hist table).'''
    t = env.bins.promotion_phist
    return _lo_hi('h_phist_count', t[:-1], t[1:])


def earth_char_count_columns(env):
    r'''Earth-char count bins (earth-char-count table).'''
    t = env.bins.earth_char_count
    return _lo_hi('h_earth_char_count', t[:-1], t[1:])


def visit_count_columns(env):
    r'''Visit-count bins (visits table): the lower bin boundaries.'''
    return OrderedDict([('h_visit_bins', env.bins.visit_count[:-1])])


def radlum_columns(env):
    r'''Planet radius/luminosity bin boundaries, one row per Rp/L bin (radlum table).'''
    binner = RpLBins()
    return OrderedDict([
        ('h_Rp_lo', binner.Rp_lo.ravel()),
        ('h_Rp_hi', binner.Rp_hi.ravel()),
        ('h_L_lo',  binner.L_lo.ravel()),
        ('h_L_hi',  binner.L_hi.ravel()),
        ])


def star_columns(env):
    r'''Target-star index and properties, one row per star (star-target table).'''
    star_attrs = [('Name', 'star_Name', np_force_string),
                  ('L',    'star_L',    strip_units),
                  ('dist', 'star_dist', strip_units),
                  ('Spec', 'star_Spec', np_force_string)]
    rv = OrderedDict([('star_sInd', np.arange(env.Nstar))])
    for attr_old, attr_new, converter in star_attrs:
        rv[attr_new] = converter(env.spc[attr_old]) if env.n_drm > 0 else []
    return rv
