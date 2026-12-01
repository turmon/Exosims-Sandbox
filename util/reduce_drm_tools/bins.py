r'''bins.py: the fixed binnings used by the DRM reductions

A ReductionBins instance holds every bin-boundary array (and bin-related constant)
that the reductions use, so they need not be module globals.  The time axes depend
on the mission length, so the instance is made from the simulation info:

    bins = ReductionBins.from_sim_info(sim_info)

The object is plain data (numpy arrays and numbers), so it pickles, and is handed
to each worker process along with the other arguments.  Replaces the former
MISSION_TIME_BINS, etc., globals in reduce_drms.py and their UPDATE_GLOBALS().
'''

from dataclasses import dataclass, field

import numpy as np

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
