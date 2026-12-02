r'''example_hz_counts: an example per-scenario reduction analysis.

Counts the planets, within a box in planet radius and (luminosity-scaled)
semi-major axis, that are detected or characterized.  It writes two new
tables alongside the standard ones:

  reduce-hz-counts.csv        per month of mission time: how many in-box
                              planets were first detected / first characterized
  reduce-hz-counts-total.csv  one row: in-box planets detected / characterized
                              over the whole mission

To run it for a scenario, name it in that scenario's config-reduce.json:

  {
    "analyses": [
      {"module": "Analyses.Reduction.example_hz_counts",
       "params": {"Rp_lo": 0.8, "Rp_hi": 1.4, "sma_lo": 0.95, "sma_hi": 1.67}}
      ]
  }

and re-reduce with "make -B S=SCENARIO reduce".  See README.md here.
'''

import numpy as np

# NB: import the framework as reduce_drm_tools (util/ is on the path when
# reduce_drms.py runs), never as util.reduce_drm_tools
from reduce_drm_tools import bins as B
from reduce_drm_tools.framework import Analysis, Flavor, TableSpec
from reduce_drm_tools.drm_format import is_det, det_entry, is_char, get_char_status
from reduce_drm_tools.utils import strip_units


class HZCountAnalysis(Analysis):
    r'''In-box planets detected and characterized, over mission time and in total.

    Parameters (all optional, from "params" in config-reduce.json):
      Rp_lo, Rp_hi:    planet radius range [Earth radii]
      sma_lo, sma_hi:  semi-major axis range, scaled by sqrt(L) [AU]'''
    # the analysis name: a namespace for its results, unique across all analyses
    name = 'hz_counts'
    # the tables it writes: new names only, not any built-in table.
    # The keys select results by fnmatch pattern.
    tables = [
        TableSpec('hz-counts', Flavor.BINNED, keys=['h_hzc_*'],
                  bin_columns=B.mission_time_columns),
        TableSpec('hz-counts-total', Flavor.SCALAR, keys=['hzc_*']),
        ]

    def __init__(self, Rp_lo=0.8, Rp_hi=1.4, sma_lo=0.95, sma_hi=1.67):
        self.Rp_lo, self.Rp_hi = Rp_lo, Rp_hi
        self.sma_lo, self.sma_hi = sma_lo, sma_hi

    def in_box(self, ctx, pinds):
        r'''Boolean array: which of the planets pinds lie in the box.'''
        pinds = np.asarray(pinds, dtype=int)
        Rp = strip_units(ctx.spc['Rp'][pinds])                    # [R_earth]
        L = ctx.spc['L'][ctx.spc['plan2star'][pinds]]             # [L_sun]
        sma = strip_units(ctx.spc['a'][pinds]) / np.sqrt(L)       # [AU]
        return ((self.Rp_lo <= Rp) & (Rp <= self.Rp_hi) &
                (self.sma_lo <= sma) & (sma <= self.sma_hi))

    def analyze(self, ctx):
        r'''One DRM -> dict of results.  Result keys share one namespace with
        all other analyses, so they carry an "hzc" prefix.'''
        t_det, t_char = [], []       # arrival times of first det/char, per in-box planet
        seen_det, seen_char = set(), set()
        for obs in ctx.drm:
            pinds = np.array(obs['plan_inds'], dtype=int)
            if len(pinds) == 0:
                continue
            t = strip_units(obs['arrival_time'])  # [day]
            box = self.in_box(ctx, pinds)
            if is_det(obs):
                ok = np.array(det_entry(obs)['det_status']) == 1
                for p in pinds[ok & box]:
                    if p not in seen_det:
                        seen_det.add(p)
                        t_det.append(t)
            if is_char(obs):
                ok = np.atleast_1d(get_char_status(obs)) == 1
                for p in pinds[ok & box]:
                    if p not in seen_char:
                        seen_char.add(p)
                        t_char.append(t)
        edges = ctx.bins.mission_time
        return {
            # vectors, one entry per month: summarized per bin across the ensemble
            'h_hzc_det_uniq':  np.histogram(t_det, edges)[0],
            'h_hzc_char_uniq': np.histogram(t_char, edges)[0],
            # scalars
            'hzc_det_uniq':  len(seen_det),
            'hzc_char_uniq': len(seen_char),
            }
