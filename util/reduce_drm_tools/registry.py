r'''registry.py: the analyses run by reduce_drms.py, in order

build_analyses() returns fresh Analysis instances.  It is called in each worker
process, as well as in the parent, so that analyses are never pickled -- only
the reduction configuration that selects them.

To add an analysis: write it as a module in analyses/, and add one line below.
'''

import fnmatch

from . import bins as B
from .framework import Analysis, Flavor, TableSpec, QUANTILE_STATS

F = Flavor


class LegacyAnalysis(Analysis):
    r'''Adapter: an analysis still implemented as a SimulationRun method.

    The method returns a dict holding, for each key family X it computes,
    a list of result keys under '_X_keys'.  The adapter passes on exactly
    those results, plus any matching the extra patterns, and drops the rest.
    Transitional: each is replaced by a module in analyses/.'''
    def __init__(self, name, method, families, tables, extra=(), transform=None):
        self.name = name
        self.method = method
        self.families = families
        self.tables = tables
        self.extra = extra
        self.transform = transform

    def analyze(self, ctx):
        rv = getattr(ctx, self.method)()
        keys = set()
        for fam in self.families:
            keys.update(rv.get(f'_{fam}_keys', []))
        for pat in self.extra:
            keys.update(k for k in fnmatch.filter(rv.keys(), pat) if not k.startswith('_'))
        out = {k: rv[k] for k in keys}
        if self.transform:
            out = self.transform(rv, out)
        return out


def _yield_transform(rv, out):
    r'''Unique dets/chars: sets of planet indexes -> their sizes, averaged as usual.'''
    for k in ('dets_unique', 'chars_unique', 'chars_strict'):
        out[k] = len(rv[k])
    return out


def build_analyses(reduce_config=None):
    r'''The ordered list of analyses to run.

    reduce_config (the config-reduce.json contents) is accepted for the
    benefit of later per-scenario analyses; it is not yet used.'''
    bands = ('*_union', '*_blue', '*_red')
    return [
        LegacyAnalysis('yield', 'yield_analysis', ('radlum', 'earth'),
            extra=('h_earth_*',) + bands,
            transform=_yield_transform,
            tables=[
                TableSpec('earth', F.SCALAR, keys=['exoE_*'], stats=QUANTILE_STATS),
                TableSpec('radlum', F.BINNED, keys=['h_RpL_*'], stats=QUANTILE_STATS,
                          bin_columns=B.radlum_columns),
                TableSpec('earth-char-count', F.BINNED, keys=['h_earth_*'],
                          bin_columns=B.earth_char_count_columns),
                ]),
        LegacyAnalysis('yield_time', 'yield_time_analysis', ('yield_time', 'target_depletion'),
            tables=[
                TableSpec('yield-time', F.BINNED, keys=['h_time_*'],
                          bin_columns=B.mission_time_columns),
                TableSpec('target-depletion', F.SCALAR, keys=['tdep_*']),
                ]),
        LegacyAnalysis('resources', 'resource_analysis', ('resource_analysis',),
            tables=[TableSpec('times', F.BINNED, bin_columns=B.mission_time_columns)]),
        LegacyAnalysis('delta_v', 'delta_v_analysis', ('delta_v',),
            tables=[TableSpec('times', F.BINNED, bin_columns=B.mission_time_columns)]),
        LegacyAnalysis('visit_time', 'visit_time_analysis', ('visit_time',),
            tables=[TableSpec('visit-time', F.BINNED, bin_columns=B.mission_time_columns)]),
        LegacyAnalysis('revisits', 'summarize_revisits', ('summarize_revisits',),
            tables=[TableSpec('visits', F.BINNED, stats=QUANTILE_STATS,
                              bin_columns=B.visit_count_columns)]),
        LegacyAnalysis('per_star_yield', 'per_star_yield', ('per_star_yield',),
            tables=[TableSpec('star-target', F.BINNED, bin_columns=B.star_columns)]),
        LegacyAnalysis('planet_pop', 'per_planet_yield', ('planet_pop',),
            tables=[TableSpec('planet-population', F.LIST, keys=['planet_pop_list'])]),
        LegacyAnalysis('events', 'event_analysis', ('event_analysis',),
            tables=[TableSpec('events', F.BINNED, stats=QUANTILE_STATS,
                              bin_columns=B.duration_columns)]),
        LegacyAnalysis('event_counts', 'count_events', ('event_count',),
            tables=[TableSpec('event-counts', F.BINNED, bin_columns=B.event_count_columns)]),
        LegacyAnalysis('promotion', 'promotion_analysis', ('promo_count', 'promo_phist'),
            tables=[
                TableSpec('promote', F.BINNED, keys=['h_promo_*'], stats=QUANTILE_STATS,
                          bin_columns=B.promotion_time_columns),
                TableSpec('promote-hist', F.BINNED, keys=['h_phist_*'], stats=('mean',),
                          bin_columns=B.promotion_phist_columns),
                ]),
        LegacyAnalysis('per_star_promotion', 'per_star_promotion', ('per_star_promotion',),
            tables=[TableSpec('star-target', F.BINNED, bin_columns=B.star_columns)]),
        LegacyAnalysis('funnel', 'funnel_analysis', ('funnel', 'earth_char'),
            tables=[
                TableSpec('funnel', F.SCALAR, keys=['funnel_*']),
                TableSpec('earth-char-list', F.LIST, keys=['earth_char_list']),
                ]),
        LegacyAnalysis('det_funnel', 'det_funnel_analysis', ('detfunnel',),
            tables=[TableSpec('det-funnel', F.SCALAR)]),
        ]
