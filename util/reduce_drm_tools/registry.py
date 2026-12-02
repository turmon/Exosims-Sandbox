r'''registry.py: the analyses run by reduce_drms.py, in order

build_analyses() returns fresh Analysis instances.  It is called in each worker
process, as well as in the parent, so that analyses are never pickled -- only
the reduction configuration that selects them.

To add an analysis: write it as a module in drm_analyses/ (an Analysis
subclass, declaring the output tables it feeds), and add one line below.
'''

from .drm_analyses import (
    delta_v, det_funnel, event_counts, events, funnel, per_star_promotion,
    per_star_yield, planet_pop, promotion, resources, revisits, visit_time,
    yield_rpl, yield_time)


def build_analyses(reduce_config=None):
    r'''The ordered list of analyses to run.

    reduce_config (the config-reduce.json contents) is accepted for the
    benefit of later per-scenario analyses; it is not yet used.'''
    return [
        yield_rpl.YieldAnalysis(),
        yield_time.YieldTimeAnalysis(),
        resources.ResourceAnalysis(),
        delta_v.DeltaVAnalysis(),
        visit_time.VisitTimeAnalysis(),
        revisits.RevisitAnalysis(),
        per_star_yield.PerStarYieldAnalysis(),
        planet_pop.PlanetPopAnalysis(),
        events.EventAnalysis(),
        event_counts.EventCountAnalysis(),
        promotion.PromotionAnalysis(),
        per_star_promotion.PerStarPromotionAnalysis(),
        funnel.FunnelAnalysis(),
        det_funnel.DetFunnelAnalysis(),
        ]
