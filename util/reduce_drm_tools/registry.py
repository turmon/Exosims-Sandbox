r'''registry.py: the analyses run by reduce_drms.py, in order

build_analyses() returns fresh Analysis instances.  It is called in each worker
process, as well as in the parent, so that analyses are never pickled -- only
the reduction configuration that selects them.

To add a built-in analysis: write it as a module in drm_analyses/ (an Analysis
subclass, declaring the output tables it feeds), and add one line to
builtin_analyses() below.

Per-scenario analyses are named instead in the "analyses" list of the
scenario's config-reduce.json, by import path from the sandbox root (by
convention, Analyses/Reduction/NAME.py, imported as Analyses.Reduction.NAME):

    "analyses": [
        "Analyses.Reduction.hz_counts",
        "Analyses.Reduction.multi:FirstAnalysis",
        {"module": "Analyses.Reduction.hz_counts", "class": "HZCountAnalysis",
         "params": {"Rp_hi": 1.5}}
        ]

They run after the built-in analyses, and may only write tables of their own
(see validate_analyses).  A per-scenario module must import the framework as
reduce_drm_tools (e.g., "from reduce_drm_tools.framework import Analysis"),
never as util.reduce_drm_tools: that would load a second copy of the package,
whose Analysis class is not the one checked for here.
'''

import fnmatch
import importlib
import inspect
import os
import sys

from .framework import Analysis
from .drm_analyses import (
    delta_v, det_funnel, event_counts, events, funnel, per_star_promotion,
    per_star_yield, planet_pop, promotion, resources, revisits, visit_time,
    yield_rpl, yield_time)

# the config-reduce.json key listing per-scenario analyses
CONFIG_KEY = 'analyses'

# table names that reduce_drms.py writes itself (reduce-NAME.*)
RESERVED_TABLES = frozenset(('info', 'pool', 'script', 'outspec', 'skip'))


def builtin_analyses():
    r'''The ordered list of built-in analyses, run for every scenario.'''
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


def build_analyses(reduce_config=None, only=None):
    r'''The ordered list of analyses to run: built-in, then per-scenario.

    reduce_config is the config-reduce.json contents (a dict), or None.
    only, if given, is a collection of analysis names: just those are
    returned (see select_names, which resolves reduce_drms.py --only).'''
    analyses = builtin_analyses() + custom_analyses(reduce_config)
    if only is not None:
        analyses = [a for a in analyses if a.name in only]
    return analyses


def select_names(analyses, patterns=(), custom=False, n_builtin=None):
    r'''The names of the analyses chosen by fnmatch patterns over their names,
    and, if custom, all per-scenario analyses (those after the first n_builtin),
    in run order.  A pattern matching no analysis is a ValueError.'''
    if n_builtin is None:
        n_builtin = len(builtin_analyses())
    names = [a.name for a in analyses]
    chosen = set(names[n_builtin:]) if custom else set()
    for pat in patterns:
        hits = fnmatch.filter(names, pat)
        if not hits:
            raise ValueError(f'--only {pat}: matches no analysis (have: {", ".join(names)})')
        chosen.update(hits)
    if custom and len(names) == n_builtin:
        raise ValueError(f'--only-custom: no per-scenario analyses (no "{CONFIG_KEY}" in the config)')
    return [n for n in names if n in chosen]


def parse_entry(entry):
    r'''One "analyses" entry -> (module, class name or None, params dict).'''
    if isinstance(entry, str):
        module, _, cls = entry.partition(':')
        params = {}
    elif isinstance(entry, dict):
        unknown = [k for k in entry if not k.startswith('_')
                   and k not in ('module', 'class', 'params')]
        if unknown:
            raise ValueError(f'Analysis entry {entry!r}: unknown key(s) {", ".join(unknown)}')
        module = entry.get('module', '')
        if not isinstance(module, str):
            raise ValueError(f'Analysis entry {entry!r}: "module" must be a string')
        module, _, cls = module.partition(':')
        cls = entry.get('class', cls)
        params = entry.get('params', {})
        if not isinstance(params, dict):
            raise ValueError(f'Analysis entry {entry!r}: "params" must be a mapping')
    else:
        raise ValueError(f'Analysis entry {entry!r}: must be a string or a mapping')
    if not module:
        raise ValueError(f'Analysis entry {entry!r}: no module given')
    return module, (cls or None), params


def find_class(mod, cls_name):
    r'''The Analysis subclass to use from module mod: the named one, or else
    the only one defined in mod itself.'''
    if cls_name:
        cls = getattr(mod, cls_name, None)
        if cls is None:
            raise ValueError(f'Module {mod.__name__} has no class {cls_name}')
    else:
        cands = [c for _, c in inspect.getmembers(mod, inspect.isclass)
                 if c.__module__ == mod.__name__ and issubclass(c, Analysis)]
        if len(cands) != 1:
            found = ', '.join(c.__name__ for c in cands) or 'none'
            raise ValueError(f'Module {mod.__name__}: need exactly one Analysis subclass '
                             f'(found: {found}); name one with "class" or "module:Class"')
        cls = cands[0]
    if not (inspect.isclass(cls) and issubclass(cls, Analysis)):
        raise ValueError(f'{mod.__name__}.{getattr(cls, "__name__", cls_name)} is not an Analysis subclass '
                         '(import the framework as reduce_drm_tools.framework, not util.reduce_drm_tools...)')
    return cls


def custom_analyses(reduce_config):
    r'''The per-scenario analyses named in reduce_config["analyses"], instantiated.

    Modules are imported by dotted path from the sandbox root (the current
    directory).  Imports are cached in sys.modules, so calling this once per
    DRM is cheap.'''
    entries = (reduce_config or {}).get(CONFIG_KEY, [])
    if not isinstance(entries, list):
        raise ValueError(f'config "{CONFIG_KEY}" must be a list')
    if not entries:
        return []
    # the sandbox root; also needed in spawned workers, hence done here
    root = os.getcwd()
    if root not in sys.path:
        sys.path.append(root)
    rv = []
    for entry in entries:
        module, cls_name, params = parse_entry(entry)
        try:
            mod = importlib.import_module(module)
        except ImportError as e:
            raise ValueError(f'Could not import analysis module {module} (from {root}): {e}') from e
        cls = find_class(mod, cls_name)
        try:
            rv.append(cls(**params))
        except TypeError as e:
            raise ValueError(f'Could not construct {module}.{cls.__name__} with params {params}: {e}') from e
    return rv


def validate_analyses(analyses, n_builtin=None):
    r'''Check a build_analyses() list; raise ValueError on the first problem.

    The first n_builtin analyses (default: as many as builtin_analyses() has)
    are the built-in ones.  Checks: analysis names are unique; per-scenario
    analyses write only tables of their own (not a built-in or reserved table
    name); table names are usable in a filename.'''
    if n_builtin is None:
        n_builtin = len(builtin_analyses())
    seen = set()
    for a in analyses:
        if not a.name:
            raise ValueError(f'Analysis {type(a).__name__} has no name')
        if a.name in seen:
            raise ValueError(f'Duplicate analysis name {a.name!r}')
        seen.add(a.name)
    builtin_tables = {spec.name for a in analyses[:n_builtin] for spec in a.tables}
    for a in analyses[n_builtin:]:
        for spec in a.tables:
            if not spec.name or '/' in spec.name or spec.name.startswith('.'):
                raise ValueError(f'Analysis {a.name}: bad table name {spec.name!r}')
            if spec.name in builtin_tables or spec.name in RESERVED_TABLES:
                raise ValueError(f'Analysis {a.name}: table {spec.name!r} is a built-in table; '
                                 'per-scenario analyses must write tables of their own')
