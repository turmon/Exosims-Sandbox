# Analysis Modules for reduce_drms.py

Location for additional reduction modules, importable by `reduce_drms.py`.

These are *per-scenario analyses*. Every reduction runs the built-in analyses
(see `util/reduce_drm_tools/README.md`). A per-scenario analysis runs only for
the scenarios whose `config-reduce.json` names it. Each one writes one or more
extra tables, `sims/SCENARIO/reduce-NAME.csv`, alongside the standard tables,
and leaves the standard tables unchanged.

This directory is tracked in git, unlike the rest of `Analyses/`.

## Using one

In the scenario's `config-reduce.json` (in `sims/SCENARIO/`, or one level up
in a `.fam` or `.exp` directory to cover all its scenarios), list the
analyses under `analyses`:

```json
{
  "analyses": [
    {"module": "Analyses.Reduction.example_hz_counts",
     "params": {"Rp_lo": 0.8, "Rp_hi": 1.4, "sma_lo": 0.95, "sma_hi": 1.67}}
    ]
}
```

Each entry is either a string or a mapping:

| Form                                       | Meaning                                          |
|--------------------------------------------|--------------------------------------------------|
| `"Analyses.Reduction.NAME"`                | The one `Analysis` subclass in `NAME.py`          |
| `"Analyses.Reduction.NAME:Class"`          | A named class, for a module that defines several   |
| `{"module": ..., "class": ..., "params": {...}}` | The same, with constructor keyword arguments; `class` and `params` are optional |

The module path is an import path from the sandbox root, which is the directory
where `make` runs and that holds `sims/`. Any importable module will do;
`Analyses/Reduction/` is the convention. Keys starting with `_` are comments.

Then re-reduce. `make` does not track `config-reduce.json` or the code here,
so force the reduction:

```bash
make -B S=SCENARIO reduce
```

The log names each per-scenario analysis it loaded, and that analysis's tables:

```
reduce_drms.py: Per-scenario analysis hz_counts (Analyses.Reduction.example_hz_counts): tables hz-counts, hz-counts-total
```

The analyses are checked once, before any DRM is loaded. A problem stops the
reduction with a `Fatal:` message and writes nothing. Possible problems:

- a module that will not import, or a class that is missing;
- bad `params`;
- an analysis name used twice;
- a table name that belongs to a built-in table.

To show a scalar result in `reduce-info.csv` (and from there in the
experiment-level tables), use `reduce_info_extras`, which works for any result:

```json
  "reduce_info_extras": {"hz_det": "hzc_det_uniq_mean"}
```

The new CSVs are not plotted until a plot that reads them is added to the
gallery (`util/plot_drm_gallery/`).

## Writing one

A module defines a subclass of `reduce_drm_tools.framework.Analysis`.
`example_hz_counts.py` is a complete example. In outline:

```python
import numpy as np
from reduce_drm_tools import bins as B
from reduce_drm_tools.framework import Analysis, Flavor, TableSpec

class MyAnalysis(Analysis):
    name = 'my_analysis'                  # unique among all analyses
    tables = [                            # the tables it writes: reduce-NAME.csv
        TableSpec('my-time', Flavor.BINNED, keys=['h_my_*'],
                  bin_columns=B.mission_time_columns),
        TableSpec('my-total', Flavor.SCALAR, keys=['my_*']),
        ]

    def __init__(self, threshold=1.0):    # "params" arrive here
        self.threshold = threshold

    def analyze(self, ctx):               # one DRM -> dict of results
        ...
        return {'h_my_count': np.histogram(times, ctx.bins.mission_time)[0],
                'my_count': len(times)}
```

- **`analyze(ctx)`** runs once per DRM, in a worker process. `ctx` holds:
  - `ctx.drm`, a list of observation dicts (`reduce_drm_tools.drm_format`
    hides the difference between the starshade and coronagraph layouts);
  - `ctx.spc`, the star-planet configuration (`Rp`, `a`, `L`, `plan2star`,
    `Name`, ...);
  - `ctx.Nstar`, `ctx.bins` (bin edges, e.g. `ctx.bins.mission_time` in days),
    `ctx.sim_info`, and `ctx.name`.
- **Results** are scalars or numpy arrays. Across the ensemble, each one becomes
  `KEY_mean`, `KEY_std`, `KEY_sem`, `KEY_nEns` (and `KEY_q25/q50/q75`). A
  result can also be a list of dicts, for a `LIST` table, which is concatenated
  across the ensemble and written gzipped.
- **Tables**: `BINNED` tables have one row per bin, with leading bin columns
  from a function in `reduce_drm_tools/bins.py`. `SCALAR` tables have one row.
  `keys` are `fnmatch` patterns selecting the results that become columns.
  - Table names must be new. A built-in name (`times`, `earth`, ...) or a
    reserved one (`info`, `pool`, `script`, `outspec`, `skip`) is an error.
  - Two per-scenario analyses may share a new table if they agree on its shape.
- **Result keys share one namespace** with every other analysis, because they all
  go into `reduce-pool.json`. Prefix them (the example uses `hzc_`).
  A clash stops the reduction at the end.
- **Imports**: write `from reduce_drm_tools... import ...`, never
  `from util.reduce_drm_tools...`. The second form loads a second copy of the
  framework, and the class is then rejected as "not an Analysis subclass".

To try a module without editing a scenario, run it on a synthetic or real
`SimContext` as `util/reduce_drm_tools/tests/test_registry.py` does. Or
reduce a copy of a few DRMs from the sandbox root:

```bash
util/reduce_drms.py -s sims/SCENARIO/reduce-script.json /tmp/COPY/ENS/drm
```

Here `/tmp/COPY/ENS/` holds `drm/`, `spc/`, (optionally) `log/outspec/`, and
a `config-reduce.json`.
