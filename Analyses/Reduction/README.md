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

Then re-reduce. `make` sees that `config-reduce.json` changed, so this is enough:

```bash
make S=SCENARIO reduce
```

`make` does not track the code here, though. After editing an analysis
module, force the reduction with `make -B S=SCENARIO reduce-only`. Do the same
after deleting a `config-reduce.json`, since make only notices a file that is
newer, not one that is gone.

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

## Developing one

`make -B S=SCENARIO reduce-only` works, but each run of it reduces the whole ensemble
with every built-in analysis. (With `reduce` instead of `reduce-only`, `-B` also
re-reduces every parent directory, up to `sims/`.) While you develop an analysis, run the reducer
yourself, from the sandbox root. The command `make` runs is just
`util/reduce_drms.py sims/SCENARIO/drm`.

```bash
# 1. fast loop: only your analyses, a few DRMs, one process
util/reduce_drms.py --only-custom -j 1 sims/SCENARIO/drm/1*.pkl
# 2. the whole ensemble, still only your tables
util/reduce_drms.py --only-custom sims/SCENARIO/drm
# 3. the real thing: all tables, reduce-pool.json, and reduce-info.csv
make -B S=SCENARIO reduce-only        # = util/reduce_drms.py sims/SCENARIO/drm
```

- **`--only-custom`** runs only the analyses named in `config-reduce.json`.
  **`--only NAME`** (repeatable, wildcards allowed) runs chosen analyses,
  built-in or yours.
  - Either way, only those analyses' tables are written. `reduce-info.csv`,
    `reduce-pool.json` and the script/outspec copies are left alone, so
    the standard outputs, and make's view of the ensemble, stay as they were.
  - That makes it safe to reduce a subset of the DRMs, as in step 1. Without
    `--only`, a subset would overwrite the standard tables with
    partial-ensemble numbers.
  - To write somewhere else, add `-O /tmp/try/reduce-%s.%s`.
- **`-j 1`** runs in one process, so `breakpoint()` in your `analyze()` drops
  into the debugger.
- **`-D TYPE`** sets `ctx.debug` to `TYPE`, for your own debug prints.
- **Errors.** If `analyze()` raises, the reduction stops, writes nothing,
  and ends with the traceback and two lines that name the analysis, the DRM
  and your file and line:
  ```
  reduce_drms.py: Fatal: analysis ex failed on DRM sims/SCENARIO/drm/150988834.pkl
  reduce_drms.py: Fatal: KeyError: 'no_such_field' at Analyses/Reduction/reduce_ex.py:7
  ```
  A bad module or config (import error, bad `params`, a clashing table name)
  is caught before any DRM is loaded, also with a `Fatal:` line.
- `make` sees changes to `config-reduce.json`, but not to the code here,
  hence `-B` in step 3. `reduce-only` re-reduces just this ensemble; the parent
  directories' summaries catch up at the next plain `make ... reduce`.

To unit-test a module on a synthetic `SimContext`, see
`util/reduce_drm_tools/tests/test_registry.py`.
