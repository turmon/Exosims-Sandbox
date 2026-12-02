# Reduce DRM Tools -- Components for data reduction

A registry-driven, modular system for reducing EXOSIMS DRM ensembles.
`util/reduce_drms.py` is the driver; this package holds the analyses and
the machinery that summarizes and writes their results.

## Architecture

### Directory Layout

```
util/reduce_drm_tools/
  __init__.py               Package init
  framework.py              Analysis, TableSpec, SimContext; accumulate(), write_tables()
  registry.py               build_analyses(): the analyses run, in order (built-in, then per-scenario)
  drm_analyses/             One module per analysis (an Analysis subclass)
  bins.py                   ReductionBins (bin boundaries); bin columns of the tables
  drm_format.py             Reading det/char fields from either DRM layout
  utils.py                  Config-file loading, unit stripping, DRM spec-file lookup
  PlanetBins.py             RpLBins: numeric planet binning, is_earthlike()
  PlanetNames.py            PlanetNames: display names for the earthlike class
  tests/                    Unit tests (stdlib unittest)
```

The driver lives one level up:

```
util/reduce_drms.py    Argument handling, DRM loading in worker processes, output
```

### Data Flow

1. `EXOSIMS` produces "drm" files: `sims/SCENARIO/drm/NNN.pkl`, with
   matching `sims/SCENARIO/spc/NNN.spc`
2. **Map**: each DRM and its SPC are loaded into a `SimContext`, and every
   registered analysis turns it into a dict of results (histograms, counts,
   per-star vectors, or lists of records)
3. **Reduce**: `accumulate()` gathers each result across the ensemble and
   finds its statistics: `_mean`, `_std`, `_sem`, `_nEns`, `_q25`, `_q50`,
   `_q75`; lists of records are concatenated instead
4. **Write**: `write_tables()` writes each output table that the analyses
   declare: `sims/SCENARIO/reduce-NAME.csv` (list tables: `.csv.gz`).  Then
   `reduce-pool.json` (every statistic and bin column, in one flat dict;
   with `--pool-full`, also the lists of records), and last,
   `reduce-info.csv` (the make target)

Step 2 runs in separate processes using `multiprocessing`, because file
loads are much faster when done in parallel.  Analyses are constructed in
each worker by `build_analyses()`, never pickled.

The file-naming convention uses printf-style templates with two `%s` slots:

- **Destination template**: `src_tmpl % (TYPE, "csv")` -- e.g.,
  `"sims/scenario/reduce-%s.%s" % ("times", "csv")`
  yields `sims/scenario/reduce-times.csv`


### Analyses and Output Tables

An analysis is a subclass of `framework.Analysis`, in its own module under
`drm_analyses/`, with:

| Attribute / method   | Meaning                                                        |
|----------------------|----------------------------------------------------------------|
| `name`               | Namespace for its results, e.g. `'yield_time'`                 |
| `tables`             | List of `TableSpec`: the output tables it feeds                |
| `analyze(ctx)`       | One DRM -> dict of results (scalars, arrays, or lists of dicts)|
| `null_value(key, v)` | Optional: fill for a result absent from some DRMs (default: 0, or NaN for SNRs) |

`ctx` is a `framework.SimContext`: `ctx.drm`, `ctx.spc`, `ctx.Nstar`,
`ctx.sim_info`, `ctx.bins` (a `ReductionBins`), `ctx.name`, `ctx.debug`,
`ctx.verbosity`, and `ctx.ensemble_number()`.

A `TableSpec` describes one output CSV:

| Field         | Meaning                                                              |
|---------------|----------------------------------------------------------------------|
| `name`        | Table name: written to `reduce-NAME.csv`                              |
| `flavor`      | `BINNED` (row per bin), `SCALAR` (one row), or `LIST` (row per record, gzipped) |
| `keys`        | `fnmatch` patterns over the analysis's result keys, in column order (default `'*'`) |
| `bin_columns` | `BINNED` only: function giving the leading columns (and row count); see `bins.py` |
| `stats`       | Statistics written per key (default `mean, std, sem, nEns`)           |

Two analyses may feed one table by declaring a `TableSpec` of the same name;
they must agree on its flavor and bin columns.

Current analyses (in `registry.py` order) and the tables they feed:

| Analysis             | Module                  | Tables                                  |
|----------------------|-------------------------|-----------------------------------------|
| `yield`              | `yield_rpl.py`          | earth, radlum, earth-char-count         |
| `yield_time`         | `yield_time.py`         | yield-time, target-depletion            |
| `resources`          | `resources.py`          | times                                   |
| `delta_v`            | `delta_v.py`            | times                                   |
| `visit_time`         | `visit_time.py`         | visit-time                              |
| `revisits`           | `revisits.py`           | visits                                  |
| `per_star_yield`     | `per_star_yield.py`     | star-target                             |
| `planet_pop`         | `planet_pop.py`         | planet-population (list)                |
| `events`             | `events.py`             | events                                  |
| `event_counts`       | `event_counts.py`       | event-counts                            |
| `promotion`          | `promotion.py`          | promote, promote-hist                   |
| `per_star_promotion` | `per_star_promotion.py` | star-target                             |
| `funnel`             | `funnel.py`             | funnel, earth-char-list (list)          |
| `det_funnel`         | `det_funnel.py`         | det-funnel                              |

#### Adding an analysis

1. Write `drm_analyses/NAME.py` with one `Analysis` subclass, declaring its
   `tables`.  `drm_analyses/visit_time.py` is a small example.
2. Add one line to `builtin_analyses()` in `registry.py`.

An analysis needed by only some scenarios is a *per-scenario analysis*
instead: see "The `analyses` group" below.

If it needs a new binning, add it to `ReductionBins` (and a bin-column
function) in `bins.py`.  Nothing in `reduce_drms.py` changes.  To plot the
new `reduce-NAME.csv`, add a plot to the gallery (`plot_drm_gallery/`, and
`PLOT_REGISTRY` in `plot_drm_driver.py`).

#### Testing

```
python -m unittest discover -s util/reduce_drm_tools/tests -t util -v
util/dev/reduce-regress.sh          # whole-reduction regression, see its header
make S=ENSEMBLE reduce-regress      # new vs legacy reduction of one ensemble
```

#### Legacy reducer and regression checks

`util/reduce_drms_legacy.py` is the pre-refactor reducer, frozen at tag
`reduce-baseline`.  It is kept, unchanged, only for comparison until the new
code is fully trusted; do not extend it.  It needs only `PlanetBins.py` and
`utils.py` from this package.

* `make S=ENSEMBLE reduce-regress` reduces the ensemble both ways into a fresh
  temporary directory (not under `sims/`), compares the outputs with
  `util/dev/reduce_compare.py`, and ends with a `reduce-regress: PASS` or
  `FAIL` line (exit status 0 on pass).  It runs
  `util/dev/reduce-regress-legacy.sh`; pass its options via `REGRESS_OPTS`,
  e.g., `REGRESS_OPTS="-c -j 8"` (`-c` removes the temporary directory on a
  pass; `-p PYTHON` chooses the interpreter).
* To reduce into `sims/` with the legacy code instead:
  `make REDUCE_PROG=util/reduce_drms_legacy.py S=... reduce`
  (or `REDUCE_PROG=... make ...`; add `-B` to force re-reduction).
* `util/dev/reduce-regress.sh` instead checks the canary ensembles in
  `regress/ensembles.txt` against stored baselines in `regress/ref/`.


### The `config-reduce.json` File

Per-scenario reduction customization, an optional file living in the scenario
directory (`sims/SCENARIO/config-reduce.json`).  It is loaded by
`utils.load_reduce_config(dirname)`, which looks in `dirname` and -- if
`dirname`'s parent is a `.fam` or `.exp` directory -- one level up, so a whole
family or experiment can share one file.  Absence is normal, not an error.

`make` re-reduces an ensemble when the config file it uses becomes newer than
its `reduce-info.csv` (`REDUCE_CONFIG_OF` in the Makefile mirrors the search
above).  Editing a shared `.fam`/`.exp` file therefore re-reduces every
ensemble under it at the next `make exp-reduce`.  Any edit counts, even to a
comment or a display name.  Deleting the file is not noticed: use `make -B`.

Top-level keys:

| Key                  | Consumed by            | Meaning                                     |
|----------------------|------------------------|---------------------------------------------|
| `earthlike`          | `PlanetBins.py`, `PlanetNames.py` | Definition and naming of the earthlike planet class |
| `RpL_bins`           | `PlanetBins.py`        | `Rp_bins` / `L_bins` radius-luminosity grid  |
| `reduce_info_extras` | `reduce_drms.py`       | Extra columns to append to `reduce-info.csv` |
| `graphics`           | `plot_drm_driver.py`   | Which plot families make their extra plots  |
| `analyses`           | `registry.py`          | Per-scenario analyses, writing extra `reduce-*.csv` tables |

Any key starting with `_` is a comment and is ignored.

#### The `earthlike` group

Two kinds of entry.  The **numeric** ones (`Earth_Rp_scaled`, `Earth_Rp_lo`,
`Earth_Rp_hi`, `Earth_SMA_lo`, `Earth_SMA_hi`) re-define which planets
`RpLBins.is_earthlike()` counts, and thus the numbers in the `reduce-*.csv`
files.  The **display-name** ones (`name`, `name_plural`, `name_adj`,
`name_short`, `symbol`) say what to call that class in plot titles, axis
labels, table headers, and HTML captions -- see `PlanetNames.py`.  They affect
no numbers, so changing a name needs only `make graphics`/`make html`, not a
re-reduction.

```json
{
  "earthlike": {
    "_comment": "a Sub-Neptune population: axis-parallel Rp/SMA box",
    "Earth_Rp_scaled": false,
    "Earth_Rp_lo": 1.00, "Earth_Rp_hi": 3.50,
    "Earth_SMA_lo": 1.796, "Earth_SMA_hi": 18.257,

    "name":        "Sub-Neptune",
    "name_plural": "Sub-Neptunes",
    "name_adj":    "Sub-Neptune-like",
    "name_short":  "SubNep",
    "symbol":      "\\mathrm{SN}"
    }
}
```

All five names are optional.  Given only `name`, the rest are derived
(`name + "s"`, `name + "-like"`, `name`, and an upright `\mathrm{...}` of the
short name).  Given none, the historical `Earth` / `Earths` / `Earthlike` /
`Earth` / `\oplus` are used, so un-customized scenarios are unaffected.

To check what a scenario resolves to:

```
$ util/reduce_drm_tools/PlanetBins.py  sims/SCENARIO     # the numbers
$ util/reduce_drm_tools/PlanetNames.py sims/SCENARIO     # the names
$ diff <(util/reduce_drm_tools/PlanetNames.py sims/SCENARIO) \
       <(util/reduce_drm_tools/PlanetNames.py)           # just the differences
```

Note that the CSV column names, output filenames, and dict keys keep their
historical `earth`/`exoE` spellings regardless of the configured name: they are
data plumbing, not labels.

#### The `graphics` group

Several plot families have *extra* plots, made only when `mode.op` contains
`+`: `make S=... graphics-extra` asks for all of them, plain `make S=...
graphics` for none.  A scenario that wants one family's extras, and only that
family's, says so here:

```json
{
  "graphics": {
    "_comment": "the planet-population throughput maps, and nothing else",
    "mode_op": {
      "planet_pop": "+"
      }
    }
}
```

The families that have extras to ask for are `star_targets`, `promote`,
`yield_times`, `event_counts`, `visit_times`, `time_used`, `earth_chars`, and
`planet_pop`; naming any other plot is harmless but does nothing.

Keys are `fnmatch` patterns over the driver's plot names -- `plot_drm_driver.py
--list` prints them -- and the **first match in file order wins**, so put the
specific ones first and use `"*"` as a scenario-wide default:

```json
  "mode_op": {"planet_pop": "+", "*": ""}
```

An entry applies to the plots it names, whatever the command line said, so the
config can turn a family's extras on during a plain `make graphics` and equally
turn them off during `make graphics-extra`.  Precedence, highest first: a
plot's own `mode` in `PLOT_REGISTRY` (code), this file, then `--mode_op`.

A pattern matching no plot draws a warning: it is a typo, and would otherwise
do nothing quietly.  This group is read by the graphics driver alone; it
changes no reduced numbers, so `make graphics` is enough to see its effect.

#### The `analyses` group

Per-scenario analyses: `Analysis` subclasses kept outside this package (by
convention in `Analyses/Reduction/`, at the sandbox root), and run, after the
built-in ones, only for the scenarios naming them.  Each writes tables of its
own -- extra `reduce-NAME.csv` files -- and leaves the standard ones alone.

```json
{
  "analyses": [
    "Analyses.Reduction.my_analysis",
    "Analyses.Reduction.several:OneOfThem",
    {"module": "Analyses.Reduction.example_hz_counts",
     "params": {"Rp_lo": 0.8, "Rp_hi": 1.4}}
    ]
}
```

* `module` is an import path from the sandbox root (the directory `make`
  runs in); `"module:Class"` is a shorthand for giving `class`.  Without a
  class, the module must define exactly one `Analysis` subclass.
* `params` are passed to the class's constructor as keyword arguments.
* A module imports the framework as `reduce_drm_tools.framework` (never as
  `util.reduce_drm_tools...`, which would be a second, unrecognized copy).
* Checked once, before any DRM is loaded (`registry.validate_analyses`):
  analysis names are unique, and no per-scenario table takes a built-in
  table's name, or `info`, `pool`, `script`, `outspec`, or `skip`.  A problem
  stops the reduction with a `Fatal:` message and writes nothing.
* Result keys share one namespace with the built-in analyses (they all go to
  `reduce-pool.json`), so give them a distinctive prefix.  Scalar results can
  go to `reduce-info.csv` via `reduce_info_extras`, like any other.
* `make` re-reduces when this file changes (see above), but does not track
  the analysis code: re-reduce with `make -B S=... reduce-only` after changing
  it.  The new tables are not
  plotted unless a plot is added to the gallery.

For development, `reduce_drms.py --only-custom` (or `--only NAME`) runs just
those analyses and writes just their tables, leaving `reduce-info.csv`
alone; an exception in an analysis is reported with the analysis, DRM, and
file:line.  `Analyses/Reduction/README.md` is the guide to writing one, and
`Analyses/Reduction/example_hz_counts.py` is a worked example.


## Usage

### Driver Usage

```
python plot_drm_driver.py SRC_TMPL DEST_TMPL [options]
```

Options:
- `--only NAME` -- run only the named plot
- `--skip NAME` -- skip the named plot (repeatable)
- `--list` -- list all registered plots and exit
- `--mode_op OP` -- set the global `mode['op']` string
- `--pdf` -- also write PDF output
- `-v` / `--verbose` -- increase verbosity (repeatable)
- `-q` / `--quiet` -- minimal output

Typical Makefile invocation:

```bash
util/plot_drm_driver.py \
    "sims/MyScript/reduce-%s.%s" \
    "sims/MyScript/gfx/det-%s.%s"
```

Run a single plot:

```bash
util/plot_drm_driver.py \
    "sims/MyScript/reduce-%s.%s" \
    "sims/MyScript/gfx/det-%s.%s" \
    --only fuel_used -v
```

## Adding a New Plot Module


## Adding a New Reduction Module

### Step-by-step

1. **Create the file**: `util/plot_drm_gallery/plot_drm_NEWNAME.py`.
   Copy the skeleton from an existing simple module like `plot_drm_fuel_used.py`.

2. **Implement the plot function**: `plot_drm_NEWNAME(reduce_info, plot_data,
   dest_tmpl, mode)` following the contract below.

3. **Add `main()` and `__main__` block** for standalone use. Use
   `cs.load_csv_files()` to load CSVs and `pd.read_csv()` for
   `reduce-info.csv`.

4. **Register in PLOT_REGISTRY** in `plot_drm_driver.py`:
   ```python
   {
       'name': 'NEWNAME',
       'module': 'plot_drm_NEWNAME',
       'function': 'plot_drm_NEWNAME',
       'csv_files': ['your-csv-id'],
       'enabled': True,
       'mode': {},
   },
   ```

5. **Test standalone**, then test via the driver:
   ```bash
   # standalone
   util/plot_drm_gallery/plot_drm_NEWNAME.py SRC_TMPL DEST_TMPL
   # via driver
   util/plot_drm_driver.py SRC_TMPL DEST_TMPL --only NEWNAME
   ```

### Reduction Subclass Contract

**Signature:**
```python
def plot_drm_NEWNAME(reduce_info, plot_data, dest_tmpl, mode):
```

**Parameters:**
- `reduce_info` (dict) -- metadata from `reduce-info.csv`
- `plot_data` (list[DataFrame]) -- pre-loaded CSVs, in the order listed in
  `csv_files` in the registry entry
- `dest_tmpl` (str) -- output path template with two `%s` placeholders
- `mode` (dict) -- operation settings (`op`, `verbose`, `ext_list`)

**Return value:**
- `list[str]` -- list of basenames written (from `tracker.get_files()`)
- `[]` (empty list) -- plot was skipped (e.g., missing data columns)
- `None` -- hard error occurred



