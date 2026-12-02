r'''framework.py: analyses, output tables, and the ensemble summary

The reduction is a map/reduce over an ensemble of DRMs:

  map:     for each DRM, every registered Analysis turns the DRM (+ SPC) into a
           dict of results -- histograms, counts, per-star vectors, or lists of
           records.  This is Analysis.analyze(ctx), run in worker processes.
  reduce:  accumulate() transposes those dicts across the ensemble, and boils
           each result down to its ensemble statistics (mean, std, quantiles,
           ...), or, for lists of records, concatenates them.
  write:   write_tables() writes each declared output table (TableSpec) to
           reduce-NAME.csv (or .csv.gz), drawing columns from the statistics.

An Analysis declares the tables it feeds.  Several analyses may feed one table
(e.g., two analyses contribute columns to reduce-times.csv): their TableSpecs
share a name, and must agree on its flavor and bin columns.

Results are kept per analysis (namespaced by Analysis.name), so two analyses
cannot clobber each other's keys.  For the reduce-pool.json dump and the
reduce_info_extras lookups, the namespaces are also merged into one flat dict,
and a key appearing in two analyses is an error.

The object passed to analyze() ("ctx") is a SimContext: see that class for
what an analysis may read.
'''

from __future__ import annotations

import csv
import fnmatch
import gc
import gzip
import os
import pickle
import sys
import traceback
import warnings
from collections import OrderedDict
from dataclasses import dataclass
from enum import Enum
from typing import Callable, Optional, Sequence

import numpy as np

from .bins import ReductionBins

# Statistics computed for every (non-list) result.  Tables choose a subset.
BASIC_STATS = ('mean', 'std', 'sem', 'nEns')
QUANTILE_STATS = BASIC_STATS + ('q25', 'q50', 'q75')
ALL_STATS = QUANTILE_STATS


class Flavor(Enum):
    r'''The shape of an output table.'''
    # one row per bin: bin columns, then KEY_STAT columns
    BINNED = 'binned'
    # one row: KEY_STAT columns (results are scalars)
    SCALAR = 'scalar'
    # one row per record: the result is a list of dicts (one list per DRM),
    # concatenated across the ensemble; written gzipped
    LIST = 'list'


@dataclass
class TableSpec:
    r'''An output table, reduce-NAME.csv, fed (in part) by one analysis.

    keys: fnmatch patterns over the analysis's result keys, in column order.
      Within a pattern, matches are sorted; a key is used at most once.
    bin_columns: function (EnsembleInfo -> ordered dict of column -> array)
      giving the leading columns, and the number of rows, of a BINNED table.
    stats: the statistics written for each key (BINNED and SCALAR).
    '''
    name: str
    flavor: Flavor
    keys: Sequence[str] = ('*',)
    bin_columns: Optional[Callable] = None
    stats: Sequence[str] = BASIC_STATS

    def select(self, available):
        r'''The available result keys this table uses, in column order.'''
        rv, used = [], set()
        for pat in self.keys:
            for k in sorted(fnmatch.filter(available, pat)):
                if k not in used:
                    used.add(k)
                    rv.append(k)
        return rv


class Analysis:
    r'''Base class for one analysis of a DRM.

    Subclasses set name and tables, and define analyze().'''
    name: str = None
    tables: Sequence[TableSpec] = ()

    def analyze(self, ctx) -> dict:
        r'''Analyze one DRM, returning a dict of results.

        Values are scalars or numpy arrays (summarized across the ensemble
        by statistics), or lists of dicts (for LIST tables, concatenated).
        A key may be absent from some DRMs (e.g., per-band results when a band
        was not observed); see null_value().'''
        raise NotImplementedError

    def null_value(self, key, valid_value):
        r'''Value to use for a result that is absent from one DRM's results.

        The null value is the value which, when averaged in with valid values,
        will produce the correct ensemble mean in the case where the underlying
        run didn't have that result.  This happens for multi-band chars, for
        which some runs do not have any chars done in the red band (for
        example), but other runs do.  The default: zero, of the same shape as
        a valid value -- except NaN for SNRs (keys containing "snr"), since
        NaNs are skipped in the ensemble statistics (formally, a 0/0).'''
        is_snr = 'snr' in key
        if isinstance(valid_value, (float, int, np.number)):
            return np.nan if is_snr else 0.0
        elif isinstance(valid_value, np.ndarray):
            # this will have the correct shape
            return np.nan * valid_value if is_snr else 0.0 * valid_value
        raise ValueError('Unknown type for missing value in %s' % key)

    def list_keys(self, available):
        r'''The keys (among available) that are lists of records, not summarized.'''
        rv = set()
        for spec in self.tables:
            if spec.flavor is Flavor.LIST:
                rv.update(spec.select(available))
        return rv


def _load_pickle(fn):
    r'''Load a DRM or SPC pickle.'''
    # unpickling python2/numpy pickles within python3 requires latin1
    with open(fn, 'rb') as f:
        return pickle.load(f, encoding='latin1')


def spc_path(drm_path):
    r'''The SPC file matching a DRM file: sims/ENS/drm/SEED.pkl -> sims/ENS/spc/SEED.spc'''
    return drm_path.replace('pkl', 'spc').replace('/drm/', '/spc/')


def load_spc(drm_path):
    r'''Load the SPC (star-planet configuration) matching the given DRM file.'''
    g = spc_path(drm_path)
    if not os.path.isfile(g):
        raise ValueError('Could not find a .spc file to match DRM <%s>' % drm_path)
    return _load_pickle(g)


class SimContext:
    r'''One simulation, as an analysis sees it: the argument of Analysis.analyze().

    Attributes:
      drm: the DRM, a list of observation dicts (see drm_format.py)
      spc: the SPC (star-planet configuration) dict
      Nstar: number of target stars, len(spc['Name'])
      sim_info: dict of information not in the DRM/SPC (from the script or
        outspec; see load_exosims_sim() in reduce_drms.py), or None
      bins: a ReductionBins, the bin boundaries to use
      name: the DRM filename
      debug: debug-output selector (a string, from reduce_drms.py -D)
      verbosity: verbosity level (from reduce_drms.py -v)'''

    def __init__(self, drm, spc, name='', sim_info=None, bins=None, debug='', verbosity=0):
        self.drm = drm
        self.spc = spc
        self.Nstar = len(spc['Name'])
        self.name = name
        self.sim_info = sim_info
        self.bins = bins if bins is not None else ReductionBins.from_sim_info(sim_info)
        self.debug = debug
        self.verbosity = verbosity

    @classmethod
    def load(cls, drm_path, **kwargs):
        r'''Load the DRM in drm_path and its matching SPC; kwargs as for __init__.'''
        # disabling gc during object construction speeds up by ~30% (12/2017, py 2.7.14)
        gc.disable()
        try:
            drm = _load_pickle(drm_path)
        finally:
            gc.enable()
        return cls(drm, load_spc(drm_path), name=drm_path, **kwargs)

    def ensemble_number(self):
        r'''The seed number of this sim, taken from its DRM filename (-1 if absent).'''
        try:
            return int(os.path.splitext(os.path.basename(self.name))[0])
        except (ValueError, TypeError):
            return -1


@dataclass
class EnsembleInfo:
    r'''Ensemble-wide information that bin columns may draw on.'''
    bins: object       # ReductionBins
    spc: dict          # the SPC of one sim, for target-star properties
    Nstar: int
    n_drm: int         # number of DRMs reduced (0 => placeholders)


class AnalysisError(Exception):
    r'''An exception raised within Analysis.analyze(), with its context.

    Raised in a worker process and re-raised in the parent, so it holds only
    strings (it must pickle):
      analysis: the analysis name
      drm: the DRM filename
      summary: one line, e.g. "KeyError: 'x' at Analyses/Reduction/ex.py:57"
      tb_text: the full traceback, formatted in the worker'''
    def __init__(self, analysis, drm, summary, tb_text):
        super().__init__(analysis, drm, summary, tb_text)
        self.analysis, self.drm, self.summary, self.tb_text = analysis, drm, summary, tb_text

    def __str__(self):
        return f'analysis {self.analysis} failed on DRM {self.drm}: {self.summary}'

    @classmethod
    def from_current(cls, analysis, drm):
        r'''Build from the exception being handled (call within "except").'''
        etype, evalue, tb = sys.exc_info()
        frames = traceback.extract_tb(tb)
        where = f' at {os.path.relpath(frames[-1].filename)}:{frames[-1].lineno}' if frames else ''
        summary = ''.join(traceback.format_exception_only(etype, evalue)).strip() + where
        return cls(analysis, drm, summary, traceback.format_exc())


def run_analyses(analyses, ctx):
    r'''Map step: run each analysis on one DRM; results are namespaced by analysis.

    An exception in an analysis is re-raised as AnalysisError, naming the
    analysis and the DRM.'''
    rv = {}
    for a in analyses:
        assert a.name not in rv, f'Duplicate analysis name {a.name}'
        try:
            rv[a.name] = a.analyze(ctx)
        except Exception:
            raise AnalysisError.from_current(a.name, ctx.name) from None
    return rv


def summarize_values(values):
    r'''Ensemble statistics of one result: values is a list, one entry per DRM.

    Returns a dict, stat-name -> value.  Some results can have NaNs (e.g.,
    char SNR from empty RpL bins; star fractions from stars without Earths);
    the statistics skip them.'''
    rv = {}
    # suppress "empty slice" warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        rv['mean'] = np.nanmean(values, axis=0)
        # ddof=1: we're estimating the mean separately, and want Nobs=1 => no std
        rv['std'] = np.nanstd(values, axis=0, ddof=1)
        # number of non-NaN entries in each bin of the above averages (a vector)
        n_valid = np.sum(np.isfinite(values), axis=0)
        rv['nEns'] = n_valid
        # sem = standard error of the mean.  This is generally a vector divided
        # by a vector; in case of 0 or 1 observation it will (correctly) be
        # NaN/0 or NaN/1 => NaN.
        rv['sem'] = rv['std'] / np.sqrt(n_valid)
        # this emits a warning when a given slice is all-nan, which is not a problem
        q = np.nanpercentile(values, [25, 50, 75], axis=0) # skips NaN
    # scalar results yield 1d q, and 2d indexing will error out
    try:
        rv['q25'], rv['q50'], rv['q75'] = q[0, :], q[1, :], q[2, :]
    except IndexError:
        if len(q) == 0:
            q = np.zeros(3) + np.nan # happens for 0-sim runs
        rv['q25'], rv['q50'], rv['q75'] = q[0], q[1], q[2]
    return rv


def accumulate(analyses, reductions, verbose=0):
    r'''Reduce step: summarize each analysis's results across the ensemble.

    reductions: list (one per DRM) of dicts as returned by run_analyses().
    Returns (keys, summary), both dicts indexed by analysis name:
      keys[name]: sorted list of result keys seen in any DRM
      summary[name]: dict holding KEY_STAT for each statistic of each
        result KEY, or KEY itself (the concatenated list) for list results.'''
    keys, summary = {}, {}
    n_skipped_attrs, n_attrs, skipped_runs = 0, 0, set()
    for a in analyses:
        per_drm = [r.get(a.name, {}) for r in reductions]
        # pool keys across all DRMs, because of results that are dynamic (per-band chars)
        avail = sorted(set().union(*(d.keys() for d in per_drm))) if per_drm else []
        keys[a.name] = avail
        list_keys = a.list_keys(avail)
        out = {}
        for key in avail:
            n_attrs += 1
            values = [d.get(key, None) for d in per_drm]
            missing = [i for i, v in enumerate(values) if v is None]
            if key in list_keys:
                # concatenate lists-of-records; absent => no records
                out[key] = [item for sublist in values if sublist is not None for item in sublist]
                continue
            if missing:
                n_skipped_attrs += 1
                skipped_runs.update(missing)
                valid = next(v for v in values if v is not None)
                null = a.null_value(key, valid)
                values = [null if v is None else v for v in values]
            for stat, value in summarize_values(values).items():
                out[f'{key}_{stat}'] = value
        summary[a.name] = out
    if n_skipped_attrs:
        print('Warning: Some attributes (%d of %d) were not present in some runs (%d of %d).' % (
            n_skipped_attrs, n_attrs, len(skipped_runs), len(reductions)))
    return keys, summary


def gather_tables(analyses):
    r'''Group the TableSpecs of all analyses by table name, in first-seen order.

    Returns OrderedDict: table name -> list of (analysis, spec).  Checks that
    the contributors to one table agree on its flavor and bin columns.'''
    tables = OrderedDict()
    for a in analyses:
        for spec in a.tables:
            tables.setdefault(spec.name, []).append((a, spec))
    for name, contribs in tables.items():
        flavors = {spec.flavor for _, spec in contribs}
        assert len(flavors) == 1, f'Table {name}: contributors disagree on flavor'
        bcs = {spec.bin_columns for _, spec in contribs if spec.bin_columns is not None}
        assert len(bcs) <= 1, f'Table {name}: contributors disagree on bin columns'
        if contribs[0][1].flavor is Flavor.LIST:
            assert len(contribs) == 1, f'List table {name}: only one contributor allowed'
    return tables


def table_bin_columns(contribs, env):
    r'''The bin columns (ordered dict) of a table, or {} if none.'''
    for _, spec in contribs:
        if spec.bin_columns is not None:
            return spec.bin_columns(env)
    return OrderedDict()


def flat_summary(analyses, keys, summary, env):
    r'''One flat dict: all analyses' summaries, plus all tables' bin columns.

    Used for reduce-pool.json, and for lookups by reduce_info_extras.'''
    flat = {}
    owner = {}
    for a in analyses:
        for k, v in summary[a.name].items():
            assert k not in flat, (f'Result {k} found in analyses {owner[k]} and {a.name} '
                                   '(all analyses share one namespace of result keys)')
            flat[k] = v
            owner[k] = a.name
    for name, contribs in gather_tables(analyses).items():
        for k, v in table_bin_columns(contribs, env).items():
            assert k not in owner, f'Bin column {k} (table {name}) clashes with a result'
            flat[k] = v
    return flat


def list_result_keys(analyses, keys):
    r'''The (flat) keys of all list-of-records results, i.e., those feeding LIST tables.'''
    rv = set()
    for a in analyses:
        rv.update(a.list_keys(keys[a.name]))
    return rv


def pool_contents(analyses, keys, flat, full=False):
    r'''The dict to write to reduce-pool.json, given the flat summary.

    By default, the pool holds every ensemble statistic and bin column, but
    not the lists of records: those are the LIST tables (reduce-*.csv.gz),
    already written in full, and they would be most of the pool's bytes.
    With full=True, the pool holds everything in the flat summary.'''
    if full:
        return flat
    omit = list_result_keys(analyses, keys)
    return {k: v for k, v in flat.items() if k not in omit}


def ensure_permissions(fn):
    r'''Ensure correct permissions on the named data file.

    We use rw-rw-r-- = 664 (octal), to allow group-write.'''
    try:
        os.chmod(fn, 0o664)
    except OSError:
        pass # e.g., don't own the file


def write_list_table(outfile, name, data):
    r'''Write one per-row list table: gzipped CSV, with the field
    names taken from the records themselves.

    The list tables (the earth-char list, the planet population) hold a row
    per attempt or per planet rather than per bin, so they are the large
    reduction outputs, and the only ones gzipped.  Readers find either
    spelling through resolve_csv_path(), in plot_drm_gallery/common_style.py.

    With no records there are no field names, and the file holds just a
    blank header line.  That is deliberate: every reader treats such a file
    as nothing-to-plot and carries on, whereas omitting the file entirely
    would be indistinguishable from a reduction that failed before reaching
    this point.'''
    fn = outfile % (name, 'csv.gz')
    print('\tDumping to %s' % fn)
    # a plain .csv here is an earlier reduction's, and readers prefer
    # it to the .gz, so it would silently shadow what we write now
    fn_stale = outfile % (name, 'csv')
    if os.path.exists(fn_stale):
        print('\tRemoving superseded %s' % fn_stale)
        os.remove(fn_stale)
    fields = list(data[0].keys()) if data else []
    with gzip.open(fn, 'wt', newline='') as csvfile:
        w = csv.DictWriter(csvfile, fieldnames=fields)
        w.writeheader()
        for row in data:
            w.writerow(row) # dictionary mapping field -> value
    ensure_permissions(fn)


def write_tables(analyses, keys, summary, env, outfile):
    r'''Write every declared output table, following the template outfile.

    The template has two %s slots: table name and file extension.'''
    for name, contribs in gather_tables(analyses).items():
        flavor = contribs[0][1].flavor
        if flavor is Flavor.LIST:
            a, spec = contribs[0]
            data = []
            for k in spec.select(keys[a.name]):
                data.extend(summary[a.name][k])
            write_list_table(outfile, name, data)
            continue
        # BINNED or SCALAR
        bin_cols = table_bin_columns(contribs, env)
        values = OrderedDict(bin_cols)
        for a, spec in contribs:
            # lists of records have no statistics: only LIST tables take them
            list_keys = a.list_keys(keys[a.name])
            for k in spec.select(keys[a.name]):
                if k in list_keys:
                    continue
                for stat in spec.stats:
                    values[f'{k}_{stat}'] = summary[a.name][f'{k}_{stat}']
        fn = outfile % (name, 'csv')
        print('\tDumping to %s' % fn)
        fields = list(values.keys())
        with open(fn, 'w') as csvfile:
            w = csv.DictWriter(csvfile, fieldnames=fields)
            w.writeheader()
            if flavor is Flavor.SCALAR:
                w.writerow(values)
            else:
                # the bin columns determine the number of rows
                n_row = len(next(iter(bin_cols.values())))
                for i in range(n_row):
                    w.writerow({f: v[i] for f, v in values.items()})
        ensure_permissions(fn)
