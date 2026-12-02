#!/usr/bin/env python
r'''reduce_drms.py: reduce a pile of DRMs to various summary CSV files

## Usage
```
  reduce_drms.py [ -O outfile ] [ -j N ] [ --pool-full ] [ --only NAME | --only-custom ] DRM [...]
```

Args:
  DRM (file): a list of DRM pickles

## Options

+ `-O outfile` gives a template (containing exactly two occurrences of %s) for
  file outputs.  This is optional, but is best to supply.
+ `-j N` means to use N parallel workers to process the files.  By default,
  about 1/3 of the available cores will be used (25 on mustang*), which balances
  parallel makes (outside this routine) and parallel reductions (within it).
  If N = 0 or 1, no parallel workers are used, which is helpful for debugging.
+ `-D TYPE` gives a (string) TYPE that is passed to the analyses (as ctx.debug),
  and which can be used to print a selected TYPE of debug output.
+ `--only NAME` (repeatable; fnmatch patterns over analysis names) or
  `--only-custom` (all per-scenario analyses from config-reduce.json) runs
  just those analyses, and writes just their tables: not reduce-info.csv
  (so make's view of the ensemble is unchanged), reduce-pool.json, or the
  script/outspec copies.  For developing an analysis, on a few DRMs, e.g.:
      util/reduce_drms.py --only-custom -j 1 sims/S/drm/1*.pkl
+ `--pool-full` writes the complete `reduce-pool.json`.  By default, it holds
  every ensemble statistic and bin column, but omits the lists of records
  (planet population, earth-char list), which are already written in full to
  their own `reduce-*.csv.gz` tables and would be most of its size.
'''

## Note on the 0-DRM case, and interaction with the Makefile
#
# The Makefile treats a directory holding drm/ as an Ensemble: the pattern rule
# sims/%/reduce-info.csv depends on sims/%/drm, and reduce-info.csv is the only
# output of this script that make tracks (the other reduce-*.csv files are not
# make targets).  Parent reductions (reduce_drm_sets.py) depend in turn on each
# Ensemble's reduce-info.csv.
#
# Every successful run must therefore write reduce-info.csv: a recipe that
# exits 0 without writing its target leaves the target perpetually out of date.
# (The Makefile's CHECK_MADE turns that into an error.  For exp-* targets, where
# make restarts after remaking an included makefile, it once caused an endless
# loop.)  Hence:
#
# + When drm/ holds no DRMs (e.g., runs not yet finished), this script writes
#   a placeholder reduce-info.csv, with ensemble_size = 0 and blank yields and
#   extras, and exits 0.  When a DRM lands in drm/, drm/ becomes newer than the
#   placeholder, and make re-reduces.  reduce_drm_sets.py lists such an
#   Ensemble in its per-ensemble tables, but omits it from the roll-up, and
#   the exp-* selections (select_ensembles.py -e) skip it.
# + When reduce-skip.txt is present, an existing reduce-info.csv is touched
#   (else, a placeholder is written).
# + reduce-info.csv is written last, so a failure midway through the dump
#   does not leave a fresh sentinel beside incomplete outputs.

# turmon jan 2018, oct 2018

## Note on design, and how to add an analysis
#
# This code is a map/reduce over a list of DRMs.  The pieces live in the
# reduce_drm_tools package; this file is the driver.
#
#   map:    for each DRM (in parallel worker processes):
#             ctx = SimContext.load(DRM)   -- the DRM, its SPC, bins, sim_info
#             for each analysis in build_analyses():   (registry.py)
#               results[analysis.name] = analysis.analyze(ctx)
#   reduce: for each analysis, for each result key, gather that result across
#           the DRMs, and find its ensemble statistics (_mean, _std, _sem,
#           _nEns, _q25, _q50, _q75); or, for lists of records, concatenate.
#           (framework.accumulate)
#   write:  each output table declared by an analysis (a TableSpec) is
#           written to reduce-NAME.csv (framework.write_tables); then
#           reduce-pool.json (every statistic; with --pool-full, also the
#           lists of records), and lastly reduce-info.csv.
#
# The DRM load is by far the most expensive part, which is why all the
# analyses run on each DRM in one pass, rather than in separate executables.
#
# One fundamental assumption is that the ensemble is a bag of interchangeable
# results.  We don't keep track of where a detection came from, and all the
# reductions (like mean, standard deviation, q50) are invariant to the
# ordering of the inputs.
#
# To add an analysis:
#   - Write reduce_drm_tools/drm_analyses/NAME.py, holding an Analysis
#     subclass with: name; tables, a list of the TableSpecs (output CSVs) it
#     feeds; and analyze(ctx), returning a dict of results for one DRM.
#     drm_analyses/visit_time.py is a small example.
#   - Add one line to build_analyses() in reduce_drm_tools/registry.py.
# Its results are summarized and written with no other changes.  Shared
# helpers: drm_format.py (reading det/char fields from either DRM layout),
# bins.py (bin boundaries, and the bin columns of the output tables).

import argparse
import sys
import shutil
import glob
import time
import json
import os
os.environ['OPENBLAS_NUM_THREADS'] = '4' # before "import numpy"
from pathlib import Path
import csv
import traceback
from functools import partial
import multiprocessing as mproc
import numpy as np
import astropy.units as u
# this import must work: fail fast if it doesn't
from reduce_drm_tools.PlanetBins import RpLBins
from reduce_drm_tools import utils
from reduce_drm_tools.bins import ReductionBins
from reduce_drm_tools import framework
from reduce_drm_tools.framework import SimContext
from reduce_drm_tools.registry import build_analyses, builtin_analyses, validate_analyses, select_names
strip_units = utils.strip_units


########################################
##
## Globals
##
########################################

# number of CPUs
N_CPU = mproc.cpu_count()

########################################
###
###  Utility Functions
###
########################################

# Fiddly helper function for JSON output
def array_encoder(obj):
    r"""Encodes numpy arrays, astropy Times, and astropy Quantities, into JSON.
    
    Called from json.dump for types that it does not already know how to represent,
    like astropy Quantity's, numpy arrays, etc.  The json.dump() method encodes types
    like integers, strings, and lists itself, so this code does not see these types.
    Likewise, this routine can and does return such objects, which is OK as long as 
    they unpack recursively into types for which encoding is known.
    
    """
    
    from astropy.time import Time
    from astropy.coordinates import SkyCoord
    if isinstance(obj, Time):
        # astropy Time -> time string
        return obj.fits # isot also makes sense here
    if isinstance(obj, u.quantity.Quantity):
        # note: it is possible to have a numpy ndarray wrapped in a Quantity.
        # NB: alternatively, can return (obj.value, obj.unit.name)
        return obj.value
    if isinstance(obj, SkyCoord):
        return dict(lon=obj.heliocentrictrueecliptic.lon.value,
                    lat=obj.heliocentrictrueecliptic.lat.value,
                    distance=obj.heliocentrictrueecliptic.distance.value)
    if isinstance(obj, (np.ndarray, np.number)):
        # ndarray -> list of numbers
        return obj.tolist()
    if isinstance(obj, (complex, np.complexfloating)):
        # complex -> (real, imag) pair
        return [obj.real, obj.imag]
    if callable(obj):
        # this case occurs for interpolants like PSF and QE
        # We cannot simply "write" the function to JSON, so we make up a string
        # to keep from throwing an error.
        # The fix is simple: when generating the interpolant, add a _outspec attribute
        # to the function (or the lambda), containing (e.g.) the fits filename, or the
        # explicit number -- whatever string was used.  Then, here, check for that 
        # attribute and write it out instead of this dummy string.  (Attributes can
        # be transparently attached to python functions, even lambda's.)
        return 'interpolant_function'
    if isinstance(obj, set):
        return list(obj)
    if isinstance(obj, bytes):
        return obj.decode()
    # an EXOSIMS object
    if hasattr(obj, '_modtype'):
        return obj.__dict__
    # an object for which no encoding is defined yet
    #   as noted above, ordinary types (lists, ints, floats) do not take this path
    raise ValueError('Could not JSON-encode an object of type %s' % type(obj))


class WorkerMap(object):
    r'''Abstracts the multiprocessing worker-pool; switches to no workers if jobs <= 1.

    This allows you to go back to ordinary single-job processing by setting the 
    number of jobs to 1.'''
    def __init__(self, jobs):
        self.jobs = jobs
        if jobs <= 1:
            # no worker pool: just use this process
            self.pool = None
            # map function is the python map() builtin
            self.map_function = map
        else:
            # the multiprocessing pool-of-workers
            self.pool = mproc.Pool(processes=jobs)
            # the map function that comes with the above
            self.map_function = self.pool.map
    def __enter__(self):
        return self.map_function
    def __exit__(self, type, value, traceback):
        if self.pool is not None:
            self.pool.terminate()
            
# NB: Present in outer scope as a helper for load_and_reduce() below.
def outer_load_and_reduce(f, args):
    r'''Load a sim and run the analyses on it, returning a dict of dicts.

    This must be present at the outer scope of the file so it can be loaded
    by a separate process that is created by the multiprocessing module.'''
    if args.verbose > 0:
        print('Processing <%s> in pid #%d' % (f, os.getpid()))
    # apply customization to this module-wide class, in case of multiprocessing
    fails = RpLBins.customize_parameters(args.reduce_config)
    if fails:
        # be terse -- one line per job (also, calling process should have warned)
        print(f'{args.progname}: Reduction configuration failed: {len(fails)} keys', file=sys.stderr)
    # NB: bins travel in args, so a spawned worker sees the values set in main()
    ctx = SimContext.load(f, sim_info=args.sim_info, bins=args.bins,
                          debug=args.debug, verbosity=args.verbose)
    # build the analyses here, in the worker: they are never pickled
    analyses = build_analyses(args.reduce_config, only=args.only_names)
    return framework.run_analyses(analyses, ctx)


class EnsembleSummary(object):
    r'''Compute, store, and dump summary information for an ensemble of many simulations.'''
    def __init__(self, in_files, args):
        '''Set up an ensemble of simulations (they are loaded by load_and_reduce).'''
        # filter the .spc files out: some dirs contain both
        sim_files = [f for f in in_files if not f.endswith('.spc')]
        # save some useful state
        self.args = args
        self.bins = args.bins
        self.sim_files = sim_files
        self.Ndrm_actual = len(sim_files) # = 0 if no sims
        # the universe (stars and their attributes): from the SPC of any one sim
        self.spc = framework.load_spc(sim_files[0]) if sim_files else {'Name': []}
        self.Nstar = len(self.spc['Name'])

    def load_and_reduce(self):
        r'''Load sim drm/spc, reduce each sim, accumulate summaries across sims.'''

        # In general, creates a pool of workers (separate unix processes)
        # (but: if jobs <= 1, it uses ordinary python map() and does no multiprocessing)
        try:
            with WorkerMap(self.args.jobs) as map_function:
                # map the load-and-reduce function over each file
                # reductions is a list (one per sim) of dicts-of-dicts (one per analysis)
                # Note: for python3, need to ensure we materialize the list
                reductions = list(map_function(partial(outer_load_and_reduce, args=self.args),
                                          self.sim_files))
        except framework.AnalysisError as e:
            # the traceback, as formatted in the worker, then the gist
            sys.stdout.flush()
            print(e.tb_text, file=sys.stderr, end='')
            print(f'{self.args.progname}: Fatal: analysis {e.analysis} failed on DRM {e.drm}', file=sys.stderr)
            print(f'{self.args.progname}: Fatal: {e.summary}', file=sys.stderr)
            sys.exit(1)
        # accumulate the above reductions across sims, into the object state
        self.regroup_and_accum(reductions)

    def regroup_and_accum(self, reductions):
        r'''Accumulate the per-sim analysis results across the ensemble.

        Nothing is returned: results are placed in the object state:
          self.keys, self.results: per-analysis result keys, and ensemble summaries
          self.summary: all the above summaries, plus bin columns, in one flat dict'''
        self.analyses = build_analyses(self.args.reduce_config, only=self.args.only_names)
        self.env = framework.EnsembleInfo(bins=self.bins, spc=self.spc,
                                          Nstar=self.Nstar, n_drm=self.Ndrm_actual)
        self.keys, self.results = framework.accumulate(self.analyses, reductions)
        self.summary = framework.flat_summary(self.analyses, self.keys, self.results, self.env)


    def extract_extras(self, reduce_config):
        '''Extract extra keys, as needed, from summary; package into dict.'''
        def extract_one(d, locator):
            '''Helper: Extract a single key given by locator-list, from d'''
            if not locator:
                return True, d
            key = locator[0]
            try:
                k = int(key) # list index?
            except (ValueError, TypeError):
                k = key # dict index
            try:
                return extract_one(d[k], locator[1:])
            except (KeyError, IndexError, TypeError):
                return False, None
        # main body
        desired = reduce_config.get('reduce_info_extras', {})
        extras = {}
        for k, locator in desired.items():
            if k.startswith('_'):
                continue # comment
            ok, value = extract_one(self.summary, locator.split('.'))
            if ok:
                extras[k] = value
            else:
                print(f'\tFailed to extract {locator}', file=sys.stderr)
        return extras


    def dump(self, args):
        r'''Dump reduced data to files.'''

        ensure_permissions = framework.ensure_permissions

        if args.only_names:
            # --only: just the selected analyses' tables; nothing else, and
            # in particular not reduce-info.csv, which make tracks
            framework.write_tables(self.analyses, self.keys, self.results, self.env, args.outfile)
            print(f'\t(--only: reduce-info.csv, reduce-pool.json, and the script/outspec copies not written)')
            return

        # 0: metadata and scalars
        # reduce-info.csv is the make target (sentinel) for the whole reduction,
        # so it is composed here, but written last (see the end of this method):
        # a failure midway through must not leave it behind.
        fn_info = args.outfile % ('info', 'csv')
        # fetch extra keys, if requested
        info_extras = self.extract_extras(args.reduce_config)
        # time of newest simulation (modtime of drm directory)
        simtime = '2000-01-02_03:04'
        if len(args.infile) > 0:
            drm0 = os.path.dirname(args.infile[0])
            if os.path.isdir(drm0):
                simtime = time.strftime("%Y-%m-%d_%H:%M", time.localtime(os.path.getmtime(drm0)))
        info = dict(user=os.environ['USER'],
                    runtime=time.strftime("%Y-%m-%d_%H:%M"),
                    simtime=simtime,
                    experiment=args.expt_name,
                    ensemble_size=self.Ndrm_actual,
                    detections_unique_mean=self.summary['dets_unique_mean'],
                    chars_unique_mean=self.summary['chars_unique_mean'],
                    chars_strict_mean=self.summary['chars_strict_mean'],
                    detections_earth_unique=(self.summary['exoE_det_main_mean']  +
                                             self.summary['exoE_det_alt_mean']),
                    detections_earth_all=(self.summary['exoE_xdet_main_mean'] +
                                          self.summary['exoE_xdet_alt_mean']),
                    chars_earth_unique=(self.summary['exoE_char_full_mean'] +
                                        self.summary['exoE_char_part_mean']),
                    chars_earth_strict=self.summary['exoE_char_strict_mean'],
                    # target depletion metrics -- if no chars, they will not exist
                    # these eventually land in a .json, and NaNs in json aren't OK
                    targ_dep_slope_all=self.summary.get(
                        'tdep_slope_ym1_char_full_allplan_uniq_union_mean', 0.0),
                    targ_dep_t80_all=self.summary.get(
                        'tdep_t80_char_full_allplan_uniq_union_mean', 0.0),
                    # fields from config-reduce, possibly empty
                    )

        # 1: the output tables declared by the analyses
        framework.write_tables(self.analyses, self.keys, self.results, self.env, args.outfile)

        # copy script to JSON file
        fn = args.outfile % ('script', 'json')
        print('\tCopying script to %s' % fn)
        try:
            shutil.copyfile(args.script_name, fn)
            ensure_permissions(fn)
        except:
            # typically happens when Scripts/... does not exist
            print(f'    [!] Could not copy script {args.script_name} to {fn}')
                
        # copy an outspec to specific JSON file
        fn = args.outfile % ('outspec', 'json')
        print('\tCopying outspec to %s' % fn)
        try:
            shutil.copyfile(args.specs_name, fn)
            ensure_permissions(fn)
        except:
            print(f'    [!] Could not copy outspec {args.specs_name} to {fn}')

        # dump more info to JSON file
        # (by default, without the lists of records: see framework.pool_contents)
        fn = args.outfile % ('pool', 'json')
        pool = framework.pool_contents(self.analyses, self.keys, self.summary,
                                       full=args.pool_full)
        with open(fn, 'w') as outfile:
            json.dump(pool, outfile, sort_keys=True, indent=4, ensure_ascii=False,
                        separators=(',', ': '), default=array_encoder)
        ensure_permissions(fn)

        # last: the metadata and scalars composed in step 0, above
        print('\tDumping to %s' % fn_info)
        write_reduce_info(fn_info, info, info_extras)

                
def obtain_outspec(args, announce=True):
    r'''Identify a good "specs" (script) file using Sandbox structure

    If the script takes Exosims defaults, it will not contain explicit
    values for some parameters (like settlingTime). But the outspec will.
    This function tries to find the outspec within the logfiles, in
    preference to the script, so that the defaults will be explicit.'''
    # try to get some outspec nearby the .pkl, else, the script itself
    if os.path.isdir(spec_dir := os.path.join(args.sim_dir, 'run')):
        # 2022'ish logfiles: .../run/outspec_SEED.json
        path_pat = os.path.join(spec_dir, 'outspec_*.json')
    elif os.path.isdir(spec_dir := os.path.join(args.sim_dir, 'log', 'outspec')):
        # 2023+ logfiles: .../log/outspec/SEED.json
        path_pat = os.path.join(spec_dir, '*.json')
    else:
        path_pat = ''
    # settle for anything
    paths = glob.glob(path_pat)
    # try to do better than the original script
    rv = paths[0] if paths else args.script_name
    if paths and announce:
        print(f"{args.progname}: Params from outspec: {rv}")
    return rv


def load_exosims_sim(args):
    r'''Extract fields from an Exosims sim corresponding to the DRMs being reduced.

    We return a "god object" with only the fields we need present.
    For now: ohTime and settlingTime.
    None is returned if the script could not be loaded. '''

    # Developer note: the "specs" may be the original (human-compiled) input script,
    # or the outspec as written by Exosims. The code here must tolerate either.

    # identify and load a good "specs"
    args.specs_name = obtain_outspec(args, announce=True)
    try:
        with open(args.specs_name, 'r') as fp:
            specs = json.load(fp)
    except IOError:
        print('%s: Could not open implied script/specs file <%s>.' % (args.progname, args.specs_name))
        print('%s: Promotion analysis will be skipped.', (args.progname, ))
        return None

    # formulate the simulation-summary object -- only the fields we need
    rv = {}

    # 1: deep-dive targets => 'top_HIPs'
    if 'occHIPs' not in specs:
        top_HIPs = []
    else:
        # obtain occHIPs, the list of Hipparcos numbers
        if isinstance(specs['occHIPs'], list):
            # it is a literal list
            occHIPs = specs['occHIPs']
        else:
            # it is a filename
            occHIPs_path = specs['occHIPs']
            # occHIPs_path = os.path.join(EXOSIMS.__path__[0], 'Scripts', occHIPs_path)
            try:
                with open(occHIPs_path, 'r') as ofile:
                    HIPs_text = ofile.read()
            except IOError:
                print("%s: Could not open occHIPs file `%s'." % (args.progname, occHIPs_path))
                print("%s: Continuing with null occHIPs list." % (args.progname, ))
                HIPs_text = ''
            if ',' in HIPs_text:
                occHIPs = HIPs_text.split(',')
            else:
                occHIPs = HIPs_text.split('\n')
        # strip surrounding spaces
        occHIPs = [hip.strip() for hip in occHIPs]
        # restrict to topstars
        topstars = specs.get('topstars', 0)
        top_HIPs = occHIPs[:topstars]
    rv['top_HIPs'] = top_HIPs

    # 2: obtain overhead time
    # note: we do not strictly need to instantiate the object to get this
    # note: the module instantiation set up the ohTime as an astropy Quantity
    # note: ohTime is a property of each starlightSuppressionSystem, so we
    # keep it per-system (by name); the DRM's det_mode['systName'] selects one
    ohTime_default = 1.0 # [days] --- this is the Exosims default
    ohTime_by_syst = {}
    for syst in specs.get('starlightSuppressionSystems', []):
        ohTime_by_syst[syst.get('name')] = strip_units(syst.get('ohTime', ohTime_default))
    rv['ohTime_by_syst'] = ohTime_by_syst
    # fallback ohTime, for DRMs lacking det_mode: that of the default detection
    # mode (first mode with detectionMode set, else the first mode)
    modes = specs.get('observingModes', [])
    det_modes = [m for m in modes if m.get('detectionMode', False)] or modes
    det_syst = det_modes[0].get('systName') if det_modes else None
    rv['ohTime'] = ohTime_by_syst.get(det_syst, ohTime_default)
    # obtain settling time
    # settling time is in Observatory
    #  -- 0.042 days (1 hour) is the Exosims default
    settlingTime = specs.get('settlingTime', 0.042) # [days]
    rv['settlingTime'] = settlingTime

    # 3: obtain mission lifetime
    rv['missionLife'] = specs.get('missionLife', 5.0) # [years]
    return rv

# The base columns of reduce-info.csv, written in this (sorted) order, and
# followed by any extras requested in config-reduce.json.  Both the real
# reduction (EnsembleSummary.dump) and the no-DRM placeholder use this list,
# via write_reduce_info(), so the two cannot drift apart: a key in "info" that
# is not listed here is an error.
REDUCE_INFO_FIELDS = sorted([
    'user', 'runtime', 'simtime', 'experiment', 'ensemble_size',
    'detections_unique_mean', 'chars_unique_mean', 'chars_strict_mean',
    'detections_earth_unique', 'detections_earth_all',
    'chars_earth_unique', 'chars_earth_strict',
    'targ_dep_slope_all', 'targ_dep_t80_all',
    ])


def write_reduce_info(fn, info, extras):
    r'''Write the one-line reduce-info.csv: base fields, then extras.

    Any base field absent from info is written as a blank cell.'''
    with open(fn, 'w') as csvfile:
        w = csv.DictWriter(csvfile, fieldnames=REDUCE_INFO_FIELDS + list(extras.keys()), restval='')
        w.writeheader()
        w.writerow({**info, **extras})
    try:
        os.chmod(fn, 0o664)
    except OSError:
        pass # e.g., don't own the file


def write_placeholder_info(args, drm_dir):
    r'''Write reduce-info.csv for an ensemble having no DRMs yet.

    The file has ensemble_size = 0, and blank yields and extras: a zero would
    claim a real, zero, yield, and the extras could be of any type.  Its
    presence tells make that this ensemble is reduced (until a DRM lands in
    drm_dir), and it lets the ensemble be listed in its experiment's tables.'''
    fn = args.outfile % ('info', 'csv')
    simtime = time.strftime("%Y-%m-%d_%H:%M", time.localtime(os.path.getmtime(drm_dir)))
    info = dict(user=os.environ['USER'],
                runtime=time.strftime("%Y-%m-%d_%H:%M"),
                simtime=simtime,
                experiment=args.expt_name,
                ensemble_size=0)
    # the same extra columns (all blank) as a real reduction would have
    extras = {k: '' for k in args.reduce_config.get('reduce_info_extras', {})
              if not k.startswith('_')}
    print('%s: Writing placeholder (ensemble_size = 0) to %s' % (args.progname, fn))
    write_reduce_info(fn, info, extras)


def empty_drm_dir(drm):
    r'''If the DRM argument list names one DRM directory, return it, else None.

    The argument can be sims/ENS/drm, or sims/ENS/drm/*.pkl, the latter with
    the wildcard unexpanded because there were no matches.'''
    if len(drm) != 1:
        return None
    p = os.path.normpath(drm[0])
    if '*' in os.path.basename(p):
        p = os.path.dirname(p)
    if os.path.basename(p) == 'drm' and os.path.isdir(p):
        return p
    return None


def expand_infiles(drm):
    infiles, errfiles = [], []
    for p in drm:
        if os.path.isdir(p):
            infiles += glob.glob(os.path.join(p, '*.pkl'))
        elif os.path.isfile(p):
            infiles += [p]
        else:
            errfiles += [p]
    return infiles, errfiles


def main(args):
    print('%s: Loading %d file patterns.' % (args.progname, len(args.infile)))
    args.sim_info = load_exosims_sim(args)
    args.bins = ReductionBins.from_sim_info(args.sim_info)
    # the promotion histograms at T1/T2 sum the first INX monthly bins of mission time
    n_month = len(args.bins.mission_time) - 1
    for name, inx in (('T1', args.bins.promotion_phist_t1_inx), ('T2', args.bins.promotion_phist_t2_inx)):
        if inx > n_month:
            print(f'{args.progname}: Warning: missionLife = {args.sim_info["missionLife"]} yr has {n_month} monthly bins; '
                  f'{name} promotion histogram (index {inx}) covers only the full mission.')
    ensemble = EnsembleSummary(args.infile, args)
    if ensemble.Ndrm_actual == 0:
        print('%s: Warning: no actual DRMs present.' % (args.progname, ))
    print('%s: Reducing.' % args.progname)
    ensemble.load_and_reduce()  # exits on an analysis error
    print('%s: Dumping.' % args.progname)
    try:
        ensemble.dump(args)
    except Exception as e:
        sys.stdout.flush()
        traceback.print_exc()
        print(f'{args.progname}: Fatal: writing the outputs: {type(e).__name__}: {e}', file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Summarize DRMs into files of metrics.",
                                     epilog='')
    parser.add_argument('drm', metavar='DRM', nargs='+', default=[],
                            help='DRM file(s) or directory(ies).')
    parser.add_argument('-s', '--script', type=str, default='',
                            help='EXOSIMS JSON script used for these DRMs')
    parser.add_argument('-O', '--outfile', type=str, default='',
                            help='Output file template with two %%s tags (default: Sandbox convention)')
    parser.add_argument('-v', help='verbosity, repeat to escalate', action='count', dest='verbose',
                            default=0)
    parser.add_argument('-D', help='debugging output type (string)', type=str, default='', dest='debug')
    parser.add_argument('--pool-full', action='store_true', dest='pool_full',
                            help='write the complete reduce-pool.json, including the lists of records '
                                 '(planet population, earth-char list) that are already in reduce-*.csv.gz')
    parser.add_argument('--only', metavar='NAME', action='append', default=[],
                            help='run only the analyses matching NAME (fnmatch pattern; repeatable), '
                                 'and write only their tables')
    parser.add_argument('--only-custom', action='store_true', dest='only_custom',
                            help='run only the per-scenario analyses (config-reduce.json "analyses"), '
                                 'and write only their tables')
    parser.add_argument('-j', '--jobs', help=' #jobs, default = %(default)d',
                      type=int, dest='jobs', default=max(1,int(N_CPU*0.35)))
    args = parser.parse_args()
    
    # measure elapsed time
    time_start = time.time()

    # set umask in hopes that files will be group-writable
    os.umask(0o002)

    # program name, for convenience
    args.progname = os.path.basename(sys.argv[0])
    
    # transform input argument(s) into list of input DRM files
    args.infile, errfiles = expand_infiles(args.drm)
    if errfiles:
        print(f'{args.progname}: Fatal. Unrecognized path(s):')
        print('\n'.join(f'\t{p}' for p in errfiles))
        sys.exit(1)

    # no DRMs: if given one drm/ directory (the case under make, for runs in
    # progress), a placeholder reduce-info.csv is written below; else, just exit
    empty_dir = None
    if len(args.infile) == 0:
        print('%s: No DRMs or empty directory supplied.' % args.progname)
        empty_dir = empty_drm_dir(args.drm)
        if empty_dir is None:
            print('%s: No input DRMs. Exiting.' % args.progname)
            sys.exit(0)

    # Get sim_dir once and for all with parent of parent:
    # sims/Yokohama.fam/Trials.fam/s_dbug_YX_NIR_D8.0/drm/397016230.pkl
    #   -> 
    # sims/Yokohama.fam/Trials.fam/s_dbug_YX_NIR_D8.0
    if empty_dir:
        args.sim_dir = os.path.dirname(empty_dir)
    else:
        args.sim_dir = os.path.dirname(os.path.dirname(args.infile[0]))
    # Get scenario name (called expt_name here)
    # ' ' + == hack to distinguish auto-generated from manual expt_name
    args.expt_name = ' ' + os.path.basename(args.sim_dir)
    # allow to over-ride with a single name in a special file
    # TODO: put in config-reduce.json instead?
    try:
        ens_fn = os.path.join(args.sim_dir, 'EnsembleName.txt')
        if os.path.exists(ens_fn):
            args.expt_name = open(ens_fn).readline().strip()
            print('%s: New ensemble name is "%s".' % (args.progname, args.expt_name))
    except:
        pass

    # get the script name from the directory - this relies on Sandbox convention
    if not args.script:
        args.script_name = args.sim_dir.replace('sims/', 'Scripts/') + '.json'
        print('%s: Inferring script file: %s' % (args.progname, args.script_name))
    else:
        args.script_name = args.script
        print('%s: Explicitly given script file: %s' % (args.progname, args.script_name))

    # default outfile follows Sandbox conventions
    if not args.outfile:
        args.outfile = os.path.join(args.sim_dir, 'reduce-%s.%s')
    if args.outfile.count('%s') != 2:
        print('%s: Need two instances of %%s in output file template' % args.progname)
        sys.exit(1)
    # ensure enclosing dir exists
    directory = os.path.dirname(args.outfile % ('dummy', 'txt'))
    if not os.path.exists(directory):
        os.makedirs(directory, exist_ok=True)

    # load local reduction parameters
    # (note: bins that depend on the job specs are set up in main())
    args.reduce_config = utils.load_reduce_config(Path(args.sim_dir), log_origin=args.progname)
    if args.reduce_config is None:
        print(f'{args.progname}: No local reduction config file ({utils.REDUCTION_CONFIG})')
        # set up so that we can always assume it's a dict
        args.reduce_config = {}
    else:
        print(f'{args.progname}: Loaded reduction config: {args.reduce_config["_config_filename"]}')

    # if this file is present, do not continue
    # (but ensure reduce-info.csv is present and up to date, so that make sees
    # this ensemble as done, rather than remaking it on every invocation)
    only_mode = bool(args.only or args.only_custom)
    args.only_names = None  # set below, once the analyses are known
    skip_fn = args.outfile % ('skip', 'txt')
    if only_mode and (empty_dir or os.path.isfile(skip_fn)):
        print('%s: Nothing to do (no DRMs, or skip file present); --only writes no placeholder.' % args.progname)
        sys.exit(0)
    if os.path.isfile(skip_fn):
        print('%s: Skipping reduction in %s.' % (args.progname, os.path.dirname(args.outfile)))
        info_fn = args.outfile % ('info', 'csv')
        if os.path.isfile(info_fn):
            os.utime(info_fn)
        else:
            write_placeholder_info(args, empty_dir or os.path.dirname(args.infile[0]))
        sys.exit(0)

    # no DRMs: write the placeholder
    if empty_dir:
        write_placeholder_info(args, empty_dir)
        sys.exit(0)
    # NB: we can now assume at least one input DRM

    # customize the overall binner class
    fails = RpLBins.customize_parameters(args.reduce_config)
    if fails:
        print(f'{args.progname}: Warning: {len(fails)} unused attribute(s) in {args.reduce_config["_config_filename"]}')
        print(f'{args.progname}: Warning: Unused attributes: {", ".join(fails)}')
    elif args.reduce_config:
        print(f'{args.progname}: Note: Local customization successful.')

    # per-scenario analyses (config-reduce.json "analyses"): check them once,
    # here, rather than failing in every worker
    try:
        analyses = build_analyses(args.reduce_config)
        validate_analyses(analyses)
    except ValueError as e:
        print(f'{args.progname}: Fatal: per-scenario analyses: {e}', file=sys.stderr)
        sys.exit(1)
    if only_mode:
        try:
            args.only_names = select_names(analyses, args.only, custom=args.only_custom)
        except ValueError as e:
            print(f'{args.progname}: Fatal: {e}', file=sys.stderr)
            sys.exit(1)
        print(f'{args.progname}: Running only: {", ".join(args.only_names)}')
    for a in analyses[len(builtin_analyses()):]:
        print(f'{args.progname}: Per-scenario analysis {a.name} ({type(a).__module__}): '
              f'tables {", ".join(spec.name for spec in a.tables) or "(none)"}')

    infile_print = (args.infile[0] if len(args.infile) > 0 else '(none)') + (' ...' if len(args.infile) > 1 else '')
    print('%s: Reducing %s to %s' % (args.progname, infile_print, args.outfile))

    main(args)
    # measure elapsed time
    time_delta = time.time() - time_start
    print(f'{args.progname}: Done. Elapsed time: {time_delta:.3}s.')

    sys.exit(0)
