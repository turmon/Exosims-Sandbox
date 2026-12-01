#!/usr/bin/env python
r'''reduce_drms.py: reduce a pile of DRMs to various summary CSV files

## Usage
```
  reduce_drms.py [ -O outfile ] [ -j N ] DRM [...]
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
+ `-D TYPE` gives a (string) TYPE that is inserted into the DEBUG variable in the
  script, and which can be used to print a selected TYPE of debug output.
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

## Note on design and code extensions
#
# This code is fundamentally a map/reduce over a list of DRMs:
#   for each DRM:
#     sim = load(SPC [i.e., star-planet configuration], DRM [i.e., observation-list])
#     summary = {}
#     summary.update(yield_analysis(sim))
#     [...on through many other kinds of analysis...]
#     summary.update(funnel_analysis(sim))
#     reductions.append(summary)
#   attrs = [list of keys in summary that we care about]
#   for attr in attrs:
#     accum[attr] = [r[attr] for r in reductions] # transpose
#   for attr in attrs:
#     summary[attr + '_mean'] = mean(accum[attr]) # <- unfortunate double-use of summary
#     [...on through _std, _q25, _q50, _q75, etc.]
#   dump_to_csv(summary)
#
# The initial "for" over DRMs is fast because it is parallelized and it is I/O heavy.
# The second "for" just transposes the array, and the last "for" uses standard numpy
# reductions (like np.mean, etc.) to boil down the list of numbers, one for each DRM,
# into a single summary.
#
# The single map/reduce principle embodied in this routine has worked well.  It allows 
# the DRM load (which is the most expensive part by far) to be done only once rather
# than spread over other executables.
#
# However, this file has grown larger than it should be.  It carries some technical
# debt and has needless repetition.
# Ways to retain the "single map/reduce" principle, but to disaggregate this
# file and improve DRY:
# (1) Establish a registry of X_analysis operations.  A driver would just run through
# the list, instead of manually running them one after the other.  This would simplify
# the summarize() method, and it would allow a uniform interface for each X_analysis()
# to be enforced.
# (2) In particular, the list of attributes ("attrs" above) is compiled semi-manually
# now.  This is a bad approach.  In some cases, we've used a (more) DRY approach of
# setting a special variable, named _X_keys for the X_analysis() method
# (e.g., _funnel_keys for funnel_analysis).  This variable holds the keys we care about.
# The registry above could build on this mechanism.
# (3) Namespace clashes within the summary[] dictionary are a potential problem.
# This could be addressed by not pooling the results of the X_analysis() routines
# into a single dictionary, it could be a dict-of-dicts, which might help
# modularity.
# (4) Similarly, the dump() method could be made more DRY, either by using the
# above idea of a "flavor of analysis that dumps a kind of file", or (more simply)
# a helper routine that dumps certain keys to a file of a given name.
#
# Note that one fundamental assumption is that the ensemble is a bag of interchangeable
# results.  We don't keep track of where a detection came from, and all the reductions
# (like mean, standard deviation, q50) are invariant to the ordering of the inputs.
#
# That said: To add another analysis mode to this goulash of analyses, do this:
# - Write a function, X_analysis, following delta_v_analysis as a model;
# - Put the keys it produces into a _X_keys key in the summary it returns;
# - Call the routine within summarize();
# - Add the "X" to the "key_family" in regroup_and_accum so that means, etc., are found;
# - Add the code segment to dump the summary from these keys to the dump() method.
# The relative ease of incrementally adding another analysis mode is of course the
# reason the above technical debt has accumulated.

import argparse
import sys
import shutil
import glob
import copy
import time
import json
import os
os.environ['OPENBLAS_NUM_THREADS'] = '4' # before "import numpy"
from pathlib import Path
import gc
import csv
import re
import gzip
import warnings
from functools import partial
from collections import defaultdict, Counter, namedtuple, OrderedDict
#import cPickle as pickle
import six.moves.cPickle as pickle
import six
#import multiprocessing.dummy
import multiprocessing as mproc
import numpy as np
from scipy import stats
from scipy.interpolate import interp1d
import astropy.units as u
import astropy.constants as const
from functools import reduce
# this import must work: fail fast if it doesn't
from reduce_drm_tools.PlanetBins import RpLBins
from reduce_drm_tools import utils
from reduce_drm_tools.utils import np_force_string, round_sigfig
from reduce_drm_tools.bins import ReductionBins
from reduce_drm_tools import framework
from reduce_drm_tools.registry import build_analyses
from reduce_drm_tools.drm_format import (
    CHAR_BANDS, is_det, det_entry, is_char, char_entries,
    has_char_info, get_char_time, char_within_band)
strip_units = utils.strip_units


########################################
##
## Globals
##
########################################

# global verbosity mode
VERBOSITY = 0
# global debug-output mode
DEBUG = ''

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
    if isinstance(obj, (complex, np.complex)):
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


class RedirectStreams(object):
    r"""Set stdout and stderr to redirect to the named streams.

    Used for eliminating chatter to stdout upon module creation."""
    def __init__(self, stdout=None, stderr=None):
        self._stdout = stdout or sys.stdout
        self._stderr = stderr or sys.stderr

    def __enter__(self):
        self.old_stdout, self.old_stderr = sys.stdout, sys.stderr
        self.old_stdout.flush(); self.old_stderr.flush()
        sys.stdout, sys.stderr = self._stdout, self._stderr

    def __exit__(self, exc_type, exc_value, traceback):
        self._stdout.flush(); self._stderr.flush()
        sys.stdout = self.old_stdout
        sys.stderr = self.old_stderr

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
            
class SimulationRun(object):
    r'''Load and summarize a simulation: one DRM and its corresponding SPC.'''
    def __init__(self, f, sim_info={}, bins=None, debug='', verbosity=0):
        # bin boundaries (default: those for a default-length mission)
        self.bins = bins if bins is not None else ReductionBins.from_sim_info(sim_info)
        # debug-output selector (string) and verbosity, for the analyses
        self.debug = debug
        self.verbosity = verbosity
        # allow creating a dummy object so that its properties may be queried
        # (this is used in a couple of places)
        if f is None:
            self.drm = []
            self.spc = defaultdict(list)
            # set this one up (we query it later)
            self.spc['nPlans'] = 0
            self.name = 'dummy'
            self.Nstar = 0
            return
        # unpickling python2/numpy pickles within python3 requires this
        pickle_args = {} if sys.version_info.major < 3 else {'encoding': 'latin1'}
        # disabling gc during object construction speeds up by ~30% (12/2017, py 2.7.14)
        gc.disable()
        # drm = pickle.loads(open(f).read())
        drm = pickle.load(open(f, 'rb'), **pickle_args)
        gc.enable()
        # load a spc file
        g = f.replace('pkl', 'spc').replace('/drm/', '/spc/')
        if os.path.isfile(g):
            # spc = pickle.loads(open(g).read())
            spc = pickle.load(open(g, 'rb'), **pickle_args)
        else:
            raise ValueError('Could not find a .spc file to match DRM <%s>' % f)
        # set up object state
        self.sim_info = sim_info # dict of information NOT from the DRM/SPC
        self.name = f
        self.Nstar = len(spc['Name'])
        self.spc = spc
        self.drm = drm
        self.summary = None # place-holder
    
    def ensemble_number(self):
        r'''The seed number of this sim, taken from its DRM filename (-1 if absent).'''
        # FIXME: is there a better way than path manipulation to get this?
        try:
            return int(os.path.splitext(os.path.basename(self.name))[0])
        except (ValueError, TypeError):
            return -1

    def summarize(self, analyses, econo=True):
        r'''Summarize the sim by running each analysis on it.

        Returns a dict of dicts: one dict of results per analysis, by analysis name.
        If econo, delete the DRM and keep only the summary.'''
        summary = framework.run_analyses(analyses, self)
        # delete the base data if asked
        if econo:
            self.drm = None
            self.spc = None
        return summary


# NB: Present in outer scope as a helper for load_and_reduce() below.
def outer_load_and_reduce(f, args=None):
    r'''Load a sim and summarize it into a dict.

    This must be present at the outer scope of the file so it can be loaded
    by a separate process that is created by the multiprocessing module.'''
    if args is not None and args.verbose > 0:
        print('Processing <%s> in pid #%d' % (f, os.getpid()))
    # apply customization to this module-wide class, in case of multiprocessing
    fails = RpLBins.customize_parameters(args.reduce_config)
    if fails:
        # be terse -- one line per job (also, calling process should have warned)
        print(f'{args.progname}: Reduction configuration failed: {len(fails)} keys', file=sys.stderr)
    # NB: bins travel in args, so a spawned worker sees the values set in main()
    sim = SimulationRun(f, sim_info=args.sim_info if args else {},
                        bins=args.bins if args else None,
                        debug=args.debug if args else '',
                        verbosity=args.verbose if args else 0)
    # build the analyses here, in the worker: they are never pickled
    analyses = build_analyses(args.reduce_config if args else None)
    return sim.summarize(analyses)

class EnsembleSummary(object):
    r'''Compute, store, and dump summary information for an ensemble of many simulations.'''
    def __init__(self, in_files, args, lazy=True):
        '''Load an ensemble of simulations.'''
        # filter the .spc files out: some dirs contain both
        sim_files = [f for f in in_files if not f.endswith('.spc')]
        # save some useful state
        self.args = args
        self.bins = args.bins
        self.sim_files = sim_files
        self.Ndrm_actual = len(sim_files) # = 0 if no sims
        # load on __init__ vs. load on reduce
        if lazy:
            # lazy => load the sims only when doing the reduce()
            # just get one run, for the SPC
            if len(sim_files) > 0:
                sims = [SimulationRun(sim_files[0])]
        else:
            # Load the sims all at once
            # THIS IS NO LONGER THE RECOMMENDED PATH
            sims = list(map(SimulationRun, sim_files))
        # Save the sims in the object
        # As a convenience, we insert a "phony" empty sim (DRM/SPC) even if
        # there were no input DRMs.  This allows all the histograms to be
        # initialized to their correct length, etc.
        # NB: Ndrm_actual can = 0, but self.sims will still contain 1 element
        if len(sim_files) == 0:
            self.sims = [SimulationRun(None)]
        else:
            self.sims = sims

    def load_and_reduce(self):
        r'''Load sim drm/spc, reduce each sim, accumulate summaries across sims.'''

        # In general, creates a pool of workers (separate unix processes)
        # (but: if jobs <= 1, it uses ordinary python map() and does no multiprocessing)
        with WorkerMap(self.args.jobs) as map_function:
            # map the load-and-reduce function over each file
            # reductions is a list (one per sim) of dicts-of-dicts (one per analysis)
            # Note: for python3, need to ensure we materialize the list
            reductions = list(map_function(partial(outer_load_and_reduce, args=self.args),
                                      self.sim_files))
        # accumulate the above reductions across sims, into the object state
        self.regroup_and_accum(reductions)

    def regroup_and_accum(self, reductions):
        r'''Accumulate the per-sim analysis results across the ensemble.

        Nothing is returned: results are placed in the object state:
          self.keys, self.results: per-analysis result keys, and ensemble summaries
          self.summary: all the above summaries, plus bin columns, in one flat dict'''
        self.analyses = build_analyses(self.args.reduce_config)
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
        fn = args.outfile % ('pool', 'json')
        pool = self.summary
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
    lazy = True
    ensemble = EnsembleSummary(args.infile, args, lazy=lazy)
    if ensemble.Ndrm_actual == 0:
        print('%s: Warning: no actual DRMs present.' % (args.progname, ))
    # save a reference to the universe (stars and their attributes)
    ensemble.spc = ensemble.sims[0].spc
    ensemble.Nstar = ensemble.sims[0].Nstar
    print('%s: Reducing.' % args.progname)
    ensemble.load_and_reduce()
    print('%s: Dumping.' % args.progname)
    ensemble.dump(args)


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
    parser.add_argument('-j', '--jobs', help=' #jobs, default = %(default)d',
                      type=int, dest='jobs', default=max(1,int(N_CPU*0.35)))
    args = parser.parse_args()
    
    # measure elapsed time
    time_start = time.time()

    # set umask in hopes that files will be group-writable
    os.umask(0o002)

    VERBOSITY = args.verbose
    DEBUG = args.debug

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
    skip_fn = args.outfile % ('skip', 'txt')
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

    infile_print = (args.infile[0] if len(args.infile) > 0 else '(none)') + (' ...' if len(args.infile) > 1 else '')
    print('%s: Reducing %s to %s' % (args.progname, infile_print, args.outfile))

    main(args)
    # measure elapsed time
    time_delta = time.time() - time_start
    print(f'{args.progname}: Done. Elapsed time: {time_delta:.3}s.')

    sys.exit(0)
