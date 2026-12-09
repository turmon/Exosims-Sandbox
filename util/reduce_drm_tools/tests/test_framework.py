r'''Unit tests for the reduction framework, DRM-format helpers, and analyses.

Run from the repository root (with the sandbox's conda environment active):

    python -m unittest discover -s util/reduce_drm_tools/tests -t util -v

The smoke test of the registered analyses needs a real DRM: it uses the first
ensemble listed in regress/ensembles.txt (see util/dev/reduce-regress.sh), and
is skipped if there is none, or if its DRMs do not unpickle here.
'''

import csv
import gzip
import os
import sys
import tempfile
import unittest
from glob import glob

import numpy as np
import astropy.units as u

# util/ on the path, so that reduce_drm_tools is importable
UTIL = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TOP = os.path.dirname(UTIL)
sys.path.insert(0, UTIL)

from reduce_drm_tools import framework as fw                    # noqa: E402
from reduce_drm_tools import drm_format as df                   # noqa: E402
from reduce_drm_tools.bins import ReductionBins, mission_time_columns  # noqa: E402
from reduce_drm_tools.framework import Analysis, Flavor, TableSpec     # noqa: E402
from reduce_drm_tools.registry import build_analyses           # noqa: E402
from reduce_drm_tools.PlanetBins import RpLBins                 # noqa: E402


class Toy(Analysis):
    r'''A configurable analysis for testing: returns canned results per DRM.'''
    def __init__(self, name, tables, per_drm=()):
        self.name = name
        self.tables = tables
        self.per_drm = list(per_drm)

    def analyze(self, ctx):
        return self.per_drm.pop(0)


def env_for(bins=None):
    return fw.EnsembleInfo(bins=bins or ReductionBins(), spc={'Name': []}, Nstar=0, n_drm=0)


def read_csv(fn):
    opener = gzip.open if fn.endswith('.gz') else open
    with opener(fn, 'rt', newline='') as f:
        return list(csv.reader(f))


class TestTableSpec(unittest.TestCase):
    def test_select_order_and_dedup(self):
        spec = TableSpec('t', Flavor.SCALAR, keys=['exoE_b', 'exoE_*'])
        avail = ['exoE_c', 'other', 'exoE_a', 'exoE_b']
        # explicit name first, then the remaining matches sorted; each key once
        self.assertEqual(spec.select(avail), ['exoE_b', 'exoE_a', 'exoE_c'])

    def test_select_default_is_everything(self):
        self.assertEqual(TableSpec('t', Flavor.SCALAR).select(['b', 'a']), ['a', 'b'])


class TestAccumulate(unittest.TestCase):
    def test_stats_of_vectors(self):
        a = Toy('a', [TableSpec('t', Flavor.SCALAR)])
        reductions = [{'a': {'h': np.array([1.0, 2.0])}},
                      {'a': {'h': np.array([3.0, np.nan])}}]
        keys, summ = fw.accumulate([a], reductions)
        self.assertEqual(keys['a'], ['h'])
        s = summ['a']
        np.testing.assert_allclose(s['h_mean'], [2.0, 2.0])
        np.testing.assert_allclose(s['h_std'], [np.sqrt(2.0), np.nan])
        np.testing.assert_array_equal(s['h_nEns'], [2, 1])
        np.testing.assert_allclose(s['h_q50'], [2.0, 2.0])
        self.assertEqual(set(s), {f'h_{st}' for st in fw.ALL_STATS})

    def test_scalar_quantiles(self):
        a = Toy('a', [])
        keys, summ = fw.accumulate([a], [{'a': {'x': v}} for v in (1.0, 2.0, 3.0, 4.0)])
        self.assertAlmostEqual(summ['a']['x_q25'], 1.75)
        self.assertAlmostEqual(summ['a']['x_mean'], 2.5)

    def test_null_fill(self):
        # a key absent in one DRM is filled with 0 (counts) or NaN (SNRs)
        a = Toy('a', [])
        reductions = [{'a': {'n_red': 2.0, 'snr_red': 10.0, 'h_red': np.array([1.0, 1.0])}},
                      {'a': {}}]
        _, summ = fw.accumulate([a], reductions)
        s = summ['a']
        self.assertEqual(s['n_red_mean'], 1.0)            # (2 + 0) / 2
        self.assertEqual(s['snr_red_mean'], 10.0)         # NaN is skipped
        self.assertEqual(s['snr_red_nEns'], 1)
        np.testing.assert_allclose(s['h_red_mean'], [0.5, 0.5])

    def test_list_concat(self):
        a = Toy('a', [TableSpec('lst', Flavor.LIST, keys=['recs'])])
        reductions = [{'a': {'recs': [{'x': 1}]}}, {'a': {'recs': [{'x': 2}, {'x': 3}]}}]
        _, summ = fw.accumulate([a], reductions)
        self.assertEqual(summ['a']['recs'], [{'x': 1}, {'x': 2}, {'x': 3}])
        self.assertNotIn('recs_mean', summ['a'])

    def test_namespaces_and_flat_clash(self):
        a = Toy('a', [])
        b = Toy('b', [])
        reductions = [{'a': {'x': 1.0}, 'b': {'x': 2.0}}]
        keys, summ = fw.accumulate([a, b], reductions)
        self.assertEqual(summ['a']['x_mean'], 1.0)
        self.assertEqual(summ['b']['x_mean'], 2.0)
        # but they cannot both go in the flat pool
        with self.assertRaises(AssertionError):
            fw.flat_summary([a, b], keys, summ, env_for())


class TestPool(unittest.TestCase):
    def test_skinny_and_full(self):
        a = Toy('a', [TableSpec('t', Flavor.SCALAR, keys=['x']),
                      TableSpec('lst', Flavor.LIST, keys=['recs'])])
        keys, summ = fw.accumulate([a], [{'a': {'x': 1.0, 'recs': [{'r': 1}]}}])
        flat = fw.flat_summary([a], keys, summ, env_for())
        skinny = fw.pool_contents([a], keys, flat)
        self.assertNotIn('recs', skinny)
        self.assertEqual(set(flat) - set(skinny), {'recs'})
        self.assertIs(fw.pool_contents([a], keys, flat, full=True), flat)


class TestWriteTables(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.tmpl = os.path.join(self.tmp.name, 'reduce-%s.%s')

    def tearDown(self):
        self.tmp.cleanup()

    def test_shared_binned_scalar_and_list(self):
        bins = ReductionBins(mission_life=0.25)  # a short mission: 3 monthly bins
        n = len(bins.mission_time) - 1
        a = Toy('a', [TableSpec('times', Flavor.BINNED, keys=['h_*'], bin_columns=mission_time_columns),
                      TableSpec('one', Flavor.SCALAR, keys=['s'], stats=('mean',)),
                      TableSpec('lst', Flavor.LIST, keys=['recs'])])
        b = Toy('b', [TableSpec('times', Flavor.BINNED, bin_columns=mission_time_columns)])
        reductions = [{'a': {'h_a': np.ones(n), 's': 3.0, 'recs': []},
                       'b': {'h_b': np.arange(n + 1.0)}}]   # longer: truncated to the bins
        keys, summ = fw.accumulate([a, b], reductions)
        fw.write_tables([a, b], keys, summ, env_for(bins), self.tmpl)
        rows = read_csv(self.tmpl % ('times', 'csv'))
        self.assertEqual(rows[0][:2], ['h_det_time_lo', 'h_det_time_hi'])
        self.assertIn('h_a_mean', rows[0])
        self.assertIn('h_b_nEns', rows[0])
        self.assertEqual(len(rows), 1 + n)
        rows = read_csv(self.tmpl % ('one', 'csv'))
        self.assertEqual(rows, [['s_mean'], ['3.0']])
        # empty list table: a blank header line, no records
        rows = read_csv(self.tmpl % ('lst', 'csv.gz'))
        self.assertEqual(rows, [[]])

    def test_disagreeing_contributors(self):
        a = Toy('a', [TableSpec('t', Flavor.BINNED, bin_columns=mission_time_columns)])
        b = Toy('b', [TableSpec('t', Flavor.SCALAR)])
        with self.assertRaises(AssertionError):
            fw.gather_tables([a, b])


class TestDrmFormat(unittest.TestCase):
    def test_starshade_layout(self):
        obs = {'det_time': 1.0, 'det_status': [1], 'char_mode': {'lam': 500*u.nm},
               'char_time': 2.0*u.d, 'char_status': [1]}
        self.assertTrue(df.is_det(obs) and df.is_char(obs))
        self.assertIs(df.det_entry(obs), obs)
        self.assertEqual(df.char_entries(obs), [obs])
        self.assertEqual(df.get_char_time(obs), 2.0*u.d)

    def test_coronagraph_layout(self):
        det = {'det_time': 1.0, 'det_status': [1]}
        chars = [{'char_time': 1.0*u.d, 'char_mode': {'lam': 500*u.nm}},
                 {'char_time': 2.0*u.d, 'char_mode': {'lam': 700*u.nm}}]
        obs = {'det_info': [det], 'char_info': chars}
        self.assertIs(df.det_entry(obs), det)
        self.assertIs(df.char_entries(obs), chars)
        self.assertEqual(df.get_char_time(obs), 3.0*u.d)
        self.assertTrue(df.char_within_band(chars[0], 'blue'))
        self.assertTrue(df.char_within_band(chars[1], 'red'))
        self.assertFalse(df.char_within_band(chars[1], 'blue'))

    def test_parallel_chars(self):
        chars = [{'char_time': 1.0*u.d}, {'char_time': 2.0*u.d}]
        obs = {'char_info': chars, 'char_parallel': True}
        self.assertTrue(df.is_char(obs) and df.has_char_info(obs))
        self.assertIs(df.char_entries(obs), chars)
        # simultaneous bands: the longest counts, not the sum
        self.assertEqual(df.get_char_time(obs), 2.0*u.d)
        self.assertEqual(df.get_char_time({**obs, 'char_parallel': False}), 3.0*u.d)

    def test_neither(self):
        obs = {'star_ind': 0}
        self.assertFalse(df.is_det(obs) or df.is_char(obs) or df.has_char_info(obs))


class TestBins(unittest.TestCase):
    def test_mission_life(self):
        self.assertEqual(ReductionBins.from_sim_info(None).mission_life, 5.0)
        b = ReductionBins.from_sim_info({'missionLife': 2.0})
        self.assertEqual(b.mission_time[-1], np.arange(0.0, 366*2.0, 30.5)[-1])
        self.assertEqual(len(b.duration_b0), len(b.duration_b2))


def first_reference_drm():
    r'''A DRM path from the first reference ensemble, or None.'''
    fn = os.path.join(TOP, 'regress', 'ensembles.txt')
    if not os.path.exists(fn):
        return None
    for line in open(fn):
        line = line.split('#')[0].split()
        if line:
            drms = sorted(glob(os.path.join(TOP, line[0], 'drm', '*.pkl')))
            return drms[0] if drms else None
    return None


class TestRegisteredAnalyses(unittest.TestCase):
    r'''Smoke test: every registered analysis, on one real DRM.'''

    # results that no table writes (they appear only in reduce-pool.json and
    # reduce-info.csv)
    POOL_ONLY = {('yield', 'dets_unique'), ('yield', 'chars_unique'), ('yield', 'chars_strict')}

    @classmethod
    def setUpClass(cls):
        path = first_reference_drm()
        if path is None:
            raise unittest.SkipTest('no reference DRM (regress/ensembles.txt)')
        # RpLBins insists on being configured first (as reduce_drms.py does)
        RpLBins.customize_parameters({})
        try:
            cls.ctx = fw.SimContext.load(path, sim_info=None)
        except Exception as e:  # e.g., a numpy/EXOSIMS version mismatch
            raise unittest.SkipTest(f'cannot load {path}: {e}')

    def test_names_unique(self):
        names = [a.name for a in build_analyses()]
        self.assertEqual(len(names), len(set(names)))

    def test_every_result_is_written(self):
        for a in build_analyses():
            with self.subTest(analysis=a.name):
                rv = a.analyze(self.ctx)
                self.assertIsInstance(rv, dict)
                claimed = set()
                for spec in a.tables:
                    claimed.update(spec.select(list(rv)))
                orphans = {k for k in rv if (a.name, k) not in self.POOL_ONLY} - claimed
                self.assertEqual(orphans, set(), 'results that no table writes')


if __name__ == '__main__':
    unittest.main()
