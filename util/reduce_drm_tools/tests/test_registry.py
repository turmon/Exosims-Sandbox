r'''Unit tests for per-scenario analyses (the "analyses" list in config-reduce.json).

Run from the repository root (with the sandbox's conda environment active):

    python -m unittest discover -s util/reduce_drm_tools/tests -t util -v

Test modules are written to a temporary directory, which stands in for the
sandbox root (the analyses are imported relative to the current directory).
They use their own top-level package name, so they do not mix with the real
Analyses/ directory.  The example in Analyses/Reduction/ is also tested, if
present.
'''

import csv
import importlib
import os
import sys
import tempfile
import textwrap
import unittest

import numpy as np

# util/ on the path, so that reduce_drm_tools is importable
UTIL = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TOP = os.path.dirname(UTIL)
sys.path.insert(0, UTIL)

from reduce_drm_tools import framework as fw                    # noqa: E402
from reduce_drm_tools import registry as reg                    # noqa: E402
from reduce_drm_tools.bins import ReductionBins                 # noqa: E402

PKG = 'RegistryTestPkg'

# test modules, written to TMP/PKG/NAME.py
MODULES = {
    'demo': '''
        import numpy as np
        from reduce_drm_tools import bins as B
        from reduce_drm_tools.framework import Analysis, Flavor, TableSpec

        class Demo(Analysis):
            name = 'demo'
            tables = [TableSpec('demo', Flavor.BINNED, keys=['h_demo_*'],
                                bin_columns=B.mission_time_columns),
                      TableSpec('demo-total', Flavor.SCALAR, keys=['demo_*'])]
            def __init__(self, scale=1.0):
                self.scale = scale
            def analyze(self, ctx):
                n = len(ctx.bins.mission_time) - 1
                return {'h_demo_x': self.scale * np.ones(n), 'demo_n': self.scale}
        ''',
    'two': '''
        from reduce_drm_tools.framework import Analysis
        class A1(Analysis):
            name = 'a1'
            def analyze(self, ctx): return {}
        class A2(Analysis):
            name = 'a2'
            def analyze(self, ctx): return {}
        ''',
    'notone': '''
        class Plain:
            name = 'plain'
        ''',
    'clash': '''
        from reduce_drm_tools.framework import Analysis, Flavor, TableSpec
        class Clash(Analysis):
            name = 'clash'
            tables = [TableSpec('times', Flavor.SCALAR)]
            def analyze(self, ctx): return {}
        ''',
    'reserved': '''
        from reduce_drm_tools.framework import Analysis, Flavor, TableSpec
        class Reserved(Analysis):
            name = 'reserved'
            tables = [TableSpec('info', Flavor.SCALAR)]
            def analyze(self, ctx): return {}
        ''',
    'raiser': '''
        from reduce_drm_tools.framework import Analysis
        class Raiser(Analysis):
            name = 'raiser'
            def analyze(self, ctx):
                return {'x': ctx.drm[0]['no_such_field']}
        ''',
    'dupname': '''
        from reduce_drm_tools.framework import Analysis
        class DupName(Analysis):
            name = 'yield'
            def analyze(self, ctx): return {}
        ''',
    }


def cfg(*entries):
    return {reg.CONFIG_KEY: list(entries)}


def mod(name):
    return f'{PKG}.{name}'


class RootDirCase(unittest.TestCase):
    r'''Run each test with a temporary sandbox root, holding PKG, as the cwd.'''
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        os.makedirs(os.path.join(cls.tmp.name, PKG))
        for name, text in MODULES.items():
            with open(os.path.join(cls.tmp.name, PKG, name + '.py'), 'w') as f:
                f.write(textwrap.dedent(text))
        cls.cwd = os.getcwd()
        cls.path = list(sys.path)
        os.chdir(cls.tmp.name)
        importlib.invalidate_caches()

    @classmethod
    def tearDownClass(cls):
        os.chdir(cls.cwd)
        sys.path[:] = cls.path
        for k in [k for k in sys.modules if k == PKG or k.startswith(PKG + '.')]:
            del sys.modules[k]
        cls.tmp.cleanup()


class TestBuild(RootDirCase):
    def test_no_config_is_builtin(self):
        names = [a.name for a in reg.builtin_analyses()]
        for config in (None, {}, cfg()):
            self.assertEqual([a.name for a in reg.build_analyses(config)], names)

    def test_entry_forms(self):
        n0 = len(reg.builtin_analyses())
        for entry in (mod('demo'), mod('demo') + ':Demo', {'module': mod('demo')},
                      {'module': mod('demo'), 'class': 'Demo', '_comment': 'x'}):
            analyses = reg.build_analyses(cfg(entry))
            self.assertEqual(len(analyses), n0 + 1, entry)
            self.assertEqual(analyses[-1].name, 'demo')
            reg.validate_analyses(analyses)

    def test_params(self):
        a = reg.build_analyses(cfg({'module': mod('demo'), 'params': {'scale': 2.5}}))[-1]
        self.assertEqual(a.scale, 2.5)

    def test_class_chosen_from_several(self):
        a = reg.custom_analyses(cfg(mod('two') + ':A2'))
        self.assertEqual([x.name for x in a], ['a2'])

    def test_errors(self):
        bad = [
            (cfg('NoSuchPkg.nosuch'), 'Could not import'),
            (cfg(mod('demo') + ':Nope'), 'has no class'),
            (cfg(mod('two')), 'exactly one'),
            (cfg(mod('notone')), 'exactly one'),
            (cfg(mod('notone') + ':Plain'), 'not an Analysis subclass'),
            (cfg({'module': mod('demo'), 'params': {'nope': 1}}), 'Could not construct'),
            (cfg({'module': mod('demo'), 'parms': {}}), 'unknown key'),
            (cfg({'class': 'Demo'}), 'no module'),
            (cfg(3), 'string or a mapping'),
            ({reg.CONFIG_KEY: mod('demo')}, 'must be a list'),
            ]
        for config, msg in bad:
            with self.assertRaisesRegex(ValueError, msg, msg=str(config)):
                reg.build_analyses(config)

    def test_validate(self):
        for name, msg in (('clash', 'built-in table'), ('reserved', 'built-in table'),
                          ('dupname', 'Duplicate analysis name')):
            analyses = reg.build_analyses(cfg(mod(name)))
            with self.assertRaisesRegex(ValueError, msg, msg=name):
                reg.validate_analyses(analyses)
        # the same per-scenario analysis twice: a duplicate name
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            reg.validate_analyses(reg.build_analyses(cfg(mod('demo'), mod('demo'))))


class TestSelect(RootDirCase):
    def test_select_names(self):
        analyses = reg.build_analyses(cfg(mod('demo')))
        self.assertEqual(reg.select_names(analyses, custom=True), ['demo'])
        self.assertEqual(reg.select_names(analyses, ['yield*']), ['yield', 'yield_time'])
        # run order, not pattern order
        self.assertEqual(reg.select_names(analyses, ['demo', 'yield'], custom=True), ['yield', 'demo'])
        with self.assertRaisesRegex(ValueError, 'matches no analysis'):
            reg.select_names(analyses, ['nosuch'])
        with self.assertRaisesRegex(ValueError, 'no per-scenario analyses'):
            reg.select_names(reg.build_analyses({}), custom=True)

    def test_build_only(self):
        analyses = reg.build_analyses(cfg(mod('demo')), only=['demo', 'funnel'])
        self.assertEqual([a.name for a in analyses], ['funnel', 'demo'])


class TestAnalysisError(RootDirCase):
    def test_error_context(self):
        a = reg.custom_analyses(cfg(mod('raiser')))
        ctx = fw.SimContext([{}], {'Name': np.array(['s0'])}, name='sims/X/drm/123.pkl',
                            bins=ReductionBins(mission_life=0.25))
        with self.assertRaises(fw.AnalysisError) as cm:
            fw.run_analyses(a, ctx)
        e = cm.exception
        self.assertEqual((e.analysis, e.drm), ('raiser', 'sims/X/drm/123.pkl'))
        self.assertRegex(e.summary, r"^KeyError: 'no_such_field' at .*raiser\.py:6$")
        self.assertIn('Traceback', e.tb_text)
        # it survives the trip from a worker process
        import pickle
        e2 = pickle.loads(pickle.dumps(e))
        self.assertEqual((e2.analysis, e2.summary), (e.analysis, e.summary))


class TestWrite(RootDirCase):
    def test_tables_written(self):
        bins = ReductionBins(mission_life=0.25)   # 2 monthly bins
        n = len(bins.mission_time) - 1
        a = reg.custom_analyses(cfg({'module': mod('demo'), 'params': {'scale': 2.0}}))
        spc = {'Name': np.array(['s0'])}
        ctx = fw.SimContext([], spc, bins=bins)
        reductions = [fw.run_analyses(a, ctx), fw.run_analyses(a, ctx)]
        keys, summ = fw.accumulate(a, reductions)
        env = fw.EnsembleInfo(bins=bins, spc=spc, Nstar=1, n_drm=2)
        with tempfile.TemporaryDirectory() as out:
            tmpl = os.path.join(out, 'reduce-%s.%s')
            fw.write_tables(a, keys, summ, env, tmpl)
            with open(tmpl % ('demo', 'csv')) as f:
                rows = list(csv.reader(f))
            self.assertEqual(rows[0], ['h_det_time_lo', 'h_det_time_hi', 'h_demo_x_mean',
                                       'h_demo_x_std', 'h_demo_x_sem', 'h_demo_x_nEns'])
            self.assertEqual(len(rows), 1 + n)
            self.assertEqual(float(rows[1][2]), 2.0)
            with open(tmpl % ('demo-total', 'csv')) as f:
                rows = list(csv.reader(f))
            self.assertEqual(rows[0][0], 'demo_n_mean')
            self.assertEqual(float(rows[1][0]), 2.0)


@unittest.skipUnless(os.path.isfile(os.path.join(TOP, 'Analyses', 'Reduction', 'example_hz_counts.py')),
                     'no Analyses/Reduction/example_hz_counts.py')
class TestExample(unittest.TestCase):
    r'''The example analysis in Analyses/Reduction, on a synthetic DRM.'''
    def setUp(self):
        self.cwd = os.getcwd()
        os.chdir(TOP)

    def tearDown(self):
        os.chdir(self.cwd)

    def test_example(self):
        config = cfg({'module': 'Analyses.Reduction.example_hz_counts',
                      'params': {'Rp_lo': 0.8, 'Rp_hi': 1.4, 'sma_lo': 0.9, 'sma_hi': 1.7}})
        analyses = reg.build_analyses(config)
        reg.validate_analyses(analyses)
        a = analyses[-1]
        self.assertEqual(a.name, 'hz_counts')
        # two stars (L = 1, 4); planets: 0 in box, 1 too big, 2 in box (sma 2.6 / sqrt(4))
        spc = {'Name': np.array(['s0', 's1']), 'L': np.array([1.0, 4.0]),
               'plan2star': np.array([0, 0, 1]),
               'Rp': np.array([1.0, 3.0, 1.2]), 'a': np.array([1.0, 1.0, 2.6])}
        bins = ReductionBins(mission_life=0.25)
        drm = [
            {'star_ind': 0, 'plan_inds': [0, 1], 'arrival_time': 1.0,
             'det_time': 1.0, 'det_status': [1, 1]},
            {'star_ind': 0, 'plan_inds': [0, 1], 'arrival_time': 40.0,   # a repeat
             'det_time': 1.0, 'det_status': [1, 1],
             'char_mode': {}, 'char_status': [1, 1]},
            {'star_ind': 1, 'plan_inds': [2], 'arrival_time': 45.0,
             'det_time': 1.0, 'det_status': [1]},
            ]
        r = a.analyze(fw.SimContext(drm, spc, bins=bins))
        self.assertEqual(r['hzc_det_uniq'], 2)
        self.assertEqual(r['hzc_char_uniq'], 1)
        np.testing.assert_array_equal(r["h_hzc_det_uniq"], [1, 1])    # bins: 0, 30.5, 61 days
        np.testing.assert_array_equal(r["h_hzc_char_uniq"], [0, 1])


if __name__ == '__main__':
    unittest.main()
