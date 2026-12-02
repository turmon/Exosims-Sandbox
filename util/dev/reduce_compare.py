#!/usr/bin/env python
r'''reduce_compare.py: compare two directories of reduce_drms.py outputs, with tolerance

## Usage
```
  reduce_compare.py [-v] [--rtol R] [--atol A] [-n N] BASE_DIR NEW_DIR
```

## Arguments

* `BASE_DIR`: directory holding reference outputs (`reduce-*.csv`, `reduce-*.csv.gz`,
  `reduce-pool.json`), typically made by the pre-refactor code
* `NEW_DIR`: directory holding outputs to check against them

## Options
```
  --rtol R  relative tolerance for numeric cells (default %(rtol)g)
  --atol A  absolute tolerance for numeric cells (default %(atol)g)
  -n N      show at most N mismatched cells per file (default 5)
  -v        verbose: also list files that matched
```

## Rules

Every reduce output file in BASE_DIR must exist in NEW_DIR with the same name, and:

* CSV: the same set of column names (order may differ), the same number of rows,
  and, cell by cell, numeric values within tolerance (`np.isclose`, NaN == NaN), else
  identical strings.  Files listed in VOLATILE_FIELDS skip those columns.
* Gzipped CSV (the per-row list tables): rows are compared as a multiset (sorted),
  because their order follows the order DRMs were processed in.
* reduce-pool.json: every key in BASE_DIR's must be present, and leaves compared as
  above; lists of records are compared as a multiset.  Keys only in NEW_DIR's are
  reported, but are not failures (the pool is a superset dump).
* Other reduce-*.json files (script, outspec copies): identical content.

Extra files in NEW_DIR are reported but are not failures.
Exit status is 0 if everything matched, 1 if not, 2 on usage error.
'''

import argparse
import csv
import gzip
import json
import math
import os
import sys
from glob import glob

import numpy as np

DEFAULT_RTOL = 1e-9
DEFAULT_ATOL = 1e-12

# per-file columns that legitimately differ run to run
VOLATILE_FIELDS = {
    'reduce-info.csv': {'runtime', 'user'},
}


class Mismatch(Exception):
    pass


def to_number(s):
    r'''Parse s as a float, or return None if it is not numeric.'''
    if isinstance(s, bool):
        return None
    if isinstance(s, (int, float)):
        return float(s)
    if not isinstance(s, str):
        return None
    try:
        return float(s)
    except ValueError:
        return None


class Comparer:
    def __init__(self, rtol, atol, max_show):
        self.rtol = rtol
        self.atol = atol
        self.max_show = max_show

    def cell_equal(self, a, b):
        r'''Compare two scalar cells: numerically if both parse, else as strings.

        Same rule as np.isclose(x, y, rtol, atol, equal_nan=True), but in plain
        Python with an exact-match fast path: per-call numpy overhead dominates
        when comparing millions of cells.'''
        if a == b and type(a) is type(b):
            return True
        x, y = to_number(a), to_number(b)
        if x is not None and y is not None:
            if math.isnan(x) or math.isnan(y):
                return math.isnan(x) and math.isnan(y)
            if math.isinf(x) or math.isinf(y):
                return x == y
            return abs(x - y) <= self.atol + self.rtol * abs(y)
        return a == b

    @staticmethod
    def rel_err(a, b):
        x, y = to_number(a), to_number(b)
        if x is None or y is None or math.isnan(x) or math.isnan(y):
            return None
        return abs(x - y), abs(x - y) / max(abs(x), abs(y), 1e-300)

    # -- CSV ------------------------------------------------------------------

    @staticmethod
    def read_csv(fn):
        opener = gzip.open if fn.endswith('.gz') else open
        with opener(fn, 'rt', newline='') as f:
            rdr = csv.reader(f)
            rows = list(rdr)
        if not rows:
            return [], []
        header, body = rows[0], rows[1:]
        # a file with no records may hold just a blank header line
        if header == [] or header == ['']:
            header = []
        return header, body

    def compare_csv(self, fn_base, fn_new):
        name = os.path.basename(fn_base)
        skip = VOLATILE_FIELDS.get(name, set())
        h1, b1 = self.read_csv(fn_base)
        h2, b2 = self.read_csv(fn_new)
        problems = []
        s1, s2 = set(h1) - skip, set(h2) - skip
        if s1 != s2:
            missing = sorted(s1 - s2)
            extra = sorted(s2 - s1)
            if missing:
                problems.append(f'missing columns ({len(missing)}): {", ".join(missing[:10])}'
                                + (' ...' if len(missing) > 10 else ''))
            if extra:
                problems.append(f'extra columns ({len(extra)}): {", ".join(extra[:10])}'
                                + (' ...' if len(extra) > 10 else ''))
        if len(b1) != len(b2):
            problems.append(f'row count {len(b1)} vs {len(b2)}')
        if problems:
            raise Mismatch('; '.join(problems))
        cols = [c for c in h1 if c not in skip]
        i1 = [h1.index(c) for c in cols]
        i2 = [h2.index(c) for c in cols]
        r1 = [[row[i] if i < len(row) else '' for i in i1] for row in b1]
        r2 = [[row[i] if i < len(row) else '' for i in i2] for row in b2]
        if fn_base.endswith('.gz'):
            # list table: order of rows follows DRM processing order
            r1.sort()
            r2.sort()
        bad = []
        worst = (0.0, 0.0)
        for k, (row1, row2) in enumerate(zip(r1, r2)):
            for c, a, b in zip(cols, row1, row2):
                if not self.cell_equal(a, b):
                    bad.append((k, c, a, b))
                    e = self.rel_err(a, b)
                    if e:
                        worst = (max(worst[0], e[0]), max(worst[1], e[1]))
        if bad:
            lines = [f'{len(bad)} mismatched cells (max abs err {worst[0]:.3g}, max rel err {worst[1]:.3g})']
            for k, c, a, b in bad[:self.max_show]:
                lines.append(f'    row {k}, {c}: {a!r} vs {b!r}')
            raise Mismatch('\n'.join(lines))
        return f'{len(cols)} columns x {len(r1)} rows'

    # -- JSON -----------------------------------------------------------------

    @staticmethod
    def canonical(x):
        r'''A sort key for records in a list compared as a multiset.'''
        return json.dumps(x, sort_keys=True, default=str)

    def compare_tree(self, a, b, path, bad):
        if isinstance(a, dict) and isinstance(b, dict):
            ka, kb = set(a), set(b)
            for k in sorted(ka - kb):
                bad.append((f'{path}.{k}', 'missing in new', ''))
            for k in sorted(kb - ka):
                bad.append((f'{path}.{k}', '', 'extra in new'))
            for k in sorted(ka & kb):
                self.compare_tree(a[k], b[k], f'{path}.{k}', bad)
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                bad.append((path, f'len {len(a)}', f'len {len(b)}'))
                return
            if a and all(isinstance(x, dict) for x in a):
                a = sorted(a, key=self.canonical)
                b = sorted(b, key=self.canonical)
            for k, (x, y) in enumerate(zip(a, b)):
                self.compare_tree(x, y, f'{path}[{k}]', bad)
        else:
            if not self.cell_equal(a, b):
                bad.append((path, a, b))

    def compare_json(self, fn_base, fn_new):
        with open(fn_base) as f:
            j1 = json.load(f)
        with open(fn_new) as f:
            j2 = json.load(f)
        bad = []
        self.compare_tree(j1, j2, '', bad)
        # keys added in the new pool are additive, so not failures; report them
        extra = [p for p, a, b in bad if b == 'extra in new']
        bad = [x for x in bad if x[2] != 'extra in new']
        if extra:
            print(f'note  {os.path.basename(fn_new)}: {len(extra)} keys only in new: '
                  + ', '.join(p.lstrip('.') for p in extra[:8]) + (' ...' if len(extra) > 8 else ''))
        if bad:
            lines = [f'{len(bad)} mismatched leaves']
            for p, a, b in bad[:self.max_show]:
                lines.append(f'    {p}: {str(a)[:60]!r} vs {str(b)[:60]!r}')
            raise Mismatch('\n'.join(lines))
        return f'{len(j1) if isinstance(j1, dict) else 1} top-level keys'

    def compare_exact(self, fn_base, fn_new):
        with open(fn_base, 'rb') as f1, open(fn_new, 'rb') as f2:
            if f1.read() != f2.read():
                raise Mismatch('contents differ')
        return 'identical'

    # -- driver ---------------------------------------------------------------

    def compare_file(self, fn_base, fn_new):
        base = os.path.basename(fn_base)
        if base.endswith('.csv') or base.endswith('.csv.gz'):
            return self.compare_csv(fn_base, fn_new)
        if base == 'reduce-pool.json':
            return self.compare_json(fn_base, fn_new)
        return self.compare_exact(fn_base, fn_new)


def reduce_outputs(d):
    pats = ['reduce-*.csv', 'reduce-*.csv.gz', 'reduce-*.json']
    return sorted({os.path.basename(p) for pat in pats for p in glob(os.path.join(d, pat))})


def main(args):
    cmp = Comparer(args.rtol, args.atol, args.n)
    base_files = reduce_outputs(args.base)
    new_files = set(reduce_outputs(args.new))
    if not base_files:
        print(f'{args.progname}: no reduce outputs in {args.base}', file=sys.stderr)
        return 2
    n_fail = 0
    for name in base_files:
        fn_base = os.path.join(args.base, name)
        fn_new = os.path.join(args.new, name)
        if name not in new_files:
            print(f'FAIL  {name}: missing in {args.new}')
            n_fail += 1
            continue
        try:
            msg = cmp.compare_file(fn_base, fn_new)
            if args.verbose:
                print(f'ok    {name}: {msg}')
        except Mismatch as e:
            print(f'FAIL  {name}: {e}')
            n_fail += 1
    for name in sorted(new_files - set(base_files)):
        print(f'note  {name}: only in {args.new}')
    status = 'FAILED' if n_fail else 'passed'
    print(f'{args.progname}: {status}: {len(base_files) - n_fail} of {len(base_files)} files matched '
          f'(rtol={args.rtol:g}, atol={args.atol:g})')
    return 1 if n_fail else 0


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Compare reduce_drms.py outputs in two directories, with numeric tolerance.',
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('base', metavar='BASE_DIR', help='reference outputs')
    parser.add_argument('new', metavar='NEW_DIR', help='outputs to check')
    parser.add_argument('--rtol', type=float, default=DEFAULT_RTOL,
                        help='relative tolerance (default %(default)g)')
    parser.add_argument('--atol', type=float, default=DEFAULT_ATOL,
                        help='absolute tolerance (default %(default)g)')
    parser.add_argument('-n', type=int, default=5, help='max mismatches shown per file')
    parser.add_argument('-v', '--verbose', action='store_true', help='also list matching files')
    args = parser.parse_args()
    args.progname = os.path.basename(sys.argv[0])
    sys.exit(main(args))
