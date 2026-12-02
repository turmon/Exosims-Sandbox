#!/usr/bin/env bash
#
# reduce-regress.sh: regression test for util/reduce_drms.py
#
# Usage:
#   util/dev/reduce-regress.sh [-b] [-j N] [-k] [ENS ...]
#
# Reduces each reference ensemble ENS (a sims/... directory holding drm/ and spc/)
# with the working-tree reduce_drms.py, into a scratch directory, and compares the
# outputs with stored reference outputs using util/dev/reduce_compare.py.
#
# With no ENS, the ensembles are read from regress/ensembles.txt (one per line,
# # comments allowed).  A line may give a conda environment name after the ENS,
# for DRMs that only unpickle under a particular numpy/EXOSIMS; otherwise the
# environment is $REGRESS_ENV (default exo-wshop-2023).  Reference outputs live in regress/ref/NAME, where NAME is
# the ENS path with "/" changed to "__".  The regress/ directory is not tracked.
#
# Options:
#   -b    make baselines: write reference outputs (to regress/ref/NAME) instead of
#         comparing.  Do this at the pre-refactor commit.
#   -j N  parallel jobs for reduce_drms.py (default 8)
#   -k    keep the scratch outputs (in regress/new/NAME) after a passing comparison
#   -t    extra arguments for reduce_compare.py, e.g. -t "--rtol 1e-6"
#
# Exit status: 0 if all ensembles pass, 1 otherwise.

set -euo pipefail

PROG=$(basename "$0")
TOP=$(cd "$(dirname "$0")/../.." && pwd)
cd "$TOP"

REGRESS=regress
DEFAULT_ENV=${REGRESS_ENV:-exo-wshop-2023}
CONDA_BASE=$(conda info --base 2>/dev/null || echo /Applications/Anaconda/anaconda3)
BASELINE=0
JOBS=8
KEEP=0
CMP_ARGS=""

while getopts "bj:kt:h" opt; do
    case $opt in
        b) BASELINE=1 ;;
        j) JOBS=$OPTARG ;;
        k) KEEP=1 ;;
        t) CMP_ARGS=$OPTARG ;;
        h) sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "$PROG: bad option (try -h)" >&2; exit 2 ;;
    esac
done
shift $((OPTIND - 1))

if [ $# -gt 0 ]; then
    ENSEMBLES=("$@")
else
    if [ ! -f $REGRESS/ensembles.txt ]; then
        echo "$PROG: no ENS given, and no $REGRESS/ensembles.txt" >&2
        exit 2
    fi
    mapfile -t ENSEMBLES < <(sed -e 's/#.*//' -e '/^[[:space:]]*$/d' $REGRESS/ensembles.txt)
fi

n_fail=0
for line in "${ENSEMBLES[@]}"; do
    read -r ens env_name _ <<< "$line"
    env_name=${env_name:-$DEFAULT_ENV}
    PY=$CONDA_BASE/envs/$env_name/bin/python
    if [ ! -x "$PY" ]; then
        echo "$PROG: FAIL: no python for conda env $env_name ($PY)" >&2
        n_fail=$((n_fail + 1))
        continue
    fi
    ens=${ens%/}
    name=${ens//\//__}
    if [ ! -d "$ens/drm" ]; then
        echo "$PROG: FAIL: no drm/ in $ens" >&2
        n_fail=$((n_fail + 1))
        continue
    fi
    if [ $BASELINE = 1 ]; then
        out=$REGRESS/ref/$name
    else
        out=$REGRESS/new/$name
    fi
    rm -rf "$out"
    mkdir -p "$out"
    echo "=== $PROG: reducing $ens -> $out  [$env_name]"
    log=$out/reduce.log
    # --pool-full: the baselines' reduce-pool.json holds the lists of records
    if ! "$PY" util/reduce_drms.py --pool-full -j "$JOBS" -O "$out/reduce-%s.%s" "$ens/drm" > "$log" 2>&1; then
        echo "$PROG: FAIL: reduce_drms.py failed on $ens; tail of $log:" >&2
        tail -20 "$log" >&2
        n_fail=$((n_fail + 1))
        continue
    fi
    if [ $BASELINE = 1 ]; then
        git rev-parse HEAD > "$out/COMMIT"
        echo "    baseline written ($(ls "$out" | grep -c '^reduce-') files)"
        continue
    fi
    ref=$REGRESS/ref/$name
    if [ ! -d "$ref" ]; then
        echo "$PROG: FAIL: no reference outputs in $ref (run with -b first)" >&2
        n_fail=$((n_fail + 1))
        continue
    fi
    # shellcheck disable=SC2086
    if "$PY" util/dev/reduce_compare.py $CMP_ARGS "$ref" "$out"; then
        [ $KEEP = 1 ] || rm -rf "$out"
    else
        n_fail=$((n_fail + 1))
        echo "    (outputs kept in $out)"
    fi
done

if [ $BASELINE = 0 ]; then
    if [ $n_fail -gt 0 ]; then
        echo "$PROG: $n_fail of ${#ENSEMBLES[@]} ensembles FAILED"
        exit 1
    fi
    echo "$PROG: all ${#ENSEMBLES[@]} ensembles passed"
fi
exit $((n_fail > 0))
