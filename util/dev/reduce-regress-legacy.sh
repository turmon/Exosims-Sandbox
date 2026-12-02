#!/usr/bin/env bash
#
# reduce-regress-legacy.sh: compare new vs legacy reduction of one ensemble
#
# Usage:
#   util/dev/reduce-regress-legacy.sh [-c] [-j N] [-p PYTHON] [-d DIR] [-t "ARGS"] ENS
#
# Reduces the ensemble ENS (a sims/... directory holding drm/) twice, with
# util/reduce_drms_legacy.py (the pre-refactor reducer) and with util/reduce_drms.py,
# into a fresh temporary directory (not under sims/), and compares the two sets of
# outputs, within a float tolerance, using util/dev/reduce_compare.py.
# The legacy outputs are the reference.
#
# This is what "make S=... reduce-regress" runs.
#
# The temporary directory holds legacy/ and new/ (outputs and reduce.log for
# each) and INFO (ensemble, commit, python).  It is kept, so the outputs can be
# inspected, unless -c is given and the comparison passes.
#
# Options:
#   -c         clean: remove the temporary directory if the comparison passes
#   -j N       parallel jobs for both reducers (default: each reducer's own default)
#   -p PYTHON  python interpreter for the reducers and the comparison
#              (default: "python" on PATH, as "make reduce" uses).  For DRMs that
#              only unpickle under a given environment, e.g.:
#                -p "$(conda info --base)/envs/exo310/bin/python"
#   -d DIR     parent directory for the temporary directory (default: $TMPDIR or /tmp)
#   -t "ARGS"  extra arguments for reduce_compare.py, e.g. -t "--rtol 1e-6"
#
# The last line of output is a summary:
#   reduce-regress: PASS (ENS vs legacy@SHA)    or    reduce-regress: FAIL (...)
# where SHA is the commit of this checkout (with -dirty if it has local changes).
#
# Exit status: 0 = pass, 1 = fail, 2 = usage error.
#
# For testing the harness itself, the environment variables REGRESS_LEGACY_PROG
# and REGRESS_NEW_PROG replace the two reducer programs.

set -euo pipefail

PROG=$(basename "$0")
TOP=$(cd "$(dirname "$0")/../.." && pwd)

CLEAN=0
JOBS=""
PY=python
PARENT=${TMPDIR:-/tmp}
CMP_ARGS=""
LEGACY_PROG=${REGRESS_LEGACY_PROG:-util/reduce_drms_legacy.py}
NEW_PROG=${REGRESS_NEW_PROG:-util/reduce_drms.py}

usage() { echo "$PROG: $1 (try -h)" >&2; exit 2; }

while getopts "cj:p:d:t:h" opt; do
    case $opt in
        c) CLEAN=1 ;;
        j) JOBS=$OPTARG ;;
        p) PY=$OPTARG ;;
        d) PARENT=$OPTARG ;;
        t) CMP_ARGS=$OPTARG ;;
        h) sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) usage "bad option" ;;
    esac
done
shift $((OPTIND - 1))

[ $# -eq 1 ] || usage "need exactly one ensemble ENS"
ENS=${1%/}

cd "$TOP"
[ -d "$ENS/drm" ] || usage "no drm/ in $ENS: not an ensemble"
command -v "$PY" > /dev/null || usage "no python interpreter $PY"
[ -d "$PARENT" ] || usage "no directory $PARENT for the temporary directory"
JOBS_ARG=()
[ -z "$JOBS" ] || JOBS_ARG=(-j "$JOBS")

# commit of this checkout, for the record
SHA=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)
if [ "$SHA" != unknown ] && ! git diff --quiet HEAD -- 2>/dev/null; then
    SHA=$SHA-dirty
fi

OUT=$(mktemp -d "$PARENT/reduce-regress.$(basename "$ENS").XXXXXX")
mkdir "$OUT/legacy" "$OUT/new"
{
    echo "ensemble: $ENS"
    echo "commit:   $(git rev-parse HEAD 2>/dev/null || echo unknown) ($SHA)"
    echo "python:   $(command -v "$PY")"
    echo "legacy:   $LEGACY_PROG"
    echo "new:      $NEW_PROG"
    echo "date:     $(date)"
} > "$OUT/INFO"

finish() {
    # $1 = PASS or FAIL
    if [ "$1" = PASS ] && [ $CLEAN = 1 ]; then
        rm -rf "$OUT"
        echo "$PROG: removed $OUT"
    else
        echo "$PROG: outputs in $OUT"
    fi
    echo "reduce-regress: $1 ($ENS vs legacy@$SHA)"
    if [ "$1" = PASS ]; then exit 0; else exit 1; fi
}

# reduce NAME PROG [ARGS...]: reduce ENS into $OUT/NAME with PROG
reduce() {
    local name=$1 prog=$2
    shift 2
    local log=$OUT/$name/reduce.log
    echo "=== $PROG: reducing with $prog -> $OUT/$name"
    if ! "$PY" "$prog" "$@" ${JOBS_ARG[@]+"${JOBS_ARG[@]}"} \
            -O "$OUT/$name/reduce-%s.%s" "$ENS/drm" > "$log" 2>&1; then
        echo "$PROG: $prog failed on $ENS; tail of $log:" >&2
        tail -20 "$log" >&2
        return 1
    fi
}

reduce legacy "$LEGACY_PROG" || finish FAIL
# --pool-full: the legacy reduce-pool.json holds the lists of records
reduce new "$NEW_PROG" --pool-full || finish FAIL

echo "=== $PROG: comparing legacy/ (reference) with new/"
# shellcheck disable=SC2086
if "$PY" util/dev/reduce_compare.py $CMP_ARGS "$OUT/legacy" "$OUT/new"; then
    finish PASS
else
    finish FAIL
fi
