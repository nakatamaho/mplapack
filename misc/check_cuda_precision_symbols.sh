#!/usr/bin/env bash
# Unlike the single-library check, catch private helpers exported by two
# precisions. Compare mangled names (including hidden archive definitions).
set -euo pipefail
export LC_ALL=C
nm=$1
shift
for lib in "$@"; do
    "$nm" -g --defined-only "$lib" | awk -v lib="$lib" '
        $2 ~ /^[ABCDGIRST]$/ { print $3, lib }
    '
done | awk '
    # Existing precision-independent LAPACK entry points only.
    /^_Z(6Rlasdt|8iMladiag|8iMlaprec|9iMlatrans|8iMlauplo)/ { next }
    $1 in owner && owner[$1] != $0 {
        print "duplicate strong CUDA symbol:", owner[$1], $0
        failed = 1
    }
    { owner[$1] = $0 }
    END { exit failed }
' | c++filt
