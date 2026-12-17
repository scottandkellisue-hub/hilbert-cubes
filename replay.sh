#!/usr/bin/env bash
# Temporary reruns, without altering the archived source or recorded outputs.
set -euo pipefail
cd -- "$(dirname -- "$0")"
test "$#" = 1 || { echo "Usage: bash replay.sh {sample|checks|joint|cuts|main|ordered|original|all}" >&2; exit 2; }
mode=$1
case "$mode" in
  sample|checks|joint|cuts|main|ordered|original|all) ;;
  *) echo "Choose sample, checks, joint, cuts, main, ordered, original, or all" >&2; exit 2;;
esac
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
export OMP_NUM_THREADS=$(printenv OMP_NUM_THREADS || echo 4)
compiler=$(printenv CXX || echo g++)
build_program() {
    "$compiler" -O3 -std=c++17 -fopenmp "$@"
}
replay_core() {
    local exe=$1 record=$2 d=$3 D=$4 q=$5
    shift 5
    printf 'Checking %s\n' "$record"
    "$exe" "$d" "$D" "$q" "$scratch/run" "$@" 2>"$scratch/run.log" ||
      { cat "$scratch/run.log" >&2; return 1; }
    cmp "$scratch/run.axes" "$record.axes"
    cmp "$scratch/run.counts" "$record.counts"
}
if [[ "$mode" == sample || "$mode" == all ]]; then
    build_program source/core.cpp -o "$scratch/general"
    replay_core "$scratch/general" logs/v32/s27 8 32000 31 27 37
    grep -Fx '780 1092 1530 2090 2772 3828 6510 11970' "$scratch/run.axes"
    build_program tests/starts_graph.cpp -o "$scratch/graph"
    "$scratch/graph" >"$scratch/g"
    cmp logs/starts_graph.txt "$scratch/g"
fi
if [[ "$mode" == checks || "$mode" == all ]]; then
    python3 source/base_case.py >"$scratch/base"
    cmp logs/base_case.txt "$scratch/base"
    python3 source/blocks.py >"$scratch/blocks"
    cmp logs/blocks.txt "$scratch/blocks"
    python3 source/peaks.py >"$scratch/peaks"
    cmp logs/peaks.txt "$scratch/peaks"
    build_program tests/signed_peaks.cpp -o "$scratch/signed_peaks"
    "$scratch/signed_peaks" >"$scratch/peak2"
    cmp logs/signed_peaks.txt "$scratch/peak2"
    tail -n +2 "$scratch/peaks" | cut -d ' ' -f1-4 >"$scratch/peak4"
    cmp "$scratch/peak4" "$scratch/peak2"
    build_program source/mod385.cpp -o "$scratch/mod385"
    "$scratch/mod385" >"$scratch/m"
    cmp logs/mod385.txt "$scratch/m"
    python3 source/cross385.py >"$scratch/crt"
    cmp logs/cross385.txt "$scratch/crt"
    build_program tests/tables.cpp -o "$scratch/tables"
    "$scratch/tables" >"$scratch/t"
    cmp logs/tables.txt "$scratch/t"
    build_program source/core31.cpp -o "$scratch/signed"
    python3 tests/oracle.py "$scratch/signed" >"$scratch/small"
    cmp logs/oracle.txt "$scratch/small"
    build_program original/wheel_checks.cpp -o "$scratch/wheels"
    "$scratch/wheels" >"$scratch/w" 2>&1
    cmp original/wheel_checks.txt "$scratch/w"
    build_program original/prefix_checks.cpp -o "$scratch/prefix"
    "$scratch/prefix" >"$scratch/p" 2>&1
    cmp original/prefix_checks.txt "$scratch/p"
    python3 source/prime_starts.py 8 32000 67 >"$scratch/prime"
    cmp logs/prime_starts.txt "$scratch/prime"
    build_program tests/starts_graph.cpp -o "$scratch/graph"
    "$scratch/graph" >"$scratch/g"
    cmp logs/starts_graph.txt "$scratch/g"
    for item in '2 6 3' '3 30 7' '4 80 7' '5 300 17' '6 1236 31' '7 7790 59'; do
        read -r d D q <<<"$item"
        python3 source/prime_starts.py "$d" "$D" "$q" >"$scratch/prime"
        cmp "logs/lower/base$d.txt" "$scratch/prime"
    done
    build_program source/overlap.cpp -o "$scratch/overlap"
    "$scratch/overlap" >"$scratch/overlap.axes" 2>"$scratch/overlap.log"
    cmp logs/overlap.axes "$scratch/overlap.axes"
    build_program source/core.cpp -o "$scratch/core"
    replay_core "$scratch/core" logs/check7 7 7792 43
fi
if [[ "$mode" == joint || "$mode" == all ]]; then
    python3 source/mixed.py >"$scratch/mixed.txt"
    cmp logs/mixed.txt "$scratch/mixed.txt"
    build_program source/joint.cpp -o "$scratch/joint"
    "$scratch/joint" >"$scratch/joint.txt"
    cmp logs/joint.txt "$scratch/joint.txt"
    python3 source/projections.py "$scratch/data" >"$scratch/pairs.txt"
    cmp logs/projections.txt "$scratch/pairs.txt"
    build_program tests/join_projections.cpp -o "$scratch/join"
    "$scratch/join" <"$scratch/data" >"$scratch/join.txt"
    cmp logs/join_projections.txt "$scratch/join.txt"
fi
if [[ "$mode" == cuts || "$mode" == all ]]; then
    build_program source/core.cpp -o "$scratch/core"
    build_program source/core29.cpp -o "$scratch/core29"
    for item in '3 7 32' '4 7 82' '5 11 302' '6 11 760' '6 13 1238' \
                '7 11 1600' '7 13 2350' '7 17 3450' '7 19 4500' '7 23 6000' '7 29 7792' \
                '8 5 958' '8 7 1658' '8 11 3100' '8 13 4600' '8 17 6800' '8 19 9400' '8 23 13500';do
        read -r d q D <<<"$item"
        folder=lower
        if [[ "$d" == 8 ]]; then folder=profile; fi
        replay_core "$scratch/core" "logs/$folder/k$d-q$q-d$D" "$d" "$D" "$q"
    done
    for ((i=0;i<17;i++));do
        printf -v key 't%02d' "$i"
        replay_core "$scratch/core29" "logs/q29/$key" 8 22096 29 "$i" 17
    done
fi
if [[ "$mode" == main || "$mode" == all ]]; then
    build_program source/core31.cpp -o "$scratch/signed"
    for ((i=0;i<37;i++)); do
        printf -v key 's%02d' "$i"
        replay_core "$scratch/signed" "logs/v32/$key" 8 32000 31 "$i" 37
    done
fi
if [[ "$mode" == ordered || "$mode" == all ]]; then
    for item in '7 19 9400' '8 23 13500'; do
        read -r length q D <<<"$item"
        build_program -DLENGTH="$length" source/ordered.cpp -o "$scratch/order"
        "$scratch/order" "$D" 8 >"$scratch/order.txt" 2>"$scratch/order.log"
        LC_ALL=C sort "$scratch/order.txt" >"$scratch/actual"
        LC_ALL=C sort "logs/ordered/q$q.txt" >"$scratch/expected"
        cmp "$scratch/actual" "$scratch/expected"
    done
    build_program source/ordered29.cpp -o "$scratch/order29"
    for ((i=0;i<31;i++));do
        printf -v key 'part%02d' "$i"
        "$scratch/order29" "$i" 31 >"$scratch/out" 2>"$scratch/run.log"
        LC_ALL=C sort "$scratch/out" >"$scratch/actual"
        LC_ALL=C sort "logs/ordered29/$key.axes" >"$scratch/expected"
        cmp "$scratch/actual" "$scratch/expected"
    done
fi
if [[ "$mode" == original || "$mode" == all ]]; then
    build_program original/cube_bound.cpp -o "$scratch/first"
    build_program original/cube_checked.cpp -o "$scratch/guarded"
    "$scratch/guarded" 7792 7 >"$scratch/seen7" 2>"$scratch/trace7"
    "$scratch/guarded" 116306 8 2250 2442 4550 11220 18354 21840 23310 32340 >"$scratch/seen8" 2>"$scratch/trace8"
    grep -Fx '7792 : 190 330 462 1020 1092 1890 2808' "$scratch/seen7"
    grep -Fx '116306 : 2250 2442 4550 11220 18354 21840 23310 32340' "$scratch/seen8"
    "$scratch/guarded" 16000 8 >"$scratch/short" 2>"$scratch/trace16"
    test ! -s "$scratch/short"
    "$scratch/first" 32000 8 >"$scratch/hits" 2>"$scratch/trace"
    test ! -s "$scratch/hits"
    grep '  1: ' original/search.txt >"$scratch/expected"
    grep '  1: ' "$scratch/trace" >"$scratch/actual"
    cmp "$scratch/actual" "$scratch/expected"
fi
echo "Replay passed for $mode."
