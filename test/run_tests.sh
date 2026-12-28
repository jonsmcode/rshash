#!/bin/bash
# runs test_threshold on all configurations and thresholds, one process per (configuration, threshold), JOBS at a time
#   test/run_tests.sh [test_threshold binary]        JOBS=32 THRESHOLDS="0 1 2 ..." CPUS=<cpu list>
BIN=${1:-$(dirname "$0")/../build/test/test_threshold}
OUT=$(mktemp -d); trap 'rm -rf "$OUT"' EXIT
export BIN OUT
for t in ${THRESHOLDS:-0 1 2 3 4 6 9 17 33 100 1000}; do
  for c in shapes-4 shapes-3 shapes-2 shapes-mirrored shape-sym shape-asym shape-long shape-two-runs shape-weight-32 k31 k27 k25 k21 k15; do
    echo "$c $t"
  done
done | ${CPUS:+taskset -c $CPUS} xargs -P "${JOBS:-32}" -L 1 bash -c '"$BIN" --only "$0" -t "$1" > "$OUT/$0.$1" 2>&1 || { echo "FAILED $0 -t $1: $(grep -m1 -E "MISMATCH|FAIL|ERROR" "$OUT/$0.$1")"; }'
cat "$OUT"/* | awk '/configurations passed/{split($1,a,"/"); p+=a[1]; n+=a[2]} END{print p "/" n " configurations passed"; exit p!=n || n==0}'
