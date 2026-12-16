#!/usr/bin/env bash
# Forest network on 1, 2, 4, 8 cores for WALL [min] (default 120), RUN_ARGS but --t-end 1e9: t reached, seconds and
# rhs_seconds in <out>/<model>/ladder_forest/bench/c<cores>/summary.csv. After SETS=forest BUILD_ONLY=1 network_sweep.sh.
set -euo pipefail
source shell-scripts/osg/compile.sh
JOBS=4
source shell-scripts/network_lib.sh
f=$(ls "$NET_DATA/$TAG"/ladder_forest/*/d*.data)
B=$PWD/$OUT/$TAG/ladder_forest/bench
rm -rf "$B"; mkdir -p "$B"
for c in 1 2 4 8; do mkdir "$B/c$c"; cp "$f" "$B/c$c/network.data"; done
cp -r build/network_run build/forest_run build/lib "$B/"
cat > "$B/bench.sub" << EOS
executable              = $PWD/shell-scripts/osg/network_job.sh
arguments               = "${WALL:-120} ${RUN_ARGS/--t-end 1e13/--t-end 1e9}"
initialdir              = $B/c\$(cpus)
transfer_input_files    = network.data, $B/network_run, $B/forest_run, $B/lib
should_transfer_files   = YES
when_to_transfer_output = ON_EXIT
output                  = condor.out
error                   = condor.err
log                     = $B/bench.log
request_cpus            = \$(cpus)
environment             = "OMP_NUM_THREADS=\$(cpus)"
request_memory          = 1GB
request_disk            = 1GB
requirements            = OSGVO_OS_STRING == "RHEL 9"
queue cpus in (1 2 4 8)
EOS
cd "$B" && condor_submit bench.sub
