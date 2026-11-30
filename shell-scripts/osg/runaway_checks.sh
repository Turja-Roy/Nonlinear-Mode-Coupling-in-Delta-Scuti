#!/usr/bin/env bash
# Do the runaways of dsct_M2.0_T7696 depend on the energy cap or on the start? The largest network of each
# one-parent ladder that runs away at every N (its parent has no pair with gamma_p + gamma_b + gamma_c > 0),
# run twice more, everything else as in the ladder (seed 1, t_end 1e13 s, rtol 1e-8):
#   <ladder>_d<N>_cap   energy cap 1e-1 E_star instead of 1e-2
#   <ladder>_d<N>_eth   parent at 0.9 E_th (the lowest threshold of its pairs), daughters at 0.1 of that
# On the OSPool; run it on the access point, from the repository:
#
#   shell-scripts/osg/runaway_checks.sh
#
# One 1-core job a run, with its own copy of network_run and its libraries; the DAG's final step plots every
# run and writes post.log (shell-scripts/osg/network_checks.sh post). Outputs:
# out/networks/dsct_M2.0_T7696/checks/runaway/<run>/. It refuses to start if that folder exists.

set -euo pipefail
source shell-scripts/osg/compile.sh
JOBS=4
WALL=${WALL:-1800}
source shell-scripts/network_lib.sh   # OUT, TAG
C=$PWD/$OUT/$TAG/checks/runaway
[[ -e $C ]] && { echo "$C exists: move it away to run the checks again"; exit 1; }
J=$C/condor
mkdir -p "$J"
cp -r build/network_run build/lib "$J/"
cat > "$J/runs.sub" << EOF
executable              = $PWD/shell-scripts/osg/network_job.sh
arguments               = "$WALL \$(args)"
initialdir              = \$(dir)
transfer_input_files    = network.data, $J/network_run, $J/lib
should_transfer_files   = YES
when_to_transfer_output = ON_EXIT
output                  = condor.out
error                   = condor.err
log                     = $J/runs.log
request_cpus            = 1
request_memory          = 1GB
request_disk            = 1GB
# the access point's OS, for its glibc
requirements            = OSGVO_OS_STRING == "RHEL 9"
+JobDurationCategory    = "Long"
queue
EOF
{
    for n in l0_n+2/d24 l0_n+3/d9 l1_n+1/d24 l1_n+2/d16 l1_n+3/d5 l2_n+0/d24 l2_n+1/d12; do
        f=$OUT/$TAG/ladder_1p/$n/network.data
        [[ -f $f ]] || { echo "no $f" >&2; exit 1; }
        # header pair line: # pair (l,n) -> b + c  Delta  Delta/omega  kappa  E_th ...
        eth=$(awk '$1 == "#" && $2 == "pair" {e = $11 + 0; if (m == "" || e < m) m = e} END {print m}' "$f")
        q0=$(awk -v e="$eth" 'BEGIN {printf "%.6e", sqrt(0.9 * e)}')
        for v in cap eth; do
            r=${n/\//_}_$v
            mkdir -p "$C/$r"; cp "$f" "$C/$r/"
            a="--seed 1 --e-max 1e-1 --t-end 1e13 --rtol 1e-8"
            [[ $v == eth ]] && a="--seed 1 --e-max 1e-2 --t-end 1e13 --rtol 1e-8 --q0 $q0 --daughter-ratio 0.1"
            # DAGMan node names take no "+": l0_n+2_d24_cap -> l0_np2_d24_cap; folders keep it
            printf 'JOB %s runs.sub\nVARS %s dir="%s" args="%s"\n' "${r//+/p}" "${r//+/p}" "$C/$r" "$a"
        done
    done
    printf 'FINAL post runs.sub NOOP\nSCRIPT POST post %s post %s %s\n' "$PWD/shell-scripts/osg/network_checks.sh" "$PWD" "$C"
} > "$J/checks.dag"
cd "$J" && condor_submit_dag checks.dag
