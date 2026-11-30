#!/usr/bin/env bash
# Checks on the one-parent ladder of (0,+1), dsct_M2.0_T7696 (network-growth notes, third addendum, Section 23),
# on the OSPool. Run it on the access point, from the repository:
#
#   shell-scripts/osg/network_checks.sh
#
#   d10_state      the N = 10 network as in its ladder run (same settings), keeping its end state, state.csv
#   d12_from_d10   the N = 12 network started from that state, its two new daughters (3,-20), (3,-6) at the
#                  usual 1e-15 and phases: does N = 12 also hold the steady state of N = 10?
#   d12_1e14       N = 12 to t = 1e14 s, outputs 2.5e9 s apart as in the ladder: do the bursts stop?
#   d15_1e14       N = 15, the same
#   d10_half, d10_rest   N = 10 to 5e12 s, then from its state.csv for 5e12 s: checks --init against d10_state
#
# One 1-core job a run (shell-scripts/osg/network_job.sh), with its own copy of network_run and its libraries,
# so a later compile does not touch queued jobs. A DAG: d12_from_d10 after d10_state, d10_rest after d10_half;
# the final step (`network_checks.sh post <repo> <folder>`, also used by runaway_checks.sh) plots every run of
# the folder and writes its post.log. Networks: the ladder's run folders. Outputs:
# out/networks/dsct_M2.0_T7696/checks/l0_n+1/<run>/. It refuses to start if that folder exists.

set -euo pipefail
if [[ ${1:-} == post ]]; then   # the DAG's final step, on the access point: <repo> <checks folder>
    cd "$2"; exec >> "$3/post.log" 2>&1
    PY=${PY:-$([[ -x .venv/bin/python ]] && echo .venv/bin/python || echo python)}
    for d in "$3"/*/; do
        d=${d%/}
        [[ $d == */condor ]] && continue
        [[ -f $d/summary.csv ]] || { echo "NO RUN $d"; continue; }
        echo "$(basename "$d"): $(grep -o '<E_parents>.*' "$d/log.txt" | tail -1)"
        $PY scripts/network_plot.py --data "$d" --title "dsct_M2.0_T7696 checks/$(basename "$3")/$(basename "$d")" \
            >> "$d/log.txt" 2>&1 || echo "PLOT FAILED $d"
    done
    [[ -d $3/d10_rest ]] || exit 0   # the --init check: these checks only
    $PY - "$3" << 'EOF' || echo "INIT CHECK FAILED"
import sys, pandas as pd
c = sys.argv[1]
a = pd.read_csv(f"{c}/d10_state/energies.csv").iloc[-1, 1:]
b = pd.read_csv(f"{c}/d10_rest/energies.csv").iloc[-1, 1:]
k = a > 1e-12 * a.max()
print(f"--init check, N = 10 at 1e13 s, split at 5e12 s against one run: largest |E/E_one - 1| "
      f"{((b[k] - a[k]).abs() / a[k]).max():.2e} over {k.sum()} modes above 1e-12 of the largest")
EOF
    exit 0
fi

source shell-scripts/osg/compile.sh
JOBS=4
WALL=${WALL:-1800}
source shell-scripts/network_lib.sh   # RUN_ARGS, OUT, TAG: the ladder's settings
L=$OUT/$TAG/ladder_1p/l0_n+1
C=$PWD/$OUT/$TAG/checks/l0_n+1
[[ -e $C ]] && { echo "$C exists: move it away to run the checks again"; exit 1; }
for n in 10 12 15; do [[ -f $L/d$n/network.data ]] || { echo "no $L/d$n/network.data"; exit 1; }; done

LONG="--seed 1 --e-max 1e-2 --t-end 1e14 --n-out 40000 --rtol 1e-8"
HALF="--seed 1 --e-max 1e-2 --t-end 5e12 --n-out 2000 --rtol 1e-8"
declare -A NET=([d10_state]=10 [d12_from_d10]=12 [d12_1e14]=12 [d15_1e14]=15 [d10_half]=10 [d10_rest]=10)
declare -A ARGS=([d10_state]="$RUN_ARGS" [d12_from_d10]="$RUN_ARGS --init init.csv" [d12_1e14]="$LONG"
                 [d15_1e14]="$LONG" [d10_half]="$HALF" [d10_rest]="$HALF --init init.csv")
J=$C/condor
mkdir -p "$J"
cp -r build/network_run build/lib "$J/"
cat > "$J/runs.sub" << EOF
executable              = $PWD/shell-scripts/osg/network_job.sh
arguments               = "$WALL \$(args)"
initialdir              = \$(dir)
transfer_input_files    = \$(inputs), $J/network_run, $J/lib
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
    for r in "${!NET[@]}"; do
        mkdir -p "$C/$r"; cp "$L/d${NET[$r]}/network.data" "$C/$r/"
        in=network.data; [[ ${ARGS[$r]} == *--init* ]] && in="network.data, init.csv"
        printf 'JOB %s runs.sub\nVARS %s dir="%s" args="%s" inputs="%s"\n' "$r" "$r" "$C/$r" "${ARGS[$r]}" "$in"
    done
    printf 'PARENT d10_state CHILD d12_from_d10\nSCRIPT PRE d12_from_d10 /bin/cp %s %s\n' \
        "$C/d10_state/state.csv" "$C/d12_from_d10/init.csv"
    printf 'PARENT d10_half CHILD d10_rest\nSCRIPT PRE d10_rest /bin/cp %s %s\n' \
        "$C/d10_half/state.csv" "$C/d10_rest/init.csv"
    printf 'FINAL post runs.sub NOOP\nSCRIPT POST post %s post %s %s\n' "$PWD/shell-scripts/osg/network_checks.sh" "$PWD" "$C"
} > "$J/checks.dag"
echo "${#NET[@]} runs"
cd "$J" && condor_submit_dag checks.dag
