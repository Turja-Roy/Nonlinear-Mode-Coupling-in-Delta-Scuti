#!/usr/bin/env bash
# Pool extension (Plans/strong-daughters-forest.md 1.1) on ap40: one GYRE job per make_inlists --extend chunk, DAG
# POST gyre_ext_post.sh. Run from the repository; MODEL=models/<tag> for another model. Not while its DAG runs.
#   shell-scripts/osg/gyre_ext.sh

set -euo pipefail
source shell-scripts/osg/compile.sh
flock build/.compile.lock ./compile.sh -j 4 make_inlists
MODEL=${MODEL:-models/dsct_M2.0_T7696}
TAG=$(basename "$MODEL")
G=$MODEL/gyre
PROFILE=$(sed -n "s|^ *file = '\.\./mesa/LOGS/\(.*\)'|\1|p" "$G/gyre_ad_wide.in")
build/make_inlists "$MODEL" --profile "$PROFILE" --extend --force > /dev/null

J=$PWD/data/gyre_ext/$TAG                    # submit from /home
O=/ospool/ap40/data/$USER/gyre_ext/$TAG      # detail tars via OSDF
rm -rf "$J" "$O"; mkdir -p "$J/lib" "$O"
set +u; [[ -f $S/mesasdk/bin/mesasdk_init.sh ]] && source "$S/mesasdk/bin/mesasdk_init.sh"; set -u
cp "$S/gyre-9.1.1/bin/gyre" "$MODEL/mesa/LOGS/$PROFILE" "$G"/ext/gyre_*ad_ext_*.in "$J/"
! ldd "$J/gyre" | grep 'not found' || exit 1
ldd "$J/gyre" | awk '$3 ~ /^\// {print $3}' | grep -vE '/(libc|libm|libpthread|libdl|librt|ld-linux[^/]*)\.so' \
    | xargs -r cp -L -t "$J/lib"
ls "$G"/ext/gyre_ad_ext_*.in | sed 's|.*gyre_ad_ext_\(.*\)\.in|\1|' > "$J/chunks.txt"
while read -r c; do mkdir -p "$J/$c"; done < "$J/chunks.txt"

cat > "$J/gyre.sub" << EOF
executable              = $PWD/shell-scripts/osg/gyre_job.sh
arguments               = "\$(c) $PROFILE"
initialdir              = $J/\$(c)
transfer_input_files    = $J/gyre, $J/lib, $J/$PROFILE, $J/gyre_ad_ext_\$(c).in, $J/gyre_nad_ext_\$(c).in
should_transfer_files   = YES
when_to_transfer_output = ON_EXIT
transfer_output_files   = gyre.log, summary_ad_ext_\$(c).h5, summary_nad_ext_\$(c).h5, detail_\$(c).tar
transfer_output_remaps  = "detail_\$(c).tar = osdf://$O/detail_\$(c).tar"
output                  = condor.out
error                   = condor.err
log                     = $J/jobs.log
request_cpus            = 1
request_memory          = 2GB
request_disk            = 4GB
requirements            = OSGVO_OS_STRING == "RHEL 9"
+JobDurationCategory    = "Long"
queue c from $J/chunks.txt
EOF
printf 'JOB gyre gyre.sub\nSCRIPT POST gyre %s %s %s %s %s\n' "$PWD/shell-scripts/osg/gyre_ext_post.sh" "$PWD" \
    "$PWD/$MODEL" "$O" "$J" > "$J/gyre.dag"
echo "$(wc -l < "$J/chunks.txt") chunks to run"
cd "$J" && condor_submit_dag gyre.dag
