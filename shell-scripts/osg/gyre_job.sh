#!/bin/bash
# One gyre_ext.sh chunk: adiabatic (detail files), then nonadiabatic (gamma).
#   gyre_job.sh <chunk> <profile>
c=$1
mkdir -p mesa/LOGS g/detail_wide && mv "$2" mesa/LOGS/
cd g
export LD_LIBRARY_PATH=$PWD/../lib OMP_NUM_THREADS=1 GYRE_DIR=$PWD
{ ../gyre "../gyre_ad_ext_$c.in" && ../gyre "../gyre_nad_ext_$c.in"; } > ../gyre.log 2>&1
s=$?
mv summary_*_ext_"$c".h5 ..
tar cf "../detail_$c.tar" detail_wide
exit $s
