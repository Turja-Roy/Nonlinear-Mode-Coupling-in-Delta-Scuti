# Sourced by the OSPool scripts, from the repository root on the access point: network_build and network_run
# compiled against the libraries of shell-scripts/osg/setup.sh (run once), and build/lib, the shared libraries
# network_run links (glibc aside), which go with every job.
source shell-scripts/config.sh
S=/ospool/ap40/data/$USER/soft
export SUNDIALS_DIR=$S/sundials HDF5_DIR=$S/mesasdk PATH=$S/gsl/bin:$PATH \
    PKG_CONFIG_PATH=$S/gsl/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}
setup_python
mkdir -p build
flock build/.compile.lock ./compile.sh -j 4 network_build network_run forest_run
! ldd build/network_run | grep 'not found' || exit 1
rm -rf build/lib; mkdir build/lib
ldd build/network_run | awk '$3 ~ /^\// {print $3}' | grep -vE '/(libc|libm|libpthread|libdl|librt|ld-linux[^/]*)\.so' \
    | xargs -r cp -L -t build/lib
