#!/usr/bin/env bash
# POST of gyre_ext.sh: detail files into gyre/detail_wide (existing kept), summaries merged into
# summary_{ad,nad}_ext.h5 minus modes the old summaries hold (one gamma per mode).
#   gyre_ext_post.sh <repo> <model> <tar folder> <submit folder>
cd "$1"
exec >> "$4/post.log" 2>&1
PY=${PY:-$([[ -x .venv/bin/python ]] && echo .venv/bin/python || echo python)}
G=$2/gyre
for t in "$3"/detail_*.tar; do tar xf "$t" -C "$G" --skip-old-files || echo "UNPACK FAILED $t"; done
$PY - "$G" "$4" << 'EOF'
import glob, os, sys
import h5py, numpy as np
g, j = sys.argv[1:]
for k in 'ad', 'nad':
    old = set()
    for f in glob.glob(f'{g}/summary_{k}_wide*.h5'):
        with h5py.File(f) as h: old |= set(zip(h['l'][...], h['n_pg'][...]))
    files = sorted(glob.glob(f'{j}/*/summary_{k}_ext_*.h5'))
    parts = [h5py.File(f) for f in files]
    keep = [np.array([x not in old for x in zip(h['l'][...], h['n_pg'][...])], bool) for h in parts]
    for f, h, s in zip(files, parts, keep):
        print(f'{k} {os.path.basename(f)}: {s.sum()}/{len(s)} new')
    with h5py.File(f'{g}/summary_{k}_ext.h5', 'w') as o:
        for d in parts[0]: o[d] = np.concatenate([h[d][...][s] for h, s in zip(parts, keep)])
    print(f'{k}: {sum(map(sum, keep))} new modes from {len(parts)} chunks -> {g}/summary_{k}_ext.h5')
EOF
exit 0
