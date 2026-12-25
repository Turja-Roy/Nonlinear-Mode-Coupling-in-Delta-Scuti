#!/usr/bin/env bash
# POST of gyre_ext.sh: the extension's modes into gyre/detail_wide and gyre/summary_{ad,nad}_ext.h5, under GYRE's
# (l, n_pg). Modes the old summaries hold are left out. Several modes of one l can share an n_pg: the lowest in
# frequency is kept, the others go to gyre/detail_repeat (detail.l<l>.n<n>_<2, 3 ..>.h5, their summaries, repeats.csv).
# summary_nad_ext.h5: one row per adiabatic mode with its gamma, at the ADIABATIC frequency (the loader pairs by
# frequency, and at high l the nonadiabatic one is up to 0.7 mode spacings off); the nonadiabatic one is freq_nad.
# The previous extension's files are deleted first. Nothing is touched if a chunk is incomplete. Log: post.log.
#   gyre_ext_post.sh <repo> <model> <tar folder> <submit folder>
cd "$1"
exec >> "$4/post.log" 2>&1
PY=${PY:-$([[ -x .venv/bin/python ]] && echo .venv/bin/python || echo python)}
$PY - "$2/gyre" "$3" "$4" << 'EOF'
import csv, glob, os, shutil, sys, tarfile
import h5py, numpy as np
g, tars, j = sys.argv[1:]
SAME = 1e-5                 # relative frequency difference of one mode in two runs
SHIFT = 5.0                 # c/d, above it the nonadiabatic shift is < 0.1 mode spacing for g modes

def read(files):
    parts = []
    for i, f in enumerate(files):
        with h5py.File(f) as h: parts.append({d: h[d][...] for d in h} | {'run': np.full(len(h['l']), i)})
    return {d: np.concatenate([p[d] for p in parts]) for d in parts[0]}

def pair(a, n):             # index in n of each a (-1: none), both sorted in frequency, one l
    out, free, shift = np.full(len(a), -1), np.ones(len(n), bool), [0.0]
    for i in range(len(a))[::-1]:       # from the top: nearest above SHIFT, below it the shift grows smoothly
        gap = min(abs(a[k] - a[i]) for k in (i-1, i+1) if 0 <= k < len(a))
        x = a[i] * (1 + (np.median(shift[-5:]) if a[i] < SHIFT else 0))
        m = np.argmin(np.where(free, abs(n - x), np.inf))
        if free[m] and abs(n[m] - x) < 0.3 * gap:
            out[i], free[m] = m, False
            shift.append(n[m] / a[i] - 1)
    i = 0                               # close pairs left over: in order, if as many are free between their neighbours
    while i < len(a):
        k = i
        while k < len(a) and out[k] < 0: k += 1
        if k > i:
            lo, hi = out[i-1] + 1 if i else 0, out[k] if k < len(a) else len(n)
            m = [x for x in range(lo, hi) if free[x]]
            if len(m) == k - i and all(abs(n[m] / a[i:k] - 1) < 5e-3): out[i:k] = m
        i = k + 1
    return out

chunks = open(f'{j}/chunks.txt').read().split()
f = {k: [f'{j}/{c}/summary_{k}_ext_{c}.h5' for c in chunks] for k in ('ad', 'nad')}
tar = [f'{tars}/detail_{c}.tar' for c in chunks]
gone = [x for x in f['ad'] + f['nad'] + tar if not os.path.exists(x)]
if gone: sys.exit(f'STOPPED, nothing changed: {len(gone)} files missing: {gone[:5]}')
ad, nad = read(f['ad']), read(f['nad'])
old = {k: read(sorted(glob.glob(f'{g}/summary_{k}_wide*.h5'))) for k in ('ad', 'nad')}
name = [f'ext_{chunks[r]}.id{i}.h5' for r, i in zip(ad['run'], ad['id'])]
for r, t in enumerate(tar):
    with tarfile.open(t) as h: have = {os.path.basename(x) for x in h.getnames() if x.endswith('.h5')}
    if have != {x for x, q in zip(name, ad['run']) if q == r}:
        sys.exit(f'STOPPED, nothing changed: {t} does not hold one detail file per mode')

L, N, F = ad['l'], ad['n_pg'], ad['freq']['re']
copy = np.zeros(len(L), int)            # 1 kept, 2, 3 .. repeats of its (l, n_pg), 0 already in the old set or in another chunk
gam, fnad = np.full(len(L), np.nan), np.full(len(L), np.nan)
for l in np.unique(L):
    s = old['ad']['l'] == l
    seen = {int(n): 1 for n in old['ad']['n_pg'][s]}
    known = [(x, -1) for x in old['ad']['freq']['re'][s]]
    i = np.where(L == l)[0]; i = i[np.argsort(F[i])]
    for m in i:
        if any(abs(x/F[m] - 1) < SAME and r != ad['run'][m] for x, r in known): continue
        known.append((F[m], ad['run'][m]))
        copy[m] = seen[int(N[m])] = seen.get(int(N[m]), 0) + 1
    # nonadiabatic modes of the old set and the extension, one row each
    s = old['nad']['l'] == l; t = nad['l'] == l
    q = np.concatenate([old['nad']['freq'][s], nad['freq'][t]])
    r = np.concatenate([np.full(s.sum(), -1), nad['run'][t]])
    k = np.argsort(q['re']); q, r = q[k], r[k]
    k = np.ones(len(q), bool)
    for m in range(1, len(q)): k[m] = r[m] == r[m-1] or q['re'][m]/q['re'][m-1] - 1 > 10*SAME
    q = q[k]
    a = np.concatenate([old['ad']['freq']['re'][old['ad']['l'] == l], F[i[copy[i] > 0]]])
    w = np.concatenate([np.full((old['ad']['l'] == l).sum(), -1), i[copy[i] > 0]])
    k = np.argsort(a); a, w = a[k], w[k]
    for m, p in zip(w, pair(a, q['re'])):
        if m >= 0 and p >= 0: gam[m], fnad[m] = q['im'][p], q['re'][p]

prev = f'{g}/summary_ad_ext.h5'
if os.path.exists(prev):
    mine = set(zip(old['ad']['l'], old['ad']['n_pg']))
    p = read([prev])
    p = [f'{g}/detail_wide/detail.l{l}.n{n:+d}.h5' for l, n in set(zip(p['l'], p['n_pg'])) - mine]
    p = [x for x in p if os.path.exists(x)]
    for x in p: os.remove(x)
    print(f'previous extension: {len(p)} detail files deleted')
shutil.rmtree(f'{g}/detail_repeat', ignore_errors=True)
os.makedirs(f'{g}/detail_repeat'); os.makedirs(f'{g}/detail_wide', exist_ok=True)

for d, s in (g, copy == 1), (f'{g}/detail_repeat', copy > 1):
    with h5py.File(f'{d}/summary_ad_ext.h5', 'w') as o:
        for x in ad:
            if x != 'run': o[x] = ad[x][s]
    s = s & np.isfinite(gam)
    with h5py.File(f'{d}/summary_nad_ext.h5', 'w') as o:
        for x in ad:
            if x in ('run', 'omega', 'freq'): continue
            o[x] = ad[x][s]
        for x in 'omega', 'freq':
            z = ad[x][s].copy(); z['im'] = gam[s] * z['re'] / ad['freq']['re'][s]
            o[x] = z
        o['freq_nad'] = fnad[s]
for r, t in enumerate(tar):
    to = {x: (f'detail_wide/detail.l{l}.n{n:+d}.h5' if c == 1 else f'detail_repeat/detail.l{l}.n{n:+d}_{c}.h5')
          for x, l, n, c, q in zip(name, L, N, copy, ad['run']) if q == r and c > 0}
    with tarfile.open(t) as h:
        for x in h:
            b = os.path.basename(x.name)
            if b in to:
                with open(f'{g}/{to[b]}', 'wb') as o: shutil.copyfileobj(h.extractfile(x), o)
with open(f'{g}/detail_repeat/repeats.csv', 'w', newline='') as o:
    c = csv.writer(o); c.writerow(['l', 'n_pg', 'copy', 'f [c/d]', 'gamma_rad [1/s]'])
    rep = {(l, n) for l, n, k in zip(L, N, copy) if k > 1}
    for m in sorted(np.where(copy > 0)[0], key=lambda m: (L[m], N[m], copy[m])):
        if (L[m], N[m]) in rep: c.writerow([L[m], N[m], copy[m], f'{F[m]:.6f}', f'{-2*np.pi*gam[m]/86400:.4e}'])

for r, c in enumerate(chunks):
    s = ad['run'] == r
    print(f'{c}: {s.sum()} modes, {(s & (copy == 1)).sum()} kept, {(s & (copy > 1)).sum()} repeats, '
          f'{(s & (copy == 0)).sum()} already there')
for l in np.unique(L):
    n = set(N[(L == l) & (copy == 1)]) | set(old['ad']['n_pg'][old['ad']['l'] == l])
    if gap := [int(x) for x in range(min(n), max(n) + 1) if x not in n and (l, x) != (1, 0)]: print(f'l = {l}: no mode with n_pg {gap}')
bad = [(int(L[m]), int(N[m]), round(float(F[m]), 3)) for m in np.where((copy > 0) & ~np.isfinite(gam))[0]]
print(f'{(copy == 1).sum()} kept, {(copy > 1).sum()} repeats in detail_repeat, {len(bad)} without gamma (l, n_pg, f): {bad}')
n = sum(os.path.exists(f'{g}/detail_wide/detail.l{l}.n{k:+d}.h5') for l, k in zip(L[copy == 1], N[copy == 1]))
if n != (copy == 1).sum(): sys.exit(f'ERROR: {n} detail files for {(copy == 1).sum()} kept modes')
print('done')
EOF
