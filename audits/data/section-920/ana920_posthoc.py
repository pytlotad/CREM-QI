# Audit 920 POST HOC (after results; not rules): (a) the 919 runs vs the same lines with PCOR 1 -- what changed; (b) kappa scaling of the torques and
# phases (k 0,5 / 1 / 2, 1S); (c) L - 1/2 vs (J - n) - x_chi (radial clock carries L).
import os, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(D, 'ana920.py')).read()
exec(src.split('# --- H920b')[0]); exec('def runinfo' + src.split('def runinfo')[1].split('RI = {}')[0])
T9 = tarfile.open(os.path.join(D, '..', 'section-919', 'runs', 'runs919.tar.xz'))
K = ('p', 'yps', 'xps', 'xch', 'thps', 'thch', 'Nps', 'Nch', 'Jr', 'Jp', 'L')
print("(a) 920 (PCOR 1) wobec 919 (PCOR 0), te same linie; roznica wzgledna (Jp, L: bezwzgledna)")
for m in T9.getmembers():
    if not m.name.endswith('.txt'): continue
    nm = os.path.basename(m.name)[:-4]; n = int(nm.split('_')[4][1:]); a = runinfo(T9.extractfile(m).readlines(), n); b = runinfo(open(os.path.join(O, nm + '.txt')), n)
    print(f"  {nm[2:]:22s} " + ' '.join(f"{k} {(b[k] - a[k]) / abs(a[k]):+.1e}" for k in K[:9]) + f" | J_p - n {a['Jp']:+.2e} -> {b['Jp']:+.2e}, L - 1/2 {a['L']:+.2e} -> {b['L']:+.2e}")
print("(b) skalowanie z kappa (1S, k 0,5 / 1 / 2): Nps / k, thps, thch, L - 1/2, x_chi")
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for q in QS:
            r = [runinfo(open(os.path.join(O, f"P_{nmof(sp, ch, 1, q, kt)}.txt")), 1) for kt in ('k05', 'k10', 'k20')]
            print(f"  {sp} {ch:3s} q{q:3d}: Nps/k " + ' / '.join(f"{x['Nps'] / k:+.3e}" for x, k in zip(r, (.5, 1, 2))) + " | thps " + ' / '.join(f"{x['thps']:+.4f}" for x in r)
                  + " | thch " + ' / '.join(f"{x['thch']:+.4f}" for x in r) + " | L - 1/2 " + ' / '.join(f"{x['L']:+.2e}" for x in r) + " | x_chi " + ' / '.join(f"{x['xch']:+.2e}" for x in r)
                  + f" | (J_p - n) - x_chi - (L - 1/2) k10 {r[1]['Jp'] - r[1]['xch'] - r[1]['L']:+.1e}")
