# Audit 917, POST HOC (after the results): is the 1S lock remainder the offset of the orbit's L from 1/2?
# Per run: D - R_ref(J_tot, L_k) with the measured J and L (instead of R_ref(n, 1/2)); limits k -> 0, q -> 0, H -> 0 as in ana917.py.
import os, io, contextlib, numpy as np
_D = os.path.dirname(os.path.abspath(__file__)); _g = {'__file__': os.path.join(_D, 'ana917.py'), '__name__': 'ana917'}
with contextlib.redirect_stdout(io.StringIO()): exec(open(os.path.join(_D, 'ana917.py')).read(), _g)
S, Rref, M2E, CH, Rn = _g['S'], _g['Rref'], _g['M2E'], _g['CH'], _g['Rn']; pr = lambda *a: print(*a, flush=True)
def k0(f, fn): return np.polyfit([r['k'] for r in f['rs']], [fn(r) for r in f['rs']], 1)[1]
dJL = lambda r: (r['D'] - Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk'])) * M2E          # remainder against the orbit's own (J, L)
dn = lambda r: (r['D'] - Rn(r)) * M2E                                                        # remainder against (n, 1/2), as the rules
sh = lambda r: (Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) - Rn(r)) * M2E               # part carried by J - n and L - 1/2
pr("=== 1S pod blokada: po kappa -> 0 [ueV]: wobec (n, 1/2) = czesc z (J - n, L - 1/2) + reszta wobec wlasnych (J, L); L_k i J - n w k -> 0 ===")
LIM = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for src, qs in (('B', (1, 3)), ('916', (10, 30, 100)), ('C', (10, 30, 100))):
            for q in qs:
                f = S[(src, ch, q)]; a, b, c = k0(f, dn), k0(f, sh), k0(f, dJL); LIM[(src, ch, q)] = (a, b, c)
                pr(f"  {sp} {ch:3s} {src:3s} q {q:3d}: wobec (n, 1/2) {a:+.3f} = (J, L) {b:+.3f} + reszta {c:+.3f} | L_k - 1/2 {k0(f, lambda r: r['Lk'] - 0.5):+.3e}, J - n {k0(f, lambda r: r['Jt'] - 1):+.3e}")
pr("=== granice q -> 0 (916 q 10 / 30 / 100 liniowo, jak 916) i H -> 0 (916 H, C H/2 liniowo w H) ===")
for sp in ('H', 'P'):
    for ch in CH[sp]:
        L = {src: [np.polyfit((10, 30, 100), [LIM[(src, ch, q)][i] for q in (10, 30, 100)], 1)[1] for i in range(3)] for src in ('916', 'C')}
        H0 = [2 * L['C'][i] - L['916'][i] for i in range(3)]
        pr(f"  {sp} {ch:3s}: krok H: {L['916'][0]:+.3f} = {L['916'][1]:+.3f} + {L['916'][2]:+.3f} | H/2: {L['C'][0]:+.3f} = {L['C'][1]:+.3f} + {L['C'][2]:+.3f}"
           f" | H -> 0: {H0[0]:+.3f} = {H0[1]:+.3f} + {H0[2]:+.3f} ueV")
pr("=== porownanie: orbita swobodna A (J = n) z ana917: delta_ev 1S +0,109, 2S +0,186 ueV (wodor), wobec (n, 1/2) 1S +0,686 / 2S +0,260 (L 0,500192 / 0,500199) ===")
