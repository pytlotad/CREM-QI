# Audit 910 POST HOC (after results, not rules): (2, 1/2) per k; lines from the held k 2 runs only (q -> 0 linearly at fixed k 2).
import io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()): exec(open('ana910.py').read())
pr("=== (a) (2, 1/2): per k -- trzymanie, L_k/L_imp, D/R_ref, E_k ===")
for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('pPs', 'oPs'))):
    for ch in chs:
        for q in QS:
            pr(f"  {sp} {ch:3s} q {q:3d}: " + " | ".join(f"k {R[(sp, ch, 2, 1, q, kt)]['k']:.1f} {'T' if held(R[(sp, ch, 2, 1, q, kt)]) else 'N'} L {R[(sp, ch, 2, 1, q, kt)]['Lk'] / 0.5:.5f}"
               f" D/R_ref {R[(sp, ch, 2, 1, q, kt)]['D'] / R[(sp, ch, 2, 1, q, kt)]['Rr']:.4f} E {R[(sp, ch, 2, 1, q, kt)]['Ek']:.9f} J_tot {R[(sp, ch, 2, 1, q, kt)]['Jt']:.6f}" for kt in KS))
pr("=== (b) linie z biegow k 2 (wszystkie trzymane?): E(k 2, q) -> q -> 0 liniowo ===")
def lim(sp, ch, n, l2, kt='k20'):
    ys = [R[(sp, ch, n, l2, q, kt)]['Ek'] for q in QS]; hs = all(held(R[(sp, ch, n, l2, q, kt)]) for q in QS); return np.polyfit(QS, ys, 1)[1], hs
fs = {}
for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('pPs', 'oPs'))):
    for ch in chs:
        e1, h1 = lim(sp, ch, 1, 1); e2, h2 = lim(sp, ch, 2, 1); e3, h3 = lim(sp, ch, 2, 3); dE = e2 - e1; f = dE * HA_MHZ; fs[(sp, ch)] = f; dev = f - REF[sp]
        pr(f"  {sp} {ch:3s} 1S-2S (k 2): {f:,.1f} MHz = {2.99792458e11 / f:.4f} nm = {dE * HA_EV:.6f} eV; wobec pomiaru {dev:+,.1f} MHz = {dev / REF[sp]:+.2e} = {dev / HA_MHZ * HA_EV * 1e6:+.1f} ueV"
           f" [trzymanie k 2: {'T' if h1 and h2 else 'N'}]")
        d23 = (e3 - e2) * HA_MHZ; pr(f"      (2, 3/2) - (2, 1/2) (k 2): {d23:+,.2f} MHz = {d23 / HA_MHZ * HA_EV * 1e6:+.3f} ueV [trzymanie {'T' if h2 and h3 else 'N'}]")
pr(f"  wodor F=1 - F=0 (k 2): {fs[('H', 'F1')] - fs[('H', 'F0')]:+.1f} MHz;  o-Ps - p-Ps (k 2): {fs[('P', 'oPs')] - fs[('P', 'pPs')]:+.1f} MHz")
pr("=== (c) odniesienie: E_Somm (bez odrzutu) dla (1, 1/2), (2, 1/2) -- czy roznica E_k bierze sie z J_tot != n ===")
for sp, chs in (('H', ('Z',)), ('P', ('pPs',))):
    r1 = R[(sp, chs[0], 1, 1, 10, 'k20')]; r2 = R[(sp, chs[0], 2, 1, 10, 'k20')]
    pr(f"  {sp}: J_tot (1, 1/2) {r1['Jt']:.6f}, (2, 1/2) {r2['Jt']:.6f}; -mu/2J^2: {-r1['mu'] / 2 / r1['Jt'] ** 2:.9f} / {-r2['mu'] / 2 / r2['Jt'] ** 2:.9f}; E_k {r1['Ek']:.9f} / {r2['Ek']:.9f}")
