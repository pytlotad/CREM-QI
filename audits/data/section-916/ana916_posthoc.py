# Audit 916 POST HOC (after the results, not rules): shape of the kappa -> 0 / q -> 0 extrapolations of D_ev (linear vs parabola in k), lock limit vs
# free orbit (915), and the 1S-2S line with the alternative limits.
import os, io, contextlib, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(D, 'ana916.py')).read(); g = {'__file__': os.path.join(D, 'ana916.py')}
with contextlib.redirect_stdout(io.StringIO()): exec(src, g)
RV, RO, comp, M2E, s2, HA_MHZ, HA_EV, EA, QS, pr, CH, ST = (g[k] for k in ('RV', 'RO', 'comp', 'M2E', 's2', 'HA_MHZ', 'HA_EV', 'EA', 'QS', 'pr', 'CH', 'ST'))
FREE = {(1, 1): 0.107, (2, 1): 0.174, (2, 3): 0.149}   # 915 delta_ev (H 0,005), hydrogen, all channels
u = lambda R: M2E(R * s2 * HA_MHZ)
pr("=== wodor: granica blokady (ev) wobec orbity swobodnej 915; ksztalt ekstrapolacji ===")
ALT = {}
for ch in CH['H']:
    for n, l2, au in ST:
        v = RV[('H', ch, n, l2)]; c = comp('H', ch, n, l2, v and RV); Fc = c['Fc']; lin = M2E(c['d'] - Fc)
        R00q = np.polyfit(QS, [v['F'][q]['R0q'] for q in QS], 1)[1]; quad = M2E(s2 * R00q * HA_MHZ - Fc); ALT[(ch, n, l2)] = quad
        ks = [r['k'] for r in v['F'][10]['rs']]; Ds = [u(r['D']) - M2E(Fc) for r in v['F'][10]['rs']]
        pr(f"  {ch:3s} ({n}, {l2}/2): s^2 D00_ev - F_cl liniowo w k {lin:+.3f}, parabola w k {quad:+.3f} ueV; orbita swobodna 915 {FREE[(n, l2)]:+.3f}; blokada - swobodna {lin - FREE[(n, l2)]:+.3f} ueV"
           f" | q 10: s^2 D(k) - F_cl " + ' / '.join(f"k {k:g} {d:+.3f}" for k, d in zip(ks, Ds)) + f" | R0 po q " + ' / '.join(f"{u(v['F'][q]['R0']) - M2E(Fc):+.3f}" for q in QS))
pr("=== linia 1S-2S z granicami parabola w k (wodor) ===")
CEN = 2466061413.187035; MEAS = {'Z': CEN, 'F1': CEN - 310.712, 'F0': CEN + 932.137}; U2M = HA_MHZ / (HA_EV * 1e6); NU = {}
for ch in CH['H']:
    a, b = comp('H', ch, 1, 1, RV), comp('H', ch, 2, 1, RV); fe = 0.75 * EA['H']['binding_MHz'] + (b['Fe'] + b['u']) - (a['Fe'] + a['u'])
    nu = fe + (ALT[(ch, 2, 1)] - ALT[(ch, 1, 1)]) * U2M; NU[ch] = nu; dv = nu - MEAS[ch]
    pr(f"  {ch:3s}: {nu:,.3f} MHz = {2.99792458e11 / nu:.6f} nm = {nu / HA_MHZ * HA_EV:.8f} eV; wobec pomiaru {dv:+,.3f} MHz = {dv / MEAS[ch]:+.2e} = {dv / U2M:+.3f} ueV")
pr(f"  F=1 - F=0 {NU['F1'] - NU['F0']:+,.3f} MHz")
pr("=== linia z orbit swobodnych (915) i z granic -- skladnik blokady w 1S i 2S (ueV) ===")
for ch in CH['H']:
    pr(f"  {ch:3s}: blokada - swobodna 1S {M2E(comp('H', ch, 1, 1, RV)['d'] - comp('H', ch, 1, 1, RV)['Fc']) - FREE[(1, 1)]:+.3f}, 2S {M2E(comp('H', ch, 2, 1, RV)['d'] - comp('H', ch, 2, 1, RV)['Fc']) - FREE[(2, 1)]:+.3f}")
