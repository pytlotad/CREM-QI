# Audit 915 POST HOC (after the results, not rules): H -> 0 extrapolation of delta_ev and the 1S-2S line from it; floor of the readout (LL 0 and (2, 3/2)).
import os, io, contextlib
D = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(D, 'ana915.py')).read(); g = {'__file__': os.path.join(D, 'ana915.py')}
with contextlib.redirect_stdout(io.StringIO()): exec(src, g)
F, ENG, MEAS, U2M, HA_MHZ, HA_EV, pr = g['F'], g['ENG'], g['MEAS'], g['U2M'], g['HA_MHZ'], g['HA_EV'], g['pr']
x0 = lambda sp, ch, n, l2: 2 * F[('H', sp, ch, n, l2)]['dv'] - F[('b', sp, ch, n, l2)]['dv']
pr("=== delta_ev(H -> 0) = 2 delta_ev(H/2) - delta_ev(H) i linia 1S-2S z niej ===")
NU = {}
for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('pPs', 'oPs'))):
    for ch in chs:
        a, b, c = x0(sp, ch, 1, 1), x0(sp, ch, 2, 1), x0(sp, ch, 2, 3); sh = b - a; nu = ENG[ch] + sh * U2M; NU[ch] = nu
        s = f"  {sp} {ch:3s}: delta_ev(H->0) 1S {a:+.3f} 2S {b:+.3f} (2, 3/2) {c:+.3f} ueV | nu {nu:,.3f} MHz = {2.99792458e11 / nu:.6f} nm = {nu / HA_MHZ * HA_EV:.8f} eV; prototyp - silnik {sh * U2M:+,.3f} MHz = {sh:+.3f} ueV"
        if ch in MEAS: dv = nu - MEAS[ch]; s += f"; wobec pomiaru {dv:+,.3f} MHz = {dv / MEAS[ch]:+.2e} = {dv / U2M:+.3f} ueV"
        pr(s)
pr(f"  F=1 - F=0 {NU['F1'] - NU['F0']:+,.3f} MHz; o-Ps - p-Ps {NU['oPs'] - NU['pPs']:+,.3f} MHz")
pr("=== Ps: delta_ev(b) wobec LL 0 (stary odczyt) -- czesc LL usunieta odczytem ===")
for n, l2 in ((1, 1), (2, 1), (2, 3)):
    b, l = F[('b', 'P', 'pPs', n, l2)], F[('L', 'P', 'pPs', n, l2)]; pr(f"  ({n}, {l2}/2): delta_ev b {b['dv']:+.3f}, delta LL 0 {l['d']:+.3f}, roznica {b['dv'] - l['d']:+.3f} ueV; delta b (stary) {b['d']:+.3f}")
pr("=== podloga odczytu w wodorze: rozrzut delta_ev w wariantach b / H/2 / LL 0 ===")
for n, l2 in ((1, 1), (2, 1), (2, 3)):
    v = [F[(x, 'H', 'Z', n, l2)]['dv'] for x in ('b', 'H', 'L')]; pr(f"  ({n}, {l2}/2): {v[0]:+.3f} / {v[1]:+.3f} / {v[2]:+.3f} ueV, rozpietosc {max(v) - min(v):.3f}")
