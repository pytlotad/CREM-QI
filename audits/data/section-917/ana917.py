# Audit 917: rules H917c, j, q, n + report (pre-registered in prereg917.txt).  Measures / limits from ../section-911/ana911.py with the Eev column
# (as ana916.py); 916 limits (q 10 / 30 / 100, H 0,005) recomputed from ../section-916/runs/runs916.tar.xz.
import os, math, tarfile, numpy as np
D917 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D917, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D917; __file__ = os.path.join(D, 'ana917.py')
O = os.path.join(D, 'out', 'runs'); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
M2E = HA_EV * 1e6; U2M = HA_MHZ / M2E; KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0))
TF = tarfile.open(os.path.join(D, '..', 'section-916', 'runs', 'runs916.tar.xz'))
LINE916 = {'Z': 2466061212.895, 'F0': 2466062088.136, 'F1': 2466060845.242, 'pPs': 1233785475.144, 'oPs': 1233607471.378}
MEAS = {'Z': 2466061413.187, 'F0': 2466062345.324, 'F1': 2466061102.475, 'oPs': 1233607216.4}
def ser(src, ch, sp, q):
    nm = f"{ARM[ch]}_{sp}_{ch}_n1_L1_q{q}"
    rs = []
    for kt, v in KT:
        if src == '916': lines = TF.extractfile(f"runs/{nm}_{kt}.txt").readlines()
        else:
            p = os.path.join(O, f"{src}_{nm}_{kt}.txt"); lines = open(p).readlines() if os.path.exists(p) else None
        rs.append(meas(f"{src}_{nm}_{kt}", lines, 1, 0.5, v) if lines is not None else None)
    return serq(rs)
Rn = lambda r: Rref(r['mu'], r['M'], r['C'], 1.0, 0.5)
pr("=== serie blokady 1S: R0 (po kappa -> 0) - R_ref(n) [ueV], trzymanie ===")
S = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for src, qs in (('B', (1, 3)), ('916', (10, 30, 100)), ('C', (10, 30, 100))):
            for q in qs:
                f = ser(src, ch, sp, q); S[(src, ch, q)] = f
                if f is None: pr(f"  {sp} {ch:3s} {src:3s} q {q:3d}: brak / STOP"); continue
                pr(f"  {sp} {ch:3s} {src:3s} q {q:3d}: R0 - R_ref(n) {(f['R0'] - Rn(f['rs'][0])) * M2E:+.3f} ueV (parabola w k {(f['R0q'] - Rn(f['rs'][0])) * M2E:+.3f}) trzymanie {'T' if f['held'] else 'N'}"
                   f" | D(k) - R_ref(n) " + ' / '.join(f"{(r['D'] - Rn(r)) * M2E:+.3f}" for r in f['rs']) + f" | J_tot - n " + ' / '.join(f"{r['Jt'] - 1:+.1e}" for r in f['rs']))
def dL(src, ch, qs=(10, 30, 100)):
    fs = [S.get((src, ch, q)) for q in qs]
    if any(f is None for f in fs): return None
    return (np.polyfit(qs, [f['R0'] for f in fs], 1)[1] - Rn(fs[0]['rs'][0])) * M2E
pr("=== A: orbita swobodna przy J_tot = n ===")
A = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n in (1, 2):
            p = os.path.join(O, f"A_{ARM[ch]}_{sp}_{ch}_n{n}_L1.txt")
            if not os.path.exists(p): pr(f"  {sp} {ch} n{n}: brak"); continue
            h, c, st = load(open(p)); n_ = len(c['t'])
            if n_ < 10: pr(f"  {sp} {ch} n{n}: za malo cykli {st}"); continue
            M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_); a_, b_ = int(0.7 * n_), int(0.9 * n_)
            J = c['J_tot'][k0:].mean(); L = c['L'][k0:].mean(); E = c['EJ'][k0:].mean(); Dv = E + mu / (2 * J * J)
            r = dict(J=J, L=L, Dv=Dv, de=(Dv - Rref(mu, M, h['C'], J, L)) * M2E, dn=(Dv - Rref(mu, M, h['C'], float(n), 0.5)) * M2E, st=st,
                     dJ=c['J_tot'][b_:].mean() - c['J_tot'][a_:k0].mean()); A[(ch, n)] = r
            pr(f"  {sp} {ch:3s} n{n}: J_tot - n {J - n:+.2e} (dryf {r['dJ']:+.1e}) L {L:.9f} D_ev {Dv:+.8e} delta_ev (R_ref(J, L)) {r['de']:+.3f} ueV, delta_n (R_ref(n, 1/2)) {r['dn']:+.3f} ueV {st or ''}")
pr("=== H917c: |J_tot - n| <= 1e-4 w A (wodor 1S, 2S) ===")
okc = {ch: all((ch, n) in A and abs(A[(ch, n)]['J'] - n) <= 1e-4 and not A[(ch, n)]['st'] for n in (1, 2)) for ch in CH['H']}
pr("  " + ', '.join(f"{ch} " + ' / '.join(f"{A[(ch, n)]['J'] - n:+.1e}" for n in (1, 2) if (ch, n) in A) + f" {'T' if okc[ch] else 'N'}" for ch in CH['H']))
pr(f"H917c: {'TAK' if all(okc.values()) else 'NIE'}   (Ps: " + ', '.join(f"{ch} " + ' / '.join(f"{A[(ch, n)]['J'] - n:+.1e}" for n in (1, 2) if (ch, n) in A) for ch in CH['P']) + ")")
pr("=== H917j (GLOWNA J): |delta_n(A, 1S) - delta_L(916, 1S)| <= 0,3 ueV ===")
okj = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        x, y = A.get((ch, 1)), dL('916', ch)
        if x is None or y is None: okj[ch] = False; pr(f"  {sp} {ch}: brak"); continue
        g = abs(x['dn'] - y) <= 0.3; okj[ch] = g
        pr(f"  {sp} {ch:3s}: delta_n(A) {x['dn']:+.3f}, delta_L(916) {y:+.3f}, roznica {x['dn'] - y:+.3f} ueV {'T' if g else 'N'}")
pr("H917j: " + ', '.join(f"{c} {'T' if okj[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okj[c] for c in CH['H']) else 'NIE'}")
pr("=== H917q: 1S trzymane przy q 1 i 3, R0(q) monotoniczne w q 1 / 3 / 10 / 30 / 100 ===")
QQ = (1, 3, 10, 30, 100); okq = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        fs = [S.get(('B', ch, q)) if q < 10 else S.get(('916', ch, q)) for q in QQ]
        if any(f is None for f in fs): okq[ch] = False; pr(f"  {sp} {ch}: brak / STOP"); continue
        v = [(f['R0'] - Rn(f['rs'][0])) * M2E for f in fs]; d = np.diff(v); mono = bool(np.all(d < 0) or np.all(d > 0)); hold = S[('B', ch, 1)]['held'] and S[('B', ch, 3)]['held']
        okq[ch] = mono and hold; l5 = np.polyfit(QQ, v, 1)[1]; p5 = np.polyfit(QQ, v, 2)[2]; l3 = np.polyfit(QQ[:3], v[:3], 1)[1]
        pr(f"  {sp} {ch:3s}: R0 - R_ref(n) " + ' / '.join(f"q {q} {x:+.3f}" for q, x in zip(QQ, v)) + f" ueV; monotoniczne {'T' if mono else 'N'}, trzymanie q 1 / 3 {'T' if hold else 'N'}"
           f" {'T' if okq[ch] else 'N'} | q -> 0: liniowo (5 pkt) {l5:+.3f}, parabola (5 pkt) {p5:+.3f}, liniowo q 1 / 3 / 10 {l3:+.3f} ueV")
pr("H917q: " + ', '.join(f"{c} {'T' if okq[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okq[c] for c in CH['H']) else 'NIE'}")
pr("=== H917n: |delta_L(C, H/2) - delta_L(916, H)| <= 0,1 ueV ===")
okn = {}; X0 = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        x, y = dL('C', ch), dL('916', ch)
        if x is None or y is None: okn[ch] = False; pr(f"  {sp} {ch}: brak / STOP"); continue
        okn[ch] = abs(x - y) <= 0.1; X0[ch] = 2 * x - y
        pr(f"  {sp} {ch:3s}: delta_L H {y:+.3f}, H/2 {x:+.3f}, roznica {x - y:+.3f} ueV {'T' if okn[ch] else 'N'} | ekstrapolacja H -> 0 {X0[ch]:+.3f} ueV | trzymanie C "
           + ''.join('T' if S[('C', ch, q)]['held'] else 'N' for q in (10, 30, 100)))
pr("H917n: " + ', '.join(f"{c} {'T' if okn[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okn[c] for c in CH['H']) else 'NIE'}")
pr("=== RAPORT: delta_ev w A wobec 915 (zaleznosc od J) ===")
F915 = {('H', 1): 0.107, ('H', 2): 0.174, ('P', 1): 20.844, ('P', 2): 26.561}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n in (1, 2):
            if (ch, n) in A: pr(f"  {sp} {ch:3s} n{n}: delta_ev A (J = n) {A[(ch, n)]['de']:+.3f} wobec 915 (J = n + przesuniecie) {F915[(sp, n)]:+.3f} ueV: {A[(ch, n)]['de'] - F915[(sp, n)]:+.3f}")
pr("=== RAPORT: linia 1S-2S przy 1S z granicy H -> 0 (2S jak 916) ===")
for sp in ('H', 'P'):
    for ch in CH[sp]:
        if ch not in X0: continue
        nu = LINE916[ch] - (X0[ch] - dL('916', ch)) * U2M; s = f"  {sp} {ch:3s}: {nu:,.3f} MHz = {2.99792458e11 / nu:.6f} nm = {nu / HA_MHZ * HA_EV:.8f} eV"
        if ch in MEAS: dv = nu - MEAS[ch]; s += f"; wobec pomiaru {dv:+,.3f} MHz = {dv / MEAS[ch]:+.2e} = {dv / U2M:+.3f} ueV"
        pr(s)
