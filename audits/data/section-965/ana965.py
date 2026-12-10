# Audit 965: rules H965b, h, o, t, n + report (pre-registered in prereg965.txt).  Written after the prereg, during the runs.
# Machinery from ../section-964/ana964.py (exec of its part before the rules; it in turn uses ana955 / ana911); 2^3S1 and Z from archives.
import os, math, tarfile, numpy as np
D965 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D965, '..', 'section-964', 'ana964.py')
src = open(__file__).read(); exec(src.split('pr("=== H964b')[0]); D = D965; __file__ = os.path.join(D, 'ana965.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
def rnew(nm):
    p = os.path.join(O, nm + '.txt'); return open(p, 'rb').read() if os.path.exists(p) else None
ARX = {}
for sec, parts, pres in (('946', ('runs946_1.tar.xz', 'runs946_2.tar.xz'), ('D_P_P_P_oPs_n2',)), ('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz'), ('P_P_P_oPs_n2_L1_q10',)),
                         ('955', ('runs955_1.tar.xz', 'runs955_2.tar.xz'), ('P0_P_P_P_oPs_n2',)), ('964', ('runs964.tar.xz',), ('Z_', 'P_P_P_P_oPs'))):
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if b.endswith('.txt') and b.startswith(pres): ARX[(sec, b[:-4])] = tf.extractfile(m).read()
def serR(get, names, n, Li, ks):
    g = series(get, names, n, Li, ks)
    if g is None or g['bad']: return g
    g['R0'] = np.polyfit(ks, [r['D'] for r in g['rs']], 1)[1]; return g
nS = lambda pre: [f"{pre}P_P_P_oPs_n2_L1_q10_{k}" for k in KS]
S_N = serR(lambda nm: A962.get(nm), nS('N_'), 2, 0.5, VS); S_D = serR(lambda nm: ARX.get(('946', nm)), nS('D_'), 2, 0.5, VS)
S_0 = serR(lambda nm: ARX.get(('923', nm)), nS(''), 2, 0.5, VS); S_P0 = serR(lambda nm: ARX.get(('955', nm)), nS('P0_'), 2, 0.5, VS)
SZ = serR(lambda nm: ARX.get(('964', nm)), [f"Z_P_P_P_oPs_n2_L3_q10_{k}" for k in KP], 2, 1.5, VP)
SV = {tl: serR(rnew, [f"V{tl:03d}_P_P_P_oPs_n2_L3_q10_{k}" for k in KP], 2, 1.5, VP) for tl in (60, 120, 180)}
JT = {2: 60, 1: 120, 0: 180}; MEAS = {0: (18501.02, 'Gurung 2020'), 1: (13012.42, 'Hagena 1993 (NIEZWERYFIKOWANE)'), 2: (8627.94, 'Sheldon 2023')}
def ek1(b): return meas('x', b.decode().splitlines(), 2, 1.5, 1.0) if b is not None else None
pr("=== H965b: D3 0 = local964 (test przed biegami); K (TILT 0, k 1) wobec 964 P k 1: |dEk| <= 1 MHz ===")
k = ek1(rnew('K_P_P_P_oPs_n2_L3_q10_k10')); p964 = ek1(ARX.get(('964', 'P_P_P_P_oPs_n2_L3_q10_k10')))
okb = k is not None and p964 is not None and 'Ek' in k and 'Ek' in p964 and abs(MHZ(k['Ek'] - p964['Ek'])) <= 1.0
pr(f"  K - 964 P: " + ('brak' if not (k and p964 and 'Ek' in k and 'Ek' in p964) else f"{MHZ(k['Ek'] - p964['Ek']):+.4f} MHz")); pr(f"H965b: {'TAK' if okb else 'NIE'}")
pr("=== serie (k -> 0) ===")
for lab, g in [('S 962 N', S_N), ('S 946 D', S_D), ('S 923', S_0), ('S 955 P0', S_P0), ('Z 964', SZ)] + [(f"V TILT {tl}", SV[tl]) for tl in (60, 120, 180)]:
    if g is None or g['bad']: pr(f"  {lab}: brak / STOP"); continue
    pr(f"  {lab:12s}: E0 {g['E0']:+.12e} R0 {g['R0']:+.12e} | J0 - 2 {g['J0'] - 2:+.4e} | L0 {g['L0']:.5f} | trzymanie {' '.join('T' if h else 'N' for h in g['held'])}" + (f" | {g['st']}" if g['st'] else ''))
oks = [g for g in SV.values()]; okh = all(g is not None and not g['bad'] and not g['st'] and abs(g['L0'] - 1.5) <= 0.01 for g in oks)
for tl in (60, 120, 180):
    b = rnew(f"W{tl:03d}_P_P_P_oPs_n2_L3_q10_k10"); r = ek1(b); okh &= r is not None and 'Ek' in r and not r['st']
okh &= k is not None and 'Ek' in k and not k['st']
pr("=== H965h: V, W, K 0 STOP, L0 1,5 +/- 0,01 ==="); pr(f"H965h: {'TAK' if okh else 'NIE'}")
NU = {}
if all(g is not None and not g['bad'] for g in [S_N, S_D, S_0, S_P0, SZ] + oks):
    base = MHZ(S_N['R0'] - SZ['R0'] + (S_D['E0'] - S_0['E0']) + (S_N['E0'] - S_P0['E0']))
    pr(f"=== nu_J = baza (S - P bez faz + Darwin 2S + kontakt / anihilacja 2S) {base:+.3f} MHz - spin 2^3P_J ===")
    for J, tl in JT.items():
        sp = MHZ(SV[tl]['E0'] - SZ['E0']); v = NU[J] = base - sp; m, ref = MEAS[J]
        pr(f"  nu{J} (TILT {tl}): spin {sp:+.3f} MHz | nu{J} {v:+.3f} MHz = {MM(abs(v)):.3f} mm = {MZ2E(v):+.4f} ueV | wobec {ref} {m} MHz: {v - m:+.3f} MHz = {v / m - 1:+.4e} = {MZ2E(v - m):+.4f} ueV | stosunek {v / m:.4f}")
oko = len(NU) == 3 and NU[0] > NU[1] > NU[2] > 0; pr("=== H965o: nu0 > nu1 > nu2 > 0 ==="); pr(f"H965o: {'TAK' if oko else 'NIE'}")
pr("=== H965t: tensor (k 1) = s^2 [Ek(V k 1) - Ek(W)] wobec U(theta) = U0 (1 - 3/2 sin^2 theta), U0 = -455,995 MHz (964) ===")
okt = True; U0 = -455.995
for tl in (60, 120, 180):
    v, w = ek1(rnew(f"V{tl:03d}_P_P_P_oPs_n2_L3_q10_k10")), ek1(rnew(f"W{tl:03d}_P_P_P_oPs_n2_L3_q10_k10"))
    if not (v and w and 'Ek' in v and 'Ek' in w): okt = False; pr(f"  TILT {tl}: brak"); continue
    t = MHZ(v['Ek'] - w['Ek']); u = U0 * (1 - 1.5 * math.sin(math.radians(tl)) ** 2); g = (t * u > 0) and abs(t - u) <= 0.3 * abs(U0); okt &= g
    pr(f"  TILT {tl}: tensor {t:+.3f} MHz, U(theta) {u:+.3f} MHz {'T' if g else 'N'}")
pr(f"H965t: {'TAK' if okt else 'NIE'}")
okn = all(J in NU and 10 ** -0.5 <= NU[J] / MEAS[J][0] <= 10 ** 0.5 for J in (0, 2))
pr("=== H965n (GLOWNA N): nu0 / 18 501,02 i nu2 / 8 627,94 w [0,316; 3,16] ==="); pr(f"H965n (GLOWNA N): {'TAK' if okn else 'NIE'}")
