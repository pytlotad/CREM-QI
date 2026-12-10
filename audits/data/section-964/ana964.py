# Audit 964: rules H964b, h, t, n + report (pre-registered in prereg964.txt).  Written after the prereg, during the runs.
# Machinery (meas / held / MHZ / MZ2E) from ../section-955/ana955.py (exec of its part before the rules); 2^3S1 from the 962 archive (N o-Ps 2S).
import os, math, tarfile, numpy as np
D964 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D964, '..', 'section-955', 'ana955.py')
exec(open(__file__).read().split('pr("=== H955b')[0]); D = D964; __file__ = os.path.join(D, 'ana964.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
A962 = {}
with tarfile.open(os.path.join(D, '..', 'section-962', 'runs', 'runs962.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt'): A962[b[:-4]] = tf.extractfile(m).read()
def rnew(nm):
    p = os.path.join(O, nm + '.txt'); return open(p, 'rb').read() if os.path.exists(p) else None
NU2 = 8627.94; MM = lambda v: 299792458e3 / (v * 1e6)
def series(get, names, n, Li, ks):
    rs = []
    for nm, k in zip(names, ks):
        b = get(nm)
        if b is None: return None
        rs.append(meas(nm, b.decode().splitlines(), n, Li, k))
    if any('Ek' not in r for r in rs): return dict(bad=True, st=[r['st'] for r in rs])
    E0 = np.polyfit(ks, [r['Ek'] for r in rs], 1)[1]; J0 = np.polyfit(ks, [r['Jt'] for r in rs], 1)[1]; L0 = np.polyfit(ks, [r['Lk'] for r in rs], 1)[1]
    return dict(bad=False, E0=E0, J0=J0, L0=L0, held=[held(r) for r in rs], st=[r['st'] for r in rs if r['st']], rs=rs)
KP = ('k05', 'k10', 'k20'); VP = (0.5, 1.0, 2.0); KS = ('k20', 'k40', 'k80'); VS = (2.0, 4.0, 8.0)
SP = series(rnew, [f"P_P_P_P_oPs_n2_L3_q10_{k}" for k in KP], 2, 1.5, VP)
SQ = series(rnew, [f"Q_P_P_P_oPs_n2_L3_q10_{k}" for k in KP], 2, 1.5, VP)
SS1 = series(lambda nm: A962.get(nm), [f"N_P_P_P_oPs_n2_L1_q10_{k}" for k in KS], 2, 0.5, VS)
pr("=== H964b: K (962 N o-Ps 2S k 2 + SOQ 1 SSD 1) = 962 bajtowo bez linii '# 964'; SOQ 0 SSD 0 = local962 (test przed biegami) ===")
kb = rnew('K_P_P_P_oPs_n2_L1_q10_k20'); ref = A962.get('N_P_P_P_oPs_n2_L1_q10_k20')
strip = lambda b: b'\n'.join(l for l in b.split(b'\n') if not l.startswith(b'# 964'))
okb = kb is not None and ref is not None and strip(kb) == ref; pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H964b: {'TAK' if okb else 'NIE'}")
pr("=== serie (k -> 0): E0, J0 - 2, L0; trzymanie per k ===")
for lab, g in (('P  2^3P2 (SOQ 1 SSD 1)', SP), ('Q  2^3P2 bez tensora (SOQ 1)', SQ), ('S  2^3S1 (962 N)', SS1)):
    if g is None: pr(f"  {lab}: brak"); continue
    if g['bad']: pr(f"  {lab}: za malo cykli / STOP {g['st']}"); continue
    pr(f"  {lab}: E0 {g['E0']:+.12e} | J0 - 2 {g['J0'] - 2:+.4e} | L0 {g['L0']:.5f} | trzymanie {' '.join('T' if h else 'N' for h in g['held'])}" + (f" | {g['st']}" if g['st'] else ''))
okh = all(g is not None and not g['bad'] and not g['st'] for g in (SP, SQ)); pr("=== H964h: P i Q 0 STOP ==="); pr(f"H964h: {'TAK' if okh else 'NIE'}")
pr("=== H964t: tensor = s^2 [E0(P) - E0(Q)] wobec U_cl = mu1 mu2 <r^-3>_cl x 9/8 ===")
okt = False
if okh:
    b0 = rnew('P_P_P_P_oPs_n2_L3_q10_k10'); h = hdr(b0); mu = h['M1'] * h['M2'] / (h['M1'] + h['M2'])
    mu1 = h['G1'] * 0.5 / (2 * h['M1'] * h['C']); mu2 = -h['G2'] * 0.5 / (2 * h['M2'] * h['C']); Ucl = mu1 * mu2 * mu ** 3 / (8 * 1.5 ** 3) * 9 / 8
    t = SP['E0'] - SQ['E0']; okt = 0.9 <= t / Ucl <= 1.1
    pr(f"  tensor {MHZ(t):+.3f} MHz = {UEV(t):+.4f} ueV | U_cl {MHZ(Ucl):+.3f} MHz | tensor / U_cl {t / Ucl:.5f} | kwantowo 3P2 (x 2/5): {MHZ(0.4 * Ucl):+.3f} MHz")
pr(f"H964t: {'TAK' if okt else 'NIE'}")
pr("=== RAPORT (stara definicja, zastapiona DOPISKIEM): nu2_E = s^2 [E0(2^3S1) - E0(2^3P2)] > 0 i nu2 / 8 627,94 MHz (Sheldon 2023) w [0,316; 3,16] ===")
okn = False
if okh and SS1 is not None and not SS1['bad']:
    v = MHZ(SS1['E0'] - SP['E0']); vq = MHZ(SS1['E0'] - SQ['E0']); okn = v > 0 and 10 ** -0.5 <= v / NU2 <= 10 ** 0.5
    pr(f"  nu2 {v:+.3f} MHz = {MM(abs(v)):.3f} mm = {MZ2E(v):+.4f} ueV | wobec Sheldon 2023 {NU2} MHz: {v - NU2:+.3f} MHz = {v / NU2 - 1:+.4e} = {MZ2E(v - NU2):+.4f} ueV | nu2 / pomiar {v / NU2:.4f}")
    pr(f"  bez tensora (Q): {vq:+.3f} MHz ({vq / NU2:.4f} pomiaru)")
pr(f"  (stara definicja: {'w progu' if okn else 'poza progiem'})")

pr("=== DOPISEK: nu2 = s^2 {[R0(S) + dDarw + dSpinS] - [R0(P) + dSpinP]} (R0 z D = E + mu / 2 J^2; przesuniecia przez J z E0 wzgledem bazy tego samego stanu) ===")
ARX = {}
for sec, parts, pres in (('946', ('runs946_1.tar.xz', 'runs946_2.tar.xz'), ('D_P_P_P_oPs_n2',)), ('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz'), ('P_P_P_oPs_n2_L1_q10',)),
                         ('955', ('runs955_1.tar.xz', 'runs955_2.tar.xz'), ('P0_P_P_P_oPs_n2',))):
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
S_N = serR(lambda nm: A962.get(nm), nS('N_'), 2, 0.5, VS)
S_D = serR(lambda nm: ARX.get(('946', nm)), nS('D_'), 2, 0.5, VS)
S_0 = serR(lambda nm: ARX.get(('923', nm)), nS(''), 2, 0.5, VS)
S_P0 = serR(lambda nm: ARX.get(('955', nm)), nS('P0_'), 2, 0.5, VS)
SZ = serR(rnew, [f"Z_P_P_P_oPs_n2_L3_q10_{k}" for k in KP], 2, 1.5, VP)
SPr = serR(rnew, [f"P_P_P_P_oPs_n2_L3_q10_{k}" for k in KP], 2, 1.5, VP)
SQr = serR(rnew, [f"Q_P_P_P_oPs_n2_L3_q10_{k}" for k in KP], 2, 1.5, VP)
for lab, g in (('S 962 N', S_N), ('S 946 D', S_D), ('S 923', S_0), ('S 955 P0', S_P0), ('P Z (bez spinow)', SZ), ('P (SOQ SSD)', SPr), ('Q (SOQ)', SQr)):
    if g is None or g['bad']: pr(f"  {lab}: brak / STOP"); continue
    pr(f"  {lab:16s}: E0 {g['E0']:+.12e} R0 {g['R0']:+.12e} | J0 - 2 {g['J0'] - 2:+.4e} | trzymanie {' '.join('T' if h else 'N' for h in g['held'])}" + (f" | {g['st']}" if g['st'] else ''))
okn2 = False
if all(g is not None and not g['bad'] for g in (S_N, S_D, S_0, S_P0, SZ, SPr, SQr)):
    dD = S_D['E0'] - S_0['E0']; dSS = S_N['E0'] - S_P0['E0']; dSP = SPr['E0'] - SZ['E0']; dSQ = SQr['E0'] - SZ['E0']; base = S_N['R0'] - SZ['R0']
    v = MHZ(base + dD + dSS - dSP); vq = MHZ(base + dD + dSS - dSQ)
    pr(f"  skladniki: S - P bez faz (R0) {MHZ(base):+.3f} | Darwin 2S {MHZ(dD):+.3f} | kontakt + anihilacja 2S {MHZ(dSS):+.3f} | spin 2^3P2 (SO x 9/8 + tensor) {MHZ(dSP):+.3f} (bez tensora {MHZ(dSQ):+.3f}) MHz")
    okn2 = v > 0 and 10 ** -0.5 <= v / NU2 <= 10 ** 0.5
    pr(f"  nu2 {v:+.3f} MHz = {MM(abs(v)):.3f} mm = {MZ2E(v):+.4f} ueV | wobec Sheldon 2023 {NU2} MHz: {v - NU2:+.3f} MHz = {v / NU2 - 1:+.4e} = {MZ2E(v - NU2):+.4f} ueV | nu2 / pomiar {v / NU2:.4f}")
    pr(f"  bez tensora: {vq:+.3f} MHz ({vq / NU2:.4f} pomiaru)")
pr(f"H964n (GLOWNA N, definicja z DOPISKU): {'TAK' if okn2 else 'NIE'}")
