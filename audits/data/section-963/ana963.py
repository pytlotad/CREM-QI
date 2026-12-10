# Audit 963: rules H963r, L + report (pre-registered in prereg963.txt).  No runs.  Written after the prereg.
# Base x0(n) and the 930 line from ../section-930/ana930.py machinery at step H (archive 923); spin part h(n) = s^2 [R0(new) - R0(946 D)] Ha at q 10.
import os, math, tarfile, numpy as np
D963 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D963, '..', 'section-930', 'ana930.py')
exec(open(__file__).read().split('pr("=== H930b')[0]); D = D963; __file__ = os.path.join(D, 'ana963.py')
def series(ch, n):   # as ana930 series() at step H
    F = {}
    for q in QS:
        rs = []
        for kt, v in KT[n]:
            nm = nmof(ch, n, q, kt); ls = lines('H', nm, n); rs.append(meas(nm, ls, n, 0.5, v) if ls is not None else None)
        F[q] = serq(rs)
        if F[q] is None: return None
    return dict(F=F, R00=lim(F, 'R0'), held=all(F[q]['held'] for q in QS))
ARC = {}
for sec, parts, pres in (('946', ('runs946_1.tar.xz', 'runs946_2.tar.xz'), ('D_P_P_P_',)), ('955', ('runs955_1.tar.xz', 'runs955_2.tar.xz'), ('P1_P_P_P_', 'P0_P_P_P_')),
                         ('962', ('runs962.tar.xz',), ('N_P_P_P_',))):
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if b.endswith('.txt') and b.startswith(pres): ARC[b[:-4]] = tf.extractfile(m).read()
def s10(pre, ch, n):
    rs = []
    for kt, v in KT[n]:
        b = ARC.get(f"{pre}_{nmof(ch, n, 10, kt)}")
        if b is None: return None
        rs.append(meas(kt, b.decode().splitlines(), n, 0.5, v))
    return serq(rs)
MHz = lambda x: s2 * x * HA_MHZ; NMv = lambda v: 2.99792458e11 / v; EV = lambda v: v / HA_MHZ * HA_EV
LN = lambda lab, v, m: pr(f"  {lab}: {v:,.3f} MHz = {NMv(v):.6f} nm = {EV(v):.8f} eV" + ('' if m is None else f"; wobec Fee 1993 {v - m:+,.3f} MHz = {(v - m) / m:+.3e} = {MZ2E(v - m):+.4f} ueV"))
B = EA['P']['binding_MHz']; SE = {(ch, n): series(ch, n) for ch in PCH for n in (1, 2)}
x0 = {(ch, n): MHz(SE[(ch, n)]['R00']) + EA['P'][f'F_n{n}_L1'] - EB['P'][f'F_n{n}_L1'] for ch in PCH for n in (1, 2) if SE[(ch, n)] is not None}
pr("=== H963r: maszyneria z importem U daje linie 930 przy H (o-Ps 1 233 607 572,040 MHz) ===")
nu930 = {ch: 0.75 * B + (x0[(ch, 2)] + EA['P'][f'{U[ch]}_n2_L1']) - (x0[(ch, 1)] + EA['P'][f'{U[ch]}_n1_L1']) for ch in PCH}
for ch in PCH: LN(f"{ch} 930 (import U)", nu930[ch], MEAS[ch])
okr = abs(nu930['oPs'] - 1233607572.040) <= 1e-3; pr(f"H963r: {'TAK' if okr else 'NIE'} (roznica {nu930['oPs'] - 1233607572.040:+.4f} MHz)")
NEW = {'oPs': 'N', 'pPs': 'P1'}; H = {}
pr("=== czesc spinowa stanow S z dynamiki (q 10, k -> 0): h(n) = s^2 [R0(nowy) - R0(946 D)]; SPS = s^2 [R0(955 P0) - R0(946 D)] ===")
for ch in PCH:
    for n in (1, 2):
        a, d, p0 = s10(NEW[ch], ch, n), s10('D', ch, n), s10('P0', ch, n)
        if a is None or d is None or p0 is None: pr(f"  {ch} {n}S: brak"); continue
        H[(ch, n)] = MHz(a['R0'] - d['R0']); sps = MHz(p0['R0'] - d['R0']); u = EA['P'][f'{U[ch]}_n{n}_L1']
        pr(f"  {ch} {n}S: h {H[(ch, n)]:+.3f} MHz (z tego SPS {sps:+.3f}, kontakt + anihilacja {H[(ch, n)] - sps:+.3f}) | import U {u:+.3f} | h - U {H[(ch, n)] - u:+.3f} MHz = {MZ2E(H[(ch, n)] - u):+.4f} ueV"
           f" | trzymanie {'T' if a['held'] and d['held'] else 'N'}")
pr("=== H963L (GLOWNA L): linia 1S - 2S z czescia spinowa z dynamiki; o-Ps |nu_dyn / Fee 1993 - 1| <= 1e-6 ===")
NU = {}
for ch in PCH:
    if (ch, 1) in H and (ch, 2) in H:
        NU[ch] = 0.75 * B + (x0[(ch, 2)] + H[(ch, 2)]) - (x0[(ch, 1)] + H[(ch, 1)]); LN(f"{ch} dynamika", NU[ch], MEAS[ch])
        pr(f"    {ch}: czesc spinowa 2S - 1S {H[(ch, 2)] - H[(ch, 1)]:+.3f} MHz wobec importu {EA['P'][f'{U[ch]}_n2_L1'] - EA['P'][f'{U[ch]}_n1_L1']:+.3f} MHz")
okL = 'oPs' in NU and abs(NU['oPs'] / MEAS['oPs'] - 1) <= 1e-6
pr(f"H963L (GLOWNA L): {'TAK' if okL else 'NIE'}")
if len(NU) == 2: pr(f"RAPORT: o-Ps - p-Ps (linia) {NU['oPs'] - NU['pPs']:+.3f} MHz (= Delta(2S) - Delta(1S) z dynamiki)")
pr("=== POST HOC (po wynikach, nie regula): h przez E0 (jak dE w 955 / 962): h_E(n) = s^2 [E0(nowy) - E0(946 D)] ===")
HE = {}
for ch in PCH:
    for n in (1, 2):
        a, d, p0 = s10(NEW[ch], ch, n), s10('D', ch, n), s10('P0', ch, n)
        if a is None or d is None or p0 is None: continue
        HE[(ch, n)] = MHz(a['E0'] - d['E0']); sps = MHz(p0['E0'] - d['E0']); u = EA['P'][f'{U[ch]}_n{n}_L1']
        pr(f"  {ch} {n}S: h_E {HE[(ch, n)]:+.3f} MHz (SPS {sps:+.3f}, kontakt + anihilacja {HE[(ch, n)] - sps:+.3f}) | import U {u:+.3f} | h_E - U {HE[(ch, n)] - u:+.3f} MHz = {MZ2E(HE[(ch, n)] - u):+.4f} ueV")
for ch in PCH:
    if (ch, 1) in HE and (ch, 2) in HE:
        v = 0.75 * B + (x0[(ch, 2)] + HE[(ch, 2)]) - (x0[(ch, 1)] + HE[(ch, 1)]); LN(f"{ch} dynamika (h_E)", v, MEAS[ch])
        pr(f"    {ch}: czesc spinowa 2S - 1S {HE[(ch, 2)] - HE[(ch, 1)]:+.3f} MHz wobec importu {EA['P'][f'{U[ch]}_n2_L1'] - EA['P'][f'{U[ch]}_n1_L1']:+.3f} MHz")
pr("=== POST HOC 2: baza x0 (R00, D = E + mu / 2 J^2) nie widzi przesuniec J, wiec nie niesie ani SPS, ani kontaktu; spojnie: h_K = s^2 [E0(nowy) - E0(955 P0)] ===")
for ch in PCH:
    hk = {}
    for n in (1, 2):
        a, p0 = s10(NEW[ch], ch, n), s10('P0', ch, n)
        if a is None or p0 is None: break
        hk[n] = MHz(a['E0'] - p0['E0'])
    if len(hk) == 2:
        v = 0.75 * B + (x0[(ch, 2)] + hk[2]) - (x0[(ch, 1)] + hk[1]); LN(f"{ch} dynamika (h_K: kontakt + anihilacja)", v, MEAS[ch])
        pr(f"    {ch}: h_K 1S {hk[1]:+.3f}, 2S {hk[2]:+.3f}; 2S - 1S {hk[2] - hk[1]:+.3f} MHz wobec importu {EA['P'][f'{U[ch]}_n2_L1'] - EA['P'][f'{U[ch]}_n1_L1']:+.3f} MHz")
