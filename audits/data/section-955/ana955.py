# Audit 955: rules H955b, z, h, j, f + report (pre-registered in prereg955.txt).  Written before the runs.
# Hydrogen base: archive 946 D_P_Q_H_Z (DARW 1); new: out/runs A_ (HFC 1 SPS 1), Z_ (HFC 0 SPS 1, q 10), P1_ / P0_ (Ps q 10), K_.
# Per series (q): E0, J0 = linear k -> 0 of Ek (Eev) and J_tot; E00, J00 = linear q -> 0.  dE_F = E00(A, F) - E00(946 Z); Delta(nS) = dE_F1 - dE_F0.
import os, math, tarfile, numpy as np
D955 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D955, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D955; __file__ = os.path.join(D, 'ana955.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = {sp: eng(sp, 'A') for sp in 'HP'}, {sp: eng(sp, 'B') for sp in 'HP'}; s2 = (137.0 / EA['H']['alpha_inv']) ** 2
MHZ = lambda x: s2 * x * HA_MHZ; UEV = lambda x: s2 * x * HA_EV * 1e6; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6
NM = lambda v: 2.99792458e11 / v
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}
HF, PCH = ('F0', 'F1'), ('pPs', 'oPs'); SS = {'F0': -0.75, 'F1': 0.25, 'pPs': -0.75, 'oPs': 0.25}
CEN = 2466061413.187035; MEAS = {'Z': CEN, 'F1': CEN - 310.712, 'F0': CEN + 932.137}
HELL, KOL, RIT = 1420.405751768, 177.5568343, 203389.10
KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
nmof = lambda ch, n, q, kt: f"{PRE[ch]}_n{n}_L1_q{q}_{kt}"
ARC = {}
for sec, parts, pre in (('946', ('runs946_1.tar.xz', 'runs946_2.tar.xz'), 'D_P_Q_H_Z_'), ('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz'), 'P_Q_H_Z_')):
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if b.startswith(pre) and b.endswith('.txt'): ARC[(sec, b[:-4])] = tf.extractfile(m).read()
        if sec == '923' and len([k for k in ARC if k[0] == '923']) >= 18: break
def raw(arm, nm):
    if arm == '946': return ARC.get(('946', 'D_' + nm))
    if arm == '923': return ARC.get(('923', nm))
    p = os.path.join(O, f"{arm}_{nm}.txt"); return open(p, 'rb').read() if os.path.exists(p) else None
def hdr(b):
    hd = [l for l in b.decode().splitlines() if l.startswith('# 871 ')][0].split(); g = lambda k: float(hd[hd.index(k) + 1])
    return dict(M1=g('M1'), M2=g('M2'), G1=g('G1'), G2=g('G2'), C=g('C'))
def An(b, n):
    h = hdr(b); mu = h['M1'] * h['M2'] / (h['M1'] + h['M2'])
    return (2 / 3) * h['G1'] * h['G2'] * mu ** 3 / (h['M1'] * h['M2'] * h['C'] ** 2 * n ** 3), (2 / 3) * h['G1'] * h['G2'] * mu ** 2 / (h['M1'] * h['M2'] * h['C'] ** 2)
pr("=== H955b: K (Z 1S q 10 k 1, bez nowych przelacznikow) = archiwum 923 bajtowo ===")
kn = nmof('Z', 1, 10, 'k10'); kb = raw('K', kn); okb = kb is not None and kb == raw('923', kn)
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H955b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
COLS = ('k', 't', 'J_tot', 'A', 'L', 'E', 'Eev')
def cols(b):
    ls = b.decode().splitlines(); h = [l for l in ls if l.startswith('# k ')][0].split()[1:]; ix = [h.index(c) for c in COLS]
    return [tuple(l.split()[i] for i in ix) for l in ls if l.strip() and not l.startswith('#')]
pr("=== H955z: kolumny k t J_tot A L E Eev: Z_ F=0 / F=1 (HFC 0 SPS 1) = 946 Z (DARW 1); P0 p-Ps = P0 o-Ps ===")
nz = nzt = 0
for ch in HF:
    for n in (1, 2):
        for kt, _ in KT[n]:
            a, b = raw('Z', nmof(ch, n, 10, kt)), raw('946', nmof('Z', n, 10, kt)); nzt += 1; ok = a is not None and b is not None and cols(a) == cols(b); nz += ok
            if not ok: pr(f"  Z {ch} n {n} {kt}: ROZNE / brak")
npz = npt = 0
for n in (1, 2):
    for kt, _ in KT[n]:
        a, b = raw('P0', nmof('pPs', n, 10, kt)), raw('P0', nmof('oPs', n, 10, kt)); npt += 1; ok = a is not None and b is not None and cols(a) == cols(b); npz += ok
        if not ok: pr(f"  P0 n {n} {kt}: p-Ps != o-Ps / brak")
pr(f"  wodor {nz} / {nzt}, Ps {npz} / {npt}"); okz = nz == nzt == 12 and npz == npt == 6; pr(f"H955z: {'TAK' if okz else 'NIE'}")
def ser(arm, ch, n, q):
    rs = []
    for kt, v in KT[n]:
        b = raw(arm, nmof(ch, n, q, kt))
        if b is None: return None
        rs.append(meas(kt, b.decode().splitlines(), n, 0.5, v))
    if any('Ek' not in r for r in rs): return dict(bad=True, rs=rs)
    k = [r['k'] for r in rs]; f0 = lambda key: np.polyfit(k, [r[key] for r in rs], 1)[1]
    return dict(bad=False, rs=rs, E0=f0('Ek'), J0=f0('Jt'), L0=f0('Lk'), R0=f0('D'), held=all(held(r) for r in rs), st=[r['st'] for r in rs if r['st']])
S = {}
for ch in HF:
    for n in (1, 2):
        for q in QS: S[('A', ch, n, q)] = ser('A', ch, n, q)
for n in (1, 2):
    for q in QS: S[('946', 'Z', n, q)] = ser('946', 'Z', n, q); S[('923', 'Z', n, q)] = ser('923', 'Z', n, q)
for arm in ('P1', 'P0'):
    for ch in PCH:
        for n in (1, 2): S[(arm, ch, n, 10)] = ser(arm, ch, n, 10)
pr("=== per seria (k -> 0): E0, J0 - n, L0 - 1/2; trzymanie ===")
for (arm, ch, n, q), g in S.items():
    if g is None: pr(f"  {arm} {ch} {n}S q {q}: brak"); continue
    if g['bad']: pr(f"  {arm} {ch} {n}S q {q}: za malo cykli / STOP {[r['st'] for r in g['rs']]}"); continue
    pr(f"  {arm:3s} {ch:3s} {n}S q {q:3d}: E0 {g['E0']:+.12e} | J0 - n {g['J0'] - n:+.4e} | L0 - 1/2 {g['L0'] - 0.5:+.3e} | trzymanie {'T' if g['held'] else 'N'}" + (f" | {g['st']}" if g['st'] else ''))
pr("=== H955h: 0 STOP i trzymanie w 36 biegach A ===")
bad = [(ch, n, q) for ch in HF for n in (1, 2) for q in QS if S[('A', ch, n, q)] is None or S[('A', ch, n, q)]['bad'] or S[('A', ch, n, q)]['st'] or not S[('A', ch, n, q)]['held']]
okh = not bad; pr(f"  zle serie: {bad if bad else 0}"); pr(f"H955h: {'TAK' if okh else 'NIE'}")
def lq(arm, ch, n, key):
    v = [S.get((arm, ch, n, q)) for q in QS]
    if any(g is None or g['bad'] for g in v): return None
    return np.polyfit(QS, [g[key] for g in v], 1)[1]
R = {}
pr("=== dE_F, dJ_F wobec 946 Z: per q (k -> 0) i granica q -> 0; cele A_n SS, dJ_c = (2/3) G1 G2 mu^2 / (M1 M2 C^2) SS ===")
for ch in HF:
    for n in (1, 2):
        b0 = raw('A', nmof(ch, n, 10, KT[n][0][0])); A_, dJ1 = An(b0, n) if b0 else (None, None)
        if A_ is None: R[(ch, n)] = dict(dE=None, dJ=None); pr(f"  {ch} {n}S: brak"); continue
        dEc, dJc = A_ * SS[ch], dJ1 * SS[ch]; per = []
        for q in QS:
            a, b = S[('A', ch, n, q)], S[('946', 'Z', n, q)]
            per.append(None if a is None or b is None or a['bad'] or b['bad'] else (a['E0'] - b['E0'], a['J0'] - b['J0']))
        E = [lq(arm, c, n, 'E0') for arm, c in (('A', ch), ('946', 'Z'))]; J = [lq(arm, c, n, 'J0') for arm, c in (('A', ch), ('946', 'Z'))]
        dE = None if None in E else E[0] - E[1]; dJ = None if None in J else J[0] - J[1]; R[(ch, n)] = dict(dE=dE, dJ=dJ, dEc=dEc, dJc=dJc, A=A_)
        pr(f"  {ch} {n}S: per q dE/dE_c " + ' / '.join('brak' if p is None else f"{p[0] / dEc:.5f}" for p in per) + " | dJ/dJ_c " + ' / '.join('brak' if p is None else f"{p[1] / dJc:.5f}" for p in per)
           + (' | granica: brak' if dE is None or dJ is None else f" | granica dE {MHZ(dE):+.4f} MHz ({UEV(dE):+.5f} ueV) dE/dE_c {dE / dEc:.5f} (cel {MHZ(dEc):+.4f} MHz) | dJ {dJ:+.5e} dJ/dJ_c {dJ / dJc:.5f}"))
pr("=== H955j: dJ_F / dJ_c w [0,95; 1,05] (F=0, F=1; 1S, 2S) ===")
okj = {ch: all(R[(ch, n)]['dJ'] is not None and 0.95 <= R[(ch, n)]['dJ'] / R[(ch, n)]['dJc'] <= 1.05 for n in (1, 2)) for ch in HF}
pr(f"H955j: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okj.items()) + f" -> {'TAK' if all(okj.values()) else 'NIE'}")
pr("=== H955f (GLOWNA F): Delta(1S) w 10 % od Hellwig 1970, Delta(2S) w 10 % od Kolachevsky 2009, znak +, 8 Delta(2S) / Delta(1S) w [0,99; 1,01] ===")
DL = {n: (None if R[('F1', n)]['dE'] is None or R[('F0', n)]['dE'] is None else R[('F1', n)]['dE'] - R[('F0', n)]['dE']) for n in (1, 2)}
okf = False
if None not in DL.values():
    d1, d2 = MHZ(DL[1]), MHZ(DL[2]); o1 = abs(d1 / HELL - 1) <= 0.1; o2 = abs(d2 / KOL - 1) <= 0.1; sg = d1 > 0 and d2 > 0; rr = 8 * d2 / d1; o3 = 0.99 <= rr <= 1.01
    okf = o1 and o2 and sg and o3
    for n, d, m, lab in ((1, d1, HELL, 'Hellwig 1970'), (2, d2, KOL, 'Kolachevsky 2009')):
        pr(f"  Delta({n}S) {d:.4f} MHz = {NM(d) / 1e6:.4f} mm = {MZ2E(d):.5f} ueV; cel modelu {MHZ(R[('F1', n)]['A']):.4f} MHz; wobec {lab} {m} MHz: {d - m:+.4f} MHz = {(d - m) / m:+.3e} = {MZ2E(d - m):+.5f} ueV")
    pr(f"  znak {'+' if sg else '-'} | 8 Delta(2S) / Delta(1S) {rr:.5f} | dE_F0 / dE_F1 1S {R[('F0', 1)]['dE'] / R[('F1', 1)]['dE']:+.4f} 2S {R[('F0', 2)]['dE'] / R[('F1', 2)]['dE']:+.4f} (cel -3)")
pr(f"H955f (GLOWNA F): {'TAK' if okf else 'NIE'}")
pr("=== RAPORT linia 1S-2S F=0 / F=1, nadsubtelna z dynamiki zamiast U: nu_Z(923, import Darwina i Lamba) + s^2 (dE_F(2S) - dE_F(1S)); kontrola nu_Z 946 (Darwin z dynamiki, bez Lamba) ===")
B = EA['H']['binding_MHz']; R00 = {n: lq('923', 'Z', n, 'R0') for n in (1, 2)}
dd = {n: (None if lq('946', 'Z', n, 'E0') is None or lq('923', 'Z', n, 'E0') is None else lq('946', 'Z', n, 'E0') - lq('923', 'Z', n, 'E0')) for n in (1, 2)}
LN = lambda lab, v, m, ref: pr(f"  {lab}: {v:,.3f} MHz = {NM(v):.6f} nm = {v / HA_MHZ * HA_EV:.8f} eV; wobec {ref} {v - m:+,.3f} MHz = {(v - m) / m:+.3e} = {MZ2E(v - m):+.3f} ueV")
if None in R00.values() or None in dd.values(): pr("  brak")
else:
    x = {n: s2 * R00[n] * HA_MHZ + EA['H'][f'F_n{n}_L1'] - EB['H'][f'F_n{n}_L1'] for n in (1, 2)}; nuZ = 0.75 * B + x[2] - x[1]
    nuD = nuZ - (x[2] - s2 * R00[2] * HA_MHZ) + (x[1] - s2 * R00[1] * HA_MHZ) + MHZ(dd[2] - dd[1])
    LN('Z   923 (import, kontrola, 946: -13,098)', nuZ, CEN, 'Parthey 2011 (srodek)'); LN('Z   946 (Darwin z dynamiki, bez Lamba, kontrola, 946: +7 161,710)', nuD, CEN, 'Parthey 2011 (srodek)')
    NU = {}
    for ch in HF:
        if R[(ch, 1)]['dE'] is None or R[(ch, 2)]['dE'] is None: pr(f"  {ch}: brak"); continue
        h = MHZ(R[(ch, 2)]['dE'] - R[(ch, 1)]['dE']); u = EA['H'][('U0' if ch == 'F0' else 'U1') + '_n2_L1'] - EA['H'][('U0' if ch == 'F0' else 'U1') + '_n1_L1']
        v = NU[ch] = nuZ + h; LN(f"{ch:3s} (Z 923 + nadsubtelna z dynamiki {h:+.3f} MHz; import U {u:+.3f})", v, MEAS[ch], 'Parthey 2011 (skladowa)')
    if len(NU) == 2: d = NU['F1'] - NU['F0']; pr(f"  F=1 - F=0: {d:+.3f} MHz wobec -1 242,85 MHz (Hellwig / Kolachevsky): {d + 1242.85:+.3f} MHz = {MZ2E(d + 1242.85):+.5f} ueV")
pr("=== RAPORT Ps (q 10, k -> 0): dE = E0(HFC 1) - E0(HFC 0); Delta = dE_oPs - dE_pPs wobec A_n = alfa^2 / (3 n^3) i wobec Ritter 1984 (1S, calosc z anihilacja) ===")
for n in (1, 2):
    dEs = {}
    for ch in PCH:
        a, b = S[('P1', ch, n, 10)], S[('P0', ch, n, 10)]
        if a is None or b is None or a['bad'] or b['bad']: pr(f"  {ch} {n}S: brak / STOP"); continue
        b0 = raw('P1', nmof(ch, n, 10, KT[n][0][0])); A_, dJ1 = An(b0, n); dEs[ch] = a['E0'] - b['E0']
        pr(f"  {ch} {n}S: dE {MHZ(dEs[ch]):+.3f} MHz dE/dE_c {dEs[ch] / (A_ * SS[ch]):.5f} | dJ/dJ_c {(a['J0'] - b['J0']) / (dJ1 * SS[ch]):.5f} | trzymanie {'T' if a['held'] else 'N'}")
    if len(dEs) == 2:
        dl = MHZ(dEs['oPs'] - dEs['pPs']); pr(f"  Delta({n}S) {dl:.3f} MHz = {MZ2E(dl):.4f} ueV; cel A_n {MHZ(A_):.3f} MHz" + (f"; wobec Ritter 1984 {RIT} MHz: {dl / RIT:.4f} (czesc kontaktowa najnizszego rzedu 4/7 = 0,5714)" if n == 1 else ''))
