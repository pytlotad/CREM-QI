# Audit 947: rules H947b, t, z, m, n, h + report (pre-registered in prereg947.txt).  Written after the start of the runs, before the results.
# Bytewise comparisons after removing lines starting "# 947" / "# 946".  dE(N) = linear k -> 0 of Ek (ana911 meas, n 2, L 3/2) N minus B at q 10.
import os, math, tarfile, numpy as np
D947 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D947, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D947; __file__ = os.path.join(D, 'ana947.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
s2 = (137.0 / eng('H', 'A')['alpha_inv']) ** 2
GHZ = lambda x: s2 * x * HA_MHZ / 1e3; UEV = lambda x: s2 * x * HA_EV * 1e6
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}
HCH, PCH = ('Z', 'F0', 'F1'), ('pPs', 'oPs'); KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0))
def arch(sec, parts, keep):
    A = {}
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if b.endswith('.txt') and keep(b): A[b[:-4]] = tf.extractfile(m).read()
    return A
A923 = arch('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz'), lambda b: b == 'P_Q_H_Z_n1_L1_q10_k10.txt')
A946 = arch('946', ('runs946_1.tar.xz', 'runs946_2.tar.xz'), lambda b: b.startswith('D_') and '_q10_' in b and (b.endswith('_k10.txt') or b.endswith('_k40.txt')))
strip = lambda b: b'\n'.join(l for l in b.split(b'\n') if not (l.startswith(b'# 947') or l.startswith(b'# 946')))
def raw(nm):
    p = os.path.join(O, nm + '.txt'); return open(p, 'rb').read() if os.path.exists(p) else None
def cnt(b):
    for l in b.decode().splitlines():
        if l.startswith('# 947 contacts'): t = l.split(); return int(t[3]), int(t[5])
    return None
def stp(b): return [l for l in b.decode().splitlines() if l.startswith('# STOP')]
def Lcol(b):
    h, c, st = load([l for l in b.decode().splitlines() if not l.startswith('# 947')]); return np.array(c['L'])
ALL = [l.split()[0] for l in open(os.path.join(D, 'out', 'runs947.log')) if l.split() and l.split()[0][:2] in ('B_', 'S_', 'N_', 'P0', 'P1', 'T_', 'K_')]
pr("=== H947b: K (Z 1S q 10 k 1, DARW 0, DSEL 1) = archiwum 923 bajtowo (bez wierszy # 947) ===")
kb = raw('K_P_Q_H_Z_n1_L1_q10_k10'); okb = kb is not None and strip(kb) == strip(A923['P_Q_H_Z_n1_L1_q10_k10'])
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'} | kontakty / zdarzenia {cnt(kb) if kb else None}"); pr(f"H947b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
pr("=== H947t: T = biegi D 946 bajtowo (bez # 946 / # 947); kontakty = zdarzenia ===")
TN = [f'{PRE[c]}_n1_L1_q10_k10' for c in HCH] + [f'{PRE[c]}_n2_L1_q10_k40' for c in HCH] + [f'{PRE[c]}_n1_L1_q10_k10' for c in PCH]
okt = 0; TL = {}
for nm in TN:
    b = raw('T_' + nm); a = A946.get('D_' + nm); same = b is not None and a is not None and strip(b) == strip(a); cc = cnt(b) if b else None
    ok = same and cc is not None and cc[0] == cc[1] and cc[1] > 0; okt += ok; TL[nm] = Lcol(b) if b else None
    pr(f"  {nm}: {'IDENT' if same else 'ROZNE / brak'} | kontakty / zdarzenia {cc} | Lc min / max {TL[nm].min():.6f} / {TL[nm].max():.6f}" if b else f"  {nm}: brak")
pr(f"H947t: {'TAK' if okt == len(TN) else 'NIE'} ({okt} / {len(TN)})")
pr("=== H947z (GLOWNA Z): (2, 3/2) z wyborem -- 0 kontaktow i bajtowo jak bez kontaktu ===")
ZP = [(f'S_{PRE[c]}_n2_L3_q10_{kt}', f'B_{PRE[c]}_n2_L3_q10_{kt}', c) for c in HCH for kt, _ in KT] + [(f'P1_{PRE[c]}_n2_L3_q10_k10', f'P0_{PRE[c]}_n2_L3_q10_k10', c) for c in PCH]
okz = {c: True for c in HCH + PCH}; SL = {}
for s_, b_, c in ZP:
    s, b = raw(s_), raw(b_); same = s is not None and b is not None and strip(s) == strip(b); cc = cnt(s) if s else None
    ok = same and cc is not None and cc[0] == 0 and cc[1] > 0; okz[c] &= ok; SL[s_] = Lcol(s) if s else None
    pr(f"  {s_}: {'IDENT z ' + b_ if same else 'ROZNE / brak'} | kontakty / zdarzenia {cc}" + (f" | Lc min / max {SL[s_].min():.6f} / {SL[s_].max():.6f}" if s else ''))
pr(f"H947z (GLOWNA Z): " + ', '.join(f"{c} {'T' if okz[c] else 'N'}" for c in HCH + PCH) + f" -> {'TAK' if all(okz.values()) else 'NIE'}")
pr("=== H947m: margines -- (2, 3/2) min Lc >= 1,25; T max |Lc| <= 0,75 ===")
m1 = min(v.min() for v in SL.values() if v is not None) if all(v is not None for v in SL.values()) else None
m2 = max(np.abs(v).max() for v in TL.values() if v is not None) if all(v is not None for v in TL.values()) else None
okm = m1 is not None and m2 is not None and m1 >= 1.25 and m2 <= 0.75
pr(f"  (2, 3/2) min Lc {m1} | S max |Lc| {m2}"); pr(f"H947m: {'TAK' if okm else 'NIE'}")
pr("=== H947n: kontrola ujemna N (bez wyboru) dE / dE_c(n = 2) w [0,99; 1,01]; per kanal granica k -> 0 przy q 10 ===")
def ser(arm, ch):
    rs = []
    for kt, v in KT:
        b = raw(f'{arm}_{PRE[ch]}_n2_L3_q10_{kt}')
        if b is None: return None
        rs.append(meas(kt, [l for l in b.decode().splitlines() if not l.startswith('# 947')], 2, 1.5, v))
    if any('Ek' not in r for r in rs): return dict(bad=True, rs=rs)
    k = [r['k'] for r in rs]; f0 = lambda key: np.polyfit(k, [r[key] for r in rs], 1)[1]
    return dict(bad=False, rs=rs, E0=f0('Ek'), J0=f0('Jt'), L0=f0('Lk'), P0=f0('dph'), dS=dphiS(rs[0]['C'], 1.5), held=all(held(r) for r in rs), st=[r['st'] for r in rs if r['st']], mu=rs[0]['mu'], C=rs[0]['C'])
G = {(a, c): ser(a, c) for a in ('B', 'N') for c in HCH}
okn = {}
for c in HCH:
    b, n = G[('B', c)], G[('N', c)]
    if b is None or n is None or b['bad'] or n['bad']: okn[c] = False; pr(f"  {c}: brak / za malo cykli"); continue
    dEc = b['mu'] / (2 * b['C'] ** 2 * 8); dE = n['E0'] - b['E0']; dJ = n['J0'] - b['J0']; okn[c] = 0.99 <= dE / dEc <= 1.01
    pr(f"  {c}: dE {GHZ(dE):.4f} GHz ({UEV(dE):+.3f} ueV) dE/dE_c {dE / dEc:.5f} (cel {GHZ(dEc):.4f} GHz) | dJ/dJ_c {dJ * 2 * b['C'] ** 2:.5f} | dL0 {n['L0'] - b['L0']:+.3e} {'T' if okn[c] else 'N'}")
pr(f"H947n: " + ', '.join(f"{c} {'T' if okn[c] else 'N'}" for c in HCH) + f" -> {'TAK' if all(okn.values()) else 'NIE'}")
pr("=== H947h: 0 STOP we wszystkich biegach ===")
ns = [nm for nm in ALL if raw(nm) is None or stp(raw(nm))]
pr(f"  biegi: {len(ALL)} | STOP / brak: {ns if ns else 0}"); pr(f"H947h: {'TAK' if ALL and not ns else 'NIE'}")
pr("=== RAPORT: trzymanie B (2, 3/2) (granice k -> 0, q 10) ===")
for c in HCH:
    b = G[('B', c)]
    if b is None or b['bad']: pr(f"  {c}: brak"); continue
    pr(f"  {c}: J0 - 2 {b['J0'] - 2:+.4e} | L0 - 3/2 {b['L0'] - 1.5:+.4e} | P0 / dphi_S {b['P0'] / b['dS']:.5f} | trzymanie {'T' if b['held'] else 'N'}" + (f" | {b['st']}" if b['st'] else ''))
pr("=== RAPORT: rozdzielenie 2S - 2P (L = 3/2) z kontaktu = dE(2, 1/2) 946 (granice) - 0; Darwin 2S QM (import 17) 21,8866 GHz ===")
pr("  946: Z 21,9021 GHz (+90,580 ueV), F=0 21,8959, F=1 21,8965 GHz; z wyborem (2, 3/2) dostaje 0 -> rozdzielenie = te liczby (jesli z TAK)")
pr("=== RAPORT linie: bez zmian (946: wodor Z +4,2e-9 od Parthey 2011 po podmianie importu 17, F=0 / F=1 +5,2e-9 / +5,3e-9; o-Ps +3,48e-7 od Fee 1993) ===")
