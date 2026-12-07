# Audit 930: rules H930b, h, c, y, L + report (pre-registered in prereg930.txt).  Written after the start of the runs, before the results.
# Measures / limits as ana929 (ana911 helpers, Eev column).  Sources: H = archive 923; H2 1S = archive 929 (H2_), 2S = out/runs S2_;
# H4 1S = out/runs P4_ + archive 929 H4_ (q 10 k 1), 2S = out/runs S4_.
import os, math, tarfile, numpy as np
D930 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D930, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D930; __file__ = os.path.join(D, 'ana930.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load; TW = 2 * math.pi
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = {sp: eng(sp, 'A') for sp in 'HP'}, {sp: eng(sp, 'B') for sp in 'HP'}; s2 = (137.0 / EA['H']['alpha_inv']) ** 2
U = {'pPs': 'U0', 'oPs': 'U1'}; MEAS = {'oPs': 1233607216.4, 'pPs': None}; PCH = ('pPs', 'oPs'); STEPS = ('H', 'H2', 'H4')
KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
nmof = lambda ch, n, q, kt: f"P_P_P_{ch}_n{n}_L1_q{q}_{kt}"
def safe(f):
    try: return f()
    except Exception: return None
f4 = lambda x, f='+.4f': 'brak' if x is None else format(x, f)
A923, A929 = {}, {}
for part in ('runs923_1.tar.xz', 'runs923_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.startswith('P_P_P_') and b.endswith('.txt'): A923[b[:-4]] = tf.extractfile(m).read()
for part in ('runs929_1.tar.xz', 'runs929_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-929', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.endswith('.txt') and '_P_P_P_' in b: A929[b[:-4]] = tf.extractfile(m).read()
def fo(pre, nm):
    p = os.path.join(O, f"{pre}_{nm}.txt"); return open(p).read().splitlines() if os.path.exists(p) else None
def lines(step, nm, n):
    if step == 'H': return A923[nm].decode().splitlines() if nm in A923 else None
    if step == 'H2':
        if n == 1: k = f"H2_{nm}"; return A929[k].decode().splitlines() if k in A929 else None
        return fo('S2', nm)
    if n == 1:
        k = f"H4_{nm}"
        if k in A929: return A929[k].decode().splitlines()
        return fo('P4', nm)
    return fo('S4', nm)
pr("=== H930b: K (linia P 923 2S p-Ps q 10 k 4 przy H) = archiwum 923 bajtowo ===")
kn = 'P_P_P_pPs_n2_L1_q10_k40'; kp = os.path.join(O, f"K_{kn}.txt"); okb = os.path.exists(kp) and kn in A923 and open(kp, 'rb').read() == A923[kn]
pr(f"  K_{kn}: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H930b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
def runinfo(ls, n):
    if ls is None: return None
    h, c, st = load(ls); k = len(c['t'])
    if k < 10: return dict(short=True, st=st or 'za malo cykli')
    i0 = int(0.8 * k); spin = (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW; p = c['dtheta-2pi'] / TW; t = lambda x: x[i0:].mean()
    return dict(short=False, st=st, Jp=t(c['J_tot'] - spin) - n, p=t(p), Jr=t(c['Jr']) - (n - 0.5), L=t(c['L']) - 0.5, ncyc=k)
RI = {}
for st in STEPS:
    for ch in PCH:
        for n in (1, 2):
            for q in QS:
                for kt, _ in KT[n]:
                    r = runinfo(lines(st, nmof(ch, n, q, kt), n), n)
                    if r is not None: RI[(st, ch, n, q, kt)] = r
pr("=== per bieg (srednie ostatnich 20 % cykli): J_p - n, p, y / p, Jr - (n - 1/2), L - 1/2 ===")
for (st, ch, n, q, kt), r in sorted(RI.items(), key=lambda z: (z[0][2], PCH.index(z[0][1]), STEPS.index(z[0][0]), z[0][3], z[0][4])):
    if r['short']: pr(f"  {st:2s} {ch} n{n} q{q:3d} {kt}: {r['st']}"); continue
    pr(f"  {st:2s} {ch} n{n} q{q:3d} {kt}: J_p - n {r['Jp']:+.3e} p {r['p']:+.4e} y/p {r['Jp'] / r['p']:+.4f} | Jr {r['Jr']:+.3e} L - 1/2 {r['L']:+.3e} | cykle {r['ncyc']}" + (f" | {r['st']}" if r['st'] else ''))
def klim(st, ch, n, q, key):
    rs = [RI.get((st, ch, n, q, kt)) for kt, _ in KT[n]]
    if any(r is None or r['short'] for r in rs): return None
    return np.polyfit([v for _, v in KT[n]], [r[key] for r in rs], 1)[1]
def Rq(st, ch, n=1, q=10):
    y0, p0 = klim(st, ch, n, q, 'Jp'), klim(st, ch, n, q, 'p'); return None if y0 is None or not p0 else y0 / p0
def rule(lab, test):
    ok = {ch: bool(safe(lambda: test(ch))) for ch in PCH}
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if ok[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(ok.values()) else 'NIE'}"); return ok
def series(st, ch, n):
    F = {}
    for q in QS:
        rs = []
        for kt, v in KT[n]:
            nm = nmof(ch, n, q, kt); ls = lines(st, nm, n); rs.append(meas(nm, ls, n, 0.5, v) if ls is not None else None)
        F[q] = serq(rs)
        if F[q] is None: return None
    return dict(F=F, R00=lim(F, 'R0'), held=all(F[q]['held'] for q in QS))
def comp(ch, n, R00):
    k = f"n{n}_L1"; Fe, Fc = EA['P']['F_' + k], EB['P']['F_' + k]; u = EA['P'][U[ch] + '_' + k]
    return dict(d=s2 * R00 * HA_MHZ, Fc=Fc, I=Fe + u - Fc)
SR = {(st, ch, n): safe(lambda: series(st, ch, n)) for st in STEPS for ch in PCH for n in (1, 2)}
pr("=== H930h: 0 STOP w 52 biegach nowych / z archiwum 929 H4; trzymanie 1S H4, 2S H2 i H4 przy wszystkich q ===")
new = [k for k in RI if (k[0] == 'H4') or (k[0] == 'H2' and k[2] == 2)]; bad = [k for k in new if RI[k]['short'] or RI[k]['st']]
pr(f"  biegi: {len(new)}, STOP / za krotkie: {bad if bad else 0}")
for ch in PCH:
    pr(f"  {ch}: trzymanie " + ', '.join(f"{st} n{n} {'T' if SR[(st, ch, n)] and SR[(st, ch, n)]['held'] else 'N'}" for st, n in (('H', 1), ('H', 2), ('H2', 1), ('H2', 2), ('H4', 1), ('H4', 2))))
rule('H930h', lambda ch: len(new) == 54 and not bad and all(SR[(st, ch, n)]['held'] for st, n in (('H4', 1), ('H2', 2), ('H4', 2))))
E = {}
for (st, ch, n), R in SR.items():
    if R is not None: c = comp(ch, n, R['R00']); E[(st, ch, n)] = MZ2E(c['d'] - c['Fc'])
pr("=== granice blokady: R0 po k przy q 10 / 30 / 100, R00, E = s^2 D00_ev - F_cl [ueV] ===")
for (st, ch, n), R in sorted(SR.items(), key=lambda z: (z[0][2], PCH.index(z[0][1]), STEPS.index(z[0][0]))):
    if R is None: pr(f"  {st:2s} {ch} ({n}, 1/2): brak"); continue
    pr(f"  {st:2s} {ch} ({n}, 1/2): R0 " + ' / '.join(f"{R['F'][q]['R0']:+.6e}" for q in QS) + f" | R00 {R['R00']:+.8e} | E {E[(st, ch, n)]:+.3f} ueV | trzymanie {'T' if R['held'] else 'N'}")
def order(x1, x2, x4):
    try:
        o = math.log2(abs(x1 - x2) / abs(x2 - x4)); return o, x4 + (x4 - x2) / (2 ** o - 1)
    except Exception: return None, None
pr("=== H930c (GLOWNA C): |E(H4) - E(H2)| <= 0,5 |E(H2) - E(H)| w 1S i 2S ===")
ORD = {}
for ch in PCH:
    for n in (1, 2):
        e = [E.get((st, ch, n)) for st in STEPS]
        if None in e: pr(f"  {ch} {n}S: brak"); continue
        o, e0 = order(*e); ORD[(ch, n)] = o
        pr(f"  {ch} {n}S: E H / H2 / H4 {e[0]:+.3f} / {e[1]:+.3f} / {e[2]:+.3f} ueV | roznice {e[1] - e[0]:+.3f} / {e[2] - e[1]:+.3f} stosunek {f4(safe(lambda: abs(e[2] - e[1]) / abs(e[1] - e[0])), '.3f')} | rzad {f4(o, '.2f')} H->0 {f4(e0, '+.3f')} ueV")
rule('H930c', lambda ch: all(abs(E[('H4', ch, n)] - E[('H2', ch, n)]) <= 0.5 * abs(E[('H2', ch, n)] - E[('H', ch, n)]) for n in (1, 2)))
pr("=== H930y: |R(H4) - R(H2)| <= 0,5 |R(H2) - R(H)|, R = y0 / p0 (1S, q 10, k -> 0); raport 2S ===")
for ch in PCH:
    for n in (1, 2):
        rr = [Rq(st, ch, n) for st in STEPS]; jr = [klim(st, ch, n, 10, 'Jr') for st in STEPS]; ll = [klim(st, ch, n, 10, 'L') for st in STEPS]
        o, r0 = order(*rr) if None not in rr else (None, None)
        pr(f"  {ch} {n}S: R " + ' / '.join(f4(x) for x in rr) + f" (rzad {f4(o, '.2f')}, H->0 {f4(r0)}) | Jr - (n - 1/2) " + ' / '.join(f4(x, '+.3e') for x in jr) + " | L - 1/2 " + ' / '.join(f4(x, '+.3e') for x in ll))
rule('H930y', lambda ch: abs(Rq('H4', ch) - Rq('H2', ch)) <= 0.5 * abs(Rq('H2', ch) - Rq('H', ch)))
pr("=== H930L (GLOWNA L): linia o-Ps przy H4 (1S i 2S przy H4), |nu / nu_Fee - 1| <= 1e-7; RAPORT: H / H2 / H4 / H->0 (Richardson osobno 1S, 2S) ===")
LN = {}; okl = None
for ch in PCH:
    B = EA['P']['binding_MHz']; m = MEAS[ch]; out = {}
    def nu(r1, r2): a, b = comp(ch, 1, r1), comp(ch, 2, r2); return 0.75 * B + (b['d'] + b['I']) - (a['d'] + a['I'])
    for st in STEPS:
        if SR[(st, ch, 1)] is not None and SR[(st, ch, 2)] is not None: out[st] = nu(SR[(st, ch, 1)]['R00'], SR[(st, ch, 2)]['R00'])
    r0 = []
    for n in (1, 2):
        rs = [SR[(st, ch, n)]['R00'] if SR[(st, ch, n)] else None for st in STEPS]; r0.append(order(*rs)[1] if None not in rs else None)
    if None not in r0: out['H->0~'] = nu(*r0)
    LN[ch] = out
    for lab, v in out.items():
        s = f"  P {ch} {lab:6s}: {v:,.3f} MHz = {2.99792458e11 / v:.6f} nm = {v / HA_MHZ * HA_EV:.8f} eV"
        if m: s += f"; wobec Fee 1993 {v - m:+,.3f} MHz = {(v - m) / m:+.3e} = {MZ2E(v - m):+.3f} ueV"
        if lab == 'H4' and m: okl = abs(v - m) <= 1e-7 * m; s += f" {'T' if okl else 'N'}"
        pr(s)
pr(f"H930L: o-Ps {'T' if okl else 'N'} -> {'TAK' if okl else 'NIE'} (p-Ps bez pomiaru: raport)")
for lab in ('H', 'H2', 'H4', 'H->0~'):
    d = safe(lambda: LN['oPs'][lab] - LN['pPs'][lab])
    if d is not None: pr(f"  o-Ps - p-Ps {lab:6s}: {d:+,.3f} MHz = {MZ2E(d):+.4f} ueV")
pr("=== RAPORT wodor: linie bez zmian od 929 (Z -2,36e-9 od Parthey 2011, F=0 -2,55e-8, F=1 -2,57e-8; brak nowych biegow) ===")
