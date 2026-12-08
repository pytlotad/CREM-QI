# Audit 940: rules H940r, v, s, L + report (pre-registered in prereg940.txt).  No new runs; archives 923 / 929 / 930 / 939.
# Line as ana930: nu = 3/4 B + (d2 + I2) - (d1 + I1), d = s^2 R00 HA_MHZ.  Procedure M2: per (n, ch, q, k) X0 from X0 + b h^2 + c h^3 exactly
# through H / H2 / H4; R0(q) = linear k -> 0 of X0; R00 = linear q limit (ana911 lim).  Variants R2 (X0 + b h^2, least squares), Q4 (1S q 10 four steps).
import os, math, tarfile, numpy as np
D940 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D940, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D940; __file__ = os.path.join(D, 'ana940.py')
_load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = {sp: eng(sp, 'A') for sp in 'HP'}, {sp: eng(sp, 'B') for sp in 'HP'}; s2 = (137.0 / EA['H']['alpha_inv']) ** 2
U = {'pPs': 'U0', 'oPs': 'U1'}; MEAS = {'oPs': 1233607216.4, 'pPs': None}; PCH = ('pPs', 'oPs'); STEPS = ('H', 'H2', 'H4'); HS = {'H': 1.0, 'H2': 0.5, 'H4': 0.25, 'H8': 0.125}
KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
REF930 = {('oPs', 'H4'): 1233607624.904, ('pPs', 'H4'): 1233785629.019}
nmof = lambda ch, n, q, kt: f"P_P_P_{ch}_n{n}_L1_q{q}_{kt}"
def safe(f):
    try: return f()
    except Exception: return None
A = {}
for sec, parts in (('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz')), ('929', ('runs929_1.tar.xz', 'runs929_2.tar.xz')), ('930', ('runs930.tar.xz',)), ('939', ('runs939.tar.xz',))):
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if not (b.endswith('.txt') and 'P_P_P_' in b and '_L1_q' in b): continue
                pre = b.split('_P_P_P_')[0] if not b.startswith('P_P_P_') else ''; nm = b[len(pre) + 1 if pre else 0:-4]
                if sec == '923' and pre == '': A[('H', nm)] = tf.extractfile(m).read()
                if sec == '929' and pre in ('H2', 'H4'): A[(pre, nm)] = tf.extractfile(m).read()
                if sec == '930' and pre in ('P4', 'S4'): A[('H4', nm)] = tf.extractfile(m).read()
                if sec == '930' and pre == 'S2': A[('H2', nm)] = tf.extractfile(m).read()
                if sec == '939' and pre == 'H8': A[('H8', nm)] = tf.extractfile(m).read()
def run(st, ch, n, q, kt, v):
    k = (st, nmof(ch, n, q, kt)); return meas(k[1], A[k].decode().splitlines(), n, 0.5, v) if k in A else None
RS = {(st, ch, n, q, kt): run(st, ch, n, q, kt, v) for st in ('H', 'H2', 'H4', 'H8') for ch in PCH for n in (1, 2) for q in QS for kt, v in KT[n]}
RS = {k: v for k, v in RS.items() if v is not None}
UE = lambda x: s2 * x * HA_EV * 1e6
pr(f"=== dane: {len(RS)} biegow (oczekiwane 3 kroki x 2 kanaly x 2 stany x 9 + H8 6 = 114) ===")
bad = [k for k, r in RS.items() if 'Ek' not in r or r['st'] or not held(r)]; pr(f"  bez trzymania / STOP: {bad if bad else 0}")
def comp(ch, n, R00):
    k = f"n{n}_L1"; Fe, Fc = EA['P']['F_' + k], EB['P']['F_' + k]; u = EA['P'][U[ch] + '_' + k]
    return dict(d=s2 * R00 * HA_MHZ, Fc=Fc, I=Fe + u - Fc)
def nu(ch, r1, r2): a, b = comp(ch, 1, r1), comp(ch, 2, r2); return 0.75 * EA['P']['binding_MHz'] + (b['d'] + b['I']) - (a['d'] + a['I'])
def Elev(ch, n, R00): c = comp(ch, n, R00); return MZ2E(c['d'] - c['Fc'])
def x0(xs, hs, model):
    hs = np.array(hs); xs = np.array(xs)
    if model == 'M2': M = np.vstack([np.ones(3), hs ** 2, hs ** 3]).T; c = np.linalg.solve(M, xs); return c
    if model == 'R2': M = np.vstack([np.ones(len(hs)), hs ** 2]).T; return np.linalg.lstsq(M, xs, rcond=None)[0]
    if model == 'Q4': M = np.vstack([np.ones(4), hs ** 2, hs ** 3]).T; return np.linalg.lstsq(M, xs, rcond=None)[0]
def Dser(ch, n, q, kt, sts): return [RS[(st, ch, n, q, kt)]['D'] for st in sts]
def R00(ch, n, how):
    R0 = []
    for q in QS:
        xs = []
        for kt, v in KT[n]:
            if how in STEPS + ('H8',): xs.append(RS[(how, ch, n, q, kt)]['D']); continue
            if how == 'Q4' and n == 1 and q == 10: xs.append(x0(Dser(ch, n, q, kt, ('H', 'H2', 'H4', 'H8')), [1, .5, .25, .125], 'Q4')[0]); continue
            xs.append(x0(Dser(ch, n, q, kt, STEPS), [1, .5, .25], 'R2' if how == 'R2' else 'M2')[0])
        R0.append(np.polyfit([v for _, v in KT[n]], xs, 1)[1])
    return np.polyfit(QS, R0, 1)[1]
pr("=== H940r: odtworzenie linii 930 przy H4 (procedura 930: kroki osobno) do 0,001 MHz ===")
okr = {}
for ch in PCH:
    v = nu(ch, R00(ch, 1, 'H4'), R00(ch, 2, 'H4')); okr[ch] = abs(v - REF930[(ch, 'H4')]) <= 1e-3
    pr(f"  {ch}: {v:,.3f} MHz (930 {REF930[(ch, 'H4')]:,.3f}) {'T' if okr[ch] else 'N'}")
pr(f"H940r: " + ', '.join(f"{c} {'T' if okr[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(okr.values()) else 'NIE'}")
pr("=== H940v: 1S q 10 |X0(M2 z H, H2, H4) - X0(4 kroki)| <= 0,01 ueV ===")
okv = True
for ch in PCH:
    for kt, _ in KT[1]:
        a = UE(x0(Dser(ch, 1, 10, kt, STEPS), [1, .5, .25], 'M2')[0]); b = UE(x0(Dser(ch, 1, 10, kt, ('H', 'H2', 'H4', 'H8')), [1, .5, .25, .125], 'Q4')[0]); t = abs(a - b) <= 0.01; okv &= t
        pr(f"  {ch} {kt}: roznica {a - b:+.4f} ueV {'T' if t else 'N'}")
pr(f"H940v: {'TAK' if okv else 'NIE'}")
pr("=== H940s: 2S w M2 |cH^3| <= 0,3 |bH^2| (9 / 9 na kanal); raport bH^2, cH^3 [ueV] ===")
oks = {}
for ch in PCH:
    n_ok = 0
    for q in QS:
        for kt, _ in KT[2]:
            c = x0(Dser(ch, 2, q, kt, STEPS), [1, .5, .25], 'M2'); t = abs(c[2]) <= 0.3 * abs(c[1]); n_ok += t
            pr(f"  {ch} 2S q{q:3d} {kt}: bH^2 {UE(c[1]):+.4f} cH^3 {UE(c[2]):+.4f} | D(H4) - X0 {UE(Dser(ch, 2, q, kt, ('H4',))[0] - c[0]):+.4f} {'T' if t else 'N'}")
    oks[ch] = n_ok == 9; pr(f"  {ch}: {n_ok} / 9")
pr(f"H940s: " + ', '.join(f"{c} {'T' if oks[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
pr("=== 1S w M2: bH^2, cH^3, D(H4) - X0 [ueV] ===")
for ch in PCH:
    for q in QS:
        for kt, _ in KT[1]:
            c = x0(Dser(ch, 1, q, kt, STEPS), [1, .5, .25], 'M2'); pr(f"  {ch} 1S q{q:3d} {kt}: bH^2 {UE(c[1]):+.4f} cH^3 {UE(c[2]):+.4f} | D(H4) - X0 {UE(Dser(ch, 1, q, kt, ('H4',))[0] - c[0]):+.4f}")
pr("=== poziomy E = s^2 R00 - F_cl [ueV] i linie: kroki H / H2 / H4 (930) i warianty M2 / R2 / Q4 ===")
LN = {}
for ch in PCH:
    m = MEAS[ch]; LN[ch] = {}
    for how in ('H', 'H2', 'H4', 'M2', 'R2', 'Q4'):
        r1, r2 = R00(ch, 1, how), R00(ch, 2, how); v = nu(ch, r1, r2); LN[ch][how] = v
        s = f"  {ch} {how:2s}: E1S {Elev(ch, 1, r1):+.4f} E2S {Elev(ch, 2, r2):+.4f} ueV | {v:,.3f} MHz = {2.99792458e11 / v:.6f} nm = {v / HA_MHZ * HA_EV:.8f} eV"
        if m: s += f" | Fee 1993 {v - m:+,.3f} MHz = {(v - m) / m:+.3e} = {MZ2E(v - m):+.4f} ueV"
        pr(s)
    sp = [LN[ch][h] for h in ('M2', 'R2', 'Q4')]; pr(f"  {ch}: rozrzut wariantow M2 / R2 / Q4 {max(sp) - min(sp):.3f} MHz = {MZ2E(max(sp) - min(sp)):.4f} ueV")
for how in ('H4', 'M2'): pr(f"  o-Ps - p-Ps {how}: {LN['oPs'][how] - LN['pPs'][how]:+,.3f} MHz = {MZ2E(LN['oPs'][how] - LN['pPs'][how]):+.4f} ueV")
pr("=== H940L (GLOWNA L): o-Ps (M2) |nu / nu_Fee - 1| <= 1e-7 ===")
v = LN['oPs']['M2']; m = MEAS['oPs']; okl = abs(v - m) <= 1e-7 * m
pr(f"H940L: o-Ps {(v - m) / m:+.3e} -> {'TAK' if okl else 'NIE'} (p-Ps bez pomiaru: raport)")
