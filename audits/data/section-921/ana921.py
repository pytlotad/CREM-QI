# Audit 921: rules H921b, c, m, e, r + report (pre-registered in prereg921.txt).  Print only.  FEM columns: cycle integrals of work / torque / radial
# impulse per force component (E B X L S p c o), means muL, h_so, and L, K at the event.  Written before the results.
import os, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
CH = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}
FEMC = 'WE NE IE WB NB IB WX NX IX WL NL IL WS NS IS Wp Np Ip Wc Nc Ic Wo No Io muL hso Lev Kev'.split(); CX = 'EBXLSpc'
NM = sorted(os.path.basename(p)[:-4] for p in os.listdir(O) if p.endswith('.txt'))
# --- H921b: one pass through the 920 archive
ARC = {}
with tarfile.open(os.path.join(D, '..', 'section-920', 'runs', 'runs920.tar.xz'), 'r|xz') as tf:
    for m in tf:
        nm = os.path.basename(m.name)[:-4]
        if m.name.endswith('.txt') and nm in NM: ARC[nm] = tf.extractfile(m).read().decode().splitlines()
pr("=== H921b: K (FEM 0) bajtowo jak archiwum 920; P (FEM 1) po usunieciu 28 kolumn i naglowka 921 bajtowo jak archiwum 920 ===")
nk = npp = 0; NK = [n for n in NM if n.startswith('K_')]; NP = [n for n in NM if n.startswith('P_')]
for nm in NM:
    a = open(os.path.join(O, nm + '.txt')).read().splitlines(); b = ARC.get(nm)
    if b is None: pr(f"  {nm}: brak w archiwum 920"); continue
    if nm.startswith('K_'): g = a == b; nk += g
    else:
        a = [x for x in a if not x.startswith('# 921')]; g = len(a) == len(b)
        if g:
            for x, y in zip(a, b):
                if x.startswith('# k t'): g &= x == y + ' ' + ' '.join(FEMC)
                elif x.startswith('#') or not x.strip(): g &= x == y
                else: g &= x.rsplit(' ', 28)[0] == y
        npp += g
    if not g: pr(f"  {nm}: ROZNE")
pr(f"H921b: K {nk} / {len(NK)}, P {npp} / {len(NP)} -> {'TAK' if nk == len(NK) == 5 and npp == len(NP) == 20 else 'NIE'}")
# --- parse P runs
def parse(nm):
    cols = None; R = []
    for l in open(os.path.join(O, nm + '.txt')):
        if l.startswith('# k t'): cols = l.split()[1:]
        elif l.strip() and not l.startswith('#'): R.append([float(x) for x in l.split()])
    q = np.array(R); return {c: q[:, i] for i, c in enumerate(cols)}
RU = {}
for nm in NP:
    t = nm.split('_'); sp, ch, n, q = t[2], t[3], int(t[4][1:]), int(t[6][1:]); c = parse(nm); i0 = int(0.8 * len(c['t']))
    r = {x: c[x][i0:].mean() for x in FEMC[:26]}
    dr = c['dpr'][i0:]; r['xch'] = (dr - np.round(dr.mean())).mean(); r['L'] = c['L'][i0:].mean() - 0.5; r['J'] = c['J_tot'][i0:].mean() - n
    # closure, cycles k >= 2
    dL = np.diff(c['Lev']); dK = np.diff(c['Kev'])
    N = sum(c['N' + x] for x in CX)[1:]; W = sum(c['W' + x] for x in CX)[1:]
    mN = np.max(np.abs([c['N' + x][1:] for x in CX]), axis=0); mW = np.max(np.abs([c['W' + x][1:] for x in CX]), axis=0)
    r['cN'] = np.max(np.abs(N - dL) / mN); r['cW'] = np.max(np.abs(W - dK) / mW); RU[(sp, ch, n, q)] = r
pr("=== H921c: domkniecie w kazdym cyklu k >= 2: max |Sum N - dL| / max|N_X|, max |Sum W - dK| / max|W_X| (<= 1e-3) ===")
okc = True
for k, r in sorted(RU.items()):
    ok = r['cN'] <= 1e-3 and r['cW'] <= 1e-3; okc &= ok; pr(f"  {k[0]} {k[1]:3s} n{k[2]} q{k[3]:3d}: N {r['cN']:.2e} W {r['cW']:.2e} {'T' if ok else 'N'}")
pr(f"H921c: {'TAK' if okc else 'NIE'}")
pr("=== RAPORT: srednie na cykl (ostatnie 20 %): moment N_X, praca W_X, impuls radialny I_X; muL, h_so; x_chi, L - 1/2, J_tot - n ===")
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n, q in ((1, 10), (1, 30), (1, 100), (2, 10)):
            r = RU.get((sp, ch, n, q))
            if r is None: continue
            pr(f"  {sp} {ch:3s} n{n} q{q:3d}: N " + ' '.join(f"{x} {r['N' + x]:+.3e}" for x in CX + 'o'))
            pr(f"  {'':16s} W " + ' '.join(f"{x} {r['W' + x]:+.3e}" for x in CX + 'o'))
            pr(f"  {'':16s} I " + ' '.join(f"{x} {r['I' + x]:+.3e}" for x in CX + 'o'))
            pr(f"  {'':16s} muL {r['muL']:+.6e} h_so {r['hso']:+.6e} | x_chi {r['xch']:+.3e} L - 1/2 {r['L']:+.3e} J_tot - n {r['J']:+.3e}"
               f" | N_B / N_c {r['NB'] / r['Nc']:+.3e} (N_E + N_X) / N_p {(r['NE'] + r['NX']) / r['Np']:+.3e} I_c / I_B {r['Ic'] / r['IB']:+.3e}"
               + (f" I_c / I_o {r['Ic'] / r['Io']:+.3e}" if r['Io'] != 0 else ''))
def rule(lab, test):
    ok = {}
    for ch in CH['H']:
        v = [test(RU[('H', ch, 1, q)]) for q in (10, 30, 100)]; ok[ch] = all(v); pr(f"  {ch:3s}: " + ' '.join('T' if x else 'N' for x in v) + f" -> {'T' if ok[ch] else 'N'}")
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if ok[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(ok.values()) else 'NIE'}")
pr("=== H921m (GLOWNA M): |N_c + N_B| <= 0,1 |N_c| (1S, q 10 / 30 / 100) ==="); rule('H921m', lambda r: abs(r['Nc'] + r['NB']) <= 0.1 * abs(r['Nc']))
pr("=== H921e: |N_p + N_E + N_X| <= 0,1 |N_p| (1S, q 10 / 30 / 100) ==="); rule('H921e', lambda r: abs(r['Np'] + r['NE'] + r['NX']) <= 0.1 * abs(r['Np']))
pr("=== H921r: 0,5 <= |I_c / I_B| <= 2 (Z, F) lub 0,5 <= |I_c / I_o| <= 2 (F) we wszystkich q (1S) ===")
okr = {}
for ch in CH['H']:
    rs = [RU[('H', ch, 1, q)] for q in (10, 30, 100)]
    b = all(r['IB'] != 0 and 0.5 <= abs(r['Ic'] / r['IB']) <= 2 for r in rs); o = ch != 'Z' and all(r['Io'] != 0 and 0.5 <= abs(r['Ic'] / r['Io']) <= 2 for r in rs)
    okr[ch] = b or o; pr(f"  {ch:3s}: przez B {'T' if b else 'N'}, przez o {'T' if o else ('-' if ch == 'Z' else 'N')} -> {'T' if okr[ch] else 'N'}")
pr("H921r: " + ', '.join(f"{c} {'T' if okr[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okr.values()) else 'NIE'}")
