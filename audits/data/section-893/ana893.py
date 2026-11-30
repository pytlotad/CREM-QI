# Audit 893: MODE 1 at kappa 0 -- verdicts H893z, c, s, o, r, h + report -> out/ana893.txt.
# Written after prereg893.txt and the launch, before any result.  892 R0 read from ../section-892/out/ana892.txt.
import os, glob, math, re, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
def load(p):
    hdr = {}; rows = []; cols = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return hdr, {c: q[:, i] for i, c in enumerate(cols)}
def kep(m1, m2, n, e, N=200000):   # nominal Kepler orbit: time averages (dt ~ r du)
    M = m1 + m2; mu = m1 * m2 / M; a = n * n / mu; u = np.linspace(0, 2 * np.pi, N, endpoint=False); r = a * (1 - e * np.cos(u)); w = r / a
    nm = math.sqrt(1 / (mu * a ** 3)); sq = math.sqrt(1 - e * e); ud = nm / (1 - e * np.cos(u))
    vx, vy, x, y = -a * np.sin(u) * ud, a * sq * np.cos(u) * ud, a * (np.cos(u) - e), a * sq * np.sin(u); v2 = vx * vx + vy * vy; vr = (x * vx + y * vy) / r
    LD = (mu / M) * (v2 + vr * vr) / (2 * C0 * C0 * r); avg = lambda f: (f * w).sum() / w.sum()
    return dict(LDa=avg(LD), LDp=LD[0], r4=avg(r ** -4.0))
C0 = 137.0
def Rref(mu, M, C, J, L):
    al = 1 / C; N = J - L + math.sqrt(L * L - al * al); a = J * J / mu
    return mu * C * C * ((1 + al * al / (N * N)) ** -0.5 - 1) + mu / (2 * J * J) - 1 / (8 * M * C * C * a * a)
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    h, c = load(p); name = os.path.basename(p)[:-4]; M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; C = h['C']; s = c['k'] >= 2
    Jt, dJ, L, Ec, EJ, t = c['J_tot'][s], c['dJ'][s], c['L'][s], c['E'][s], c['EJ'][s], c['t'][s]; Jc = Jt + dJ
    kp = kep(h['M1'], h['M2'], round(h['N0']), h['E0'])
    R[name] = dict(sp='H' if h['M1'] > 2 else 'P', mu=mu, M=M, Jt=Jt.mean(), dJ=dJ.mean(), L=L.mean(), Ec=Ec.mean(), EJ=EJ.mean(), sEc=np.median(c['sEc'][s]), sEj=np.median(c['sEj'][s]),
                   RJ=np.mean(EJ + mu / (2 * Jc * Jc)), Rc=np.mean(Ec + mu / (2 * Jt * Jt)), Rr=np.mean([Rref(mu, M, C, j, l) for j, l in zip(Jc, L)]),
                   dEdt=np.polyfit(t, EJ, 1)[0], dEp=-4 / (3 * M * mu * C ** 3) * kp['r4'], LDa2=2 * kp['LDa'], LDp2=2 * kp['LDp'], ncyc=int(s.sum()))
pr("=== wszystkie biegi (srednie po cyklach 2 .. ostatni) ===")
for k, r in sorted(R.items()):
    pr(f"  {k:12s} J_tot {r['Jt']:.9f} dJ {r['dJ']:.3e} L {r['L']:.7f}  E_code {r['Ec']:.10f} E_J {r['EJ']:.10f}  sEc {r['sEc']:.3e} sEj {r['sEj']:.3e}"
       f"  R_code {r['Rc']:+.4e} R_J {r['RJ']:+.4e} R_ref {r['Rr']:+.4e} (R_J/R_ref {r['RJ'] / r['Rr']:.5f})  2<L_D> {r['LDa2']:.3e} 2L_D(peri) {r['LDp2']:.3e}"
       f"  dE/dt {r['dEdt']:+.3e} (przew. {r['dEp']:+.3e}, {r['dEdt'] / r['dEp']:.3f})  cykle {r['ncyc']}")
CHS = {'H': ('Z', 'F0', 'F1'), 'P': ('Z', 'pPs', 'oPs')}; ORB = ('c', 'e3', 'e6', 'e2')
okz = okc = oks = oko = okr = okh = True
pr("=== reguly ===")
for sp in ('H', 'P'):
    for o in ORB:
        z = R[f'{sp}_Z_{o}']
        for ch in CHS[sp]:
            r = R[f'{sp}_{ch}_{o}']; gz = True
            if ch != 'Z': gz = abs(r['RJ'] - z['RJ']) < 1e-12; okz &= gz
            gc = None
            if o != 'c': gc = r['sEj'] < 0.05 * r['sEc']; okc &= gc
            gs = abs(r['RJ'] - r['Rr']) < 0.01 * abs(r['Rr']); oks &= gs; q = r['dEdt'] / r['dEp']; gr = 0.9 <= q <= 1.1; okr &= gr
            pr(f"  {sp} {ch:3s} {o:2s}: z {'-' if ch == 'Z' else ('T' if gz else 'N')}  sEj/sEc {r['sEj'] / r['sEc'] if r['sEc'] > 0 else float('nan'):.4f} {'-' if gc is None else ('T' if gc else 'N')}"
               f"  R_J/R_ref {r['RJ'] / r['Rr']:.5f} {'T' if gs else 'N'}  R_code/R_ref {r['Rc'] / r['Rr']:.4f}  dE/dt / przew. {q:.4f} {'T' if gr else 'N'}")
t892 = open(os.path.join(D, '..', 'section-892', 'out', 'ana892.txt')).read()
for tag, o in (('W1', 'e6'), ('W2', 'e2')):
    for ch in CHS['H']:
        R0 = float(re.search(rf"  {tag} {ch}\s*: .*? R0 ([-+0-9.e]+)", t892).group(1)); r = R[f'H_{ch}_{o}']; g = abs(r['Rc'] - R0) < 0.01 * abs(R0); oko &= g
        pr(f"  H893o {tag} {ch:3s}: R_code(kappa 0) {r['Rc']:+.4e} R0(892) {R0:+.4e} roznica {(r['Rc'] - R0) / abs(R0):+.4%} {'T' if g else 'N'}")
for sp in ('H', 'P'):
    a, b = R[f'KH_{sp}_Z_e6'], R[f'{sp}_Z_e6']; g = abs(a['RJ'] - b['RJ']) < 1e-3 * abs(b['Rr']); okh &= g
    pr(f"  H893h {sp}: R_J(KH) - R_J {a['RJ'] - b['RJ']:+.3e} (prog {1e-3 * abs(b['Rr']):.1e}) {'T' if g else 'N'}")
for nm, ok in (('H893z (16)', okz), ('H893c (18)', okc), ('H893s (GLOWNA S, 24)', oks), ('H893o (6)', oko), ('H893r (24)', okr), ('H893h (2)', okh)): pr(f"{nm}: {'TAK' if ok else 'NIE'}")
pr("=== linie kolowa n = 1 -> elipsa n = 2 (E_J, kappa 0, bez blokady -- raport) ===")
LN = {}
for sp in ('H', 'P'):
    for ch in CHS[sp]:
        e = R[f'{sp}_{ch}_e2']['EJ'] - R[f'{sp}_{ch}_c']['EJ']; m = e * HA_MHZ; ref = REF[sp]; LN[(sp, ch)] = m
        pr(f"  {sp} {ch:3s}: {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV, wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV")
pr(f"  F=1 - F=0 {LN[('H', 'F1')] - LN[('H', 'F0')]:+.3f} MHz, o-Ps - p-Ps {LN[('P', 'oPs')] - LN[('P', 'pPs')]:+.3f} MHz (przy kappa 0 zero z konstrukcji)")
