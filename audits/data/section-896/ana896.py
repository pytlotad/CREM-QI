# Audit 896: hydrogen MODE 1 with self-reaction LL -- verdicts H896r, b, s, t + report -> out/ana896.txt.
# Written after prereg896.txt and the launch, before any result.  S per orbit from 895 POST HOC (prereg values).  Energy column EJ (EFIX 1).
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = 2466061413.187   # Parthey 2011
S895 = {'c': -5.11e-5, 'e6': -7.90e-5, 'e2': -5.36e-3}; CHS = ('Z', 'F0', 'F1'); ORB = ('c', 'e6', 'e2'); KS = (1, 4, 16)
def load(p):
    hdr = {}; rows = []; cols = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}
def Rref(mu, M, C, J, L):
    al = 1 / C; N = J - L + math.sqrt(max(L * L - al * al, 1e-30)); a = J * J / mu
    return mu * C * C * ((1 + al * al / (N * N)) ** -0.5 - 1) + mu / (2 * J * J) - 1 / (8 * M * C * C * a * a)
def kep_r4(mu, n, e, N=400000):
    a = n * n / mu; u = np.linspace(0, 2 * np.pi, N, endpoint=False); r = a * (1 - e * np.cos(u)); w = r / a; return ((r ** -4.0) * w).sum() / w.sum()
K = {}; B = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    name = os.path.basename(p)[:-4]; h, c = load(p); n = len(c['t'])
    M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; C = h['C']
    if name.startswith('K_'):
        s = c['k'] >= 2
        if s.sum() < 3: continue
        r4 = kep_r4(mu, round(h['N0']), h['E0'])
        K[name] = dict(dEdt=np.polyfit(c['t'][s], c['EJ'][s], 1)[0], self_=-(2 / (3 * C ** 3)) * (1 / h['M1'] ** 2 + 1 / h['M2'] ** 2) * r4, cross=-4 * r4 / (3 * M * mu * C ** 3), ncyc=int(s.sum()))
    else:
        if n < 10: continue
        k0 = int(0.8 * n); Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Jt = c['J_tot'][k0:].mean(); Ek = c['EJ'][k0:].mean(); Lk = c['L'][k0:].mean()
        B[name] = dict(mu=mu, n=round(h['N0']), kap=h['KAPPA'], Jk=Jp[k0:].mean(), dr=Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean(), Lk=Lk, L0=h['N0'] * math.sqrt(1 - h['E0'] ** 2),
                       Ek=Ek, Jt=Jt, D=Ek + mu / (2 * Jt * Jt), Rr=Rref(mu, M, C, Jt, Lk), ncyc=n, tend=c['t'][-1], E1=c['EJ'][:max(3, n // 20)].mean())
pr("=== K: tempo rozpraszania przy kappa 0 ===")
okr = True; nr = 0; dEK = {}
for o in ORB:
    for ch in CHS:
        a, b = K.get(f'K_{o}_{ch}_L0'), K.get(f'K_{o}_{ch}_L1')
        if a is None or b is None: okr = False; pr(f"  {o} {ch}: brak danych"); continue
        nr += 1; pred = b['self_'] + b['cross']; q = b['dEdt'] / pred; g = 0.9 <= q <= 1.1; okr &= g; dEK[(o, ch)] = b['dEdt'] - a['dEdt']
        pr(f"  {o:2s} {ch:3s}: dE/dt LL0 {a['dEdt']:+.4e} (wzajemny {a['cross']:+.4e}, {a['dEdt'] / a['cross']:.4f})  LL1 {b['dEdt']:+.4e} (samoreakcja + wzajemny {pred:+.4e}, {q:.4f}) {'T' if g else 'N'}"
           f"  LL1 - LL0 {b['dEdt'] - a['dEdt']:+.4e} (samoreakcja {b['self_']:+.4e}, {(b['dEdt'] - a['dEdt']) / b['self_']:.4f})  cykle {a['ncyc']}/{b['ncyc']}")
pr(f"H896r (9): {'TAK' if okr and nr == 9 else 'NIE'}")
pr("=== B: wszystkie biegi ===")
for k in sorted(B):
    r = B[k]; pr(f"  {k:16s} kappa {r['kap']:+.3e} J_phi - n {r['Jk'] - r['n']:+.4e} dryf {r['dr']:+.1e} {'BLOK' if abs(r['dr']) < 1e-6 else '----'}  L_k/L0 {r['Lk'] / r['L0']:.5f}"
                 f"  E(start) {r['E1']:.9f} E_k {r['Ek']:.9f}  D {r['D']:+.4e} R_ref {r['Rr']:+.4e} (D/R_ref {r['D'] / r['Rr']:.4f})  cykle {r['ncyc']} t_k {r['tend']:.0f}")
lock = lambda r: r is not None and abs(r['dr']) < 1e-6
okb = True; pr("=== H896b: k 1, LL 1 ===")
for o in ORB:
    for ch in CHS:
        r = B.get(f'B_{o}_{ch}_k1_L1'); g = lock(r); okb &= g; pr(f"  {o:2s} {ch:3s}: {'blokada' if g else 'BRAK blokady'}  dryf {r['dr'] if r else float('nan'):+.1e}")
pr(f"H896b (9): {'TAK' if okb else 'NIE'}")
pr("=== H896s (GLOWNA S): Delta = J_phi(LL1) - J_phi(LL0) wobec P = S(895) (dE/dt LL1 - LL0) / kappa ===")
oks = True
for o in ORB:
    for ch in CHS:
        npair = 0; gall = True
        for k in KS:
            a, b = B.get(f'B_{o}_{ch}_k{k}_L0'), B.get(f'B_{o}_{ch}_k{k}_L1')
            if a is None or b is None or (o, ch) not in dEK: pr(f"  {o} {ch} k{k}: brak danych"); continue
            Dl = b['Jk'] - a['Jk']; P = S895[o] * dEK[(o, ch)] / b['kap']; both = lock(a) and lock(b); dE = b['mu'] / b['n'] ** 3 * Dl
            msg = ''
            if both: npair += 1; g = abs(Dl / P - 1) < 0.25; gall &= g; msg = 'T' if g else 'N'
            else: msg = f"(bez pary: LL0 {'B' if lock(a) else '-'} LL1 {'B' if lock(b) else '-'})"
            pr(f"  {o:2s} {ch:3s} k{k:<2d}: Delta {Dl:+.4e} P {P:+.4e} Delta/P {Dl / P:.4f} {msg}  koszt fazy w energii (mu/n^3) Delta {dE:+.3e} Ha = {dE * HA_MHZ:+,.1f} MHz = {dE * HA_EV * 1e6:+.2f} ueV")
        g = gall and npair >= 1; oks &= g; pr(f"   -> {o} {ch}: par {npair}, {'TAK' if g else 'NIE'}")
pr(f"H896s (GLOWNA S, 9): {'TAK' if oks else 'NIE'}")
pr("=== H896t: progi blokady LL 1 w k ===")
okt = True
for o in ORB:
    for ch in CHS:
        ls = [lock(B.get(f'B_{o}_{ch}_k{k}_L1')) for k in KS]; mono = all(ls[i] <= ls[i + 1] for i in range(len(ls) - 1)); need = ls[-1] if o in ('c', 'e6') else True
        g = mono and need; okt &= g; pr(f"  {o:2s} {ch:3s}: blokady k1/k4/k16 {''.join('T' if l else 'N' for l in ls)} {'T' if g else 'N'}")
pr(f"H896t (9): {'TAK' if okt else 'NIE'}")
pr("=== linie kolowa n = 1 -> elipsa n = 2 przy tym samym k (E_k, bez ekstrapolacji; raport) ===")
for ll in (0, 1):
    for k in KS:
        LN = {}
        for ch in CHS:
            a, b = B.get(f'B_c_{ch}_k{k}_L{ll}'), B.get(f'B_e2_{ch}_k{k}_L{ll}')
            if a is None or b is None: continue
            e = b['Ek'] - a['Ek']; m = e * HA_MHZ; LN[ch] = m
            pr(f"  LL{ll} k{k:<2d} {ch:3s}: {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV, wobec 1S-2S {(m - REF) / REF:+.4e} = {(m - REF) / HA_MHZ * HA_EV * 1e6:+.1f} ueV"
               f"  {'' if lock(a) and lock(b) else '(bez blokady -- tylko raport)'}")
        if 'F0' in LN and 'F1' in LN: pr(f"  LL{ll} k{k}: F=1 - F=0 {LN['F1'] - LN['F0']:+.1f} MHz (pomiar -1242,85)")
