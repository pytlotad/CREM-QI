# Audit 899: self-reaction return (SRET) -- verdicts H899r, a, b, c, n + report -> out/ana899.txt.
# Written after prereg899.txt and the launch, before any result.  Reference: 895 B / K x1 from ../section-895/runs/runs895.tar.xz; S from
# ../section-895/out/ana895_posthoc.txt (mean over k per orbit, system, channel).  Definitions as ana895.py (EJ energy, 20 % tail, drift).
import os, glob, math, re, tarfile, tempfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
def load(p):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
def Rref(mu, M, C, J, L):
    al = 1 / C; N = J - L + math.sqrt(L * L - al * al); a = J * J / mu
    return mu * C * C * ((1 + al * al / (N * N)) ** -0.5 - 1) + mu / (2 * J * J) - 1 / (8 * M * C * C * a * a)
def summ(p):
    h, c, stop = load(p); n = len(c['t'])
    if n < 10: return dict(ok=False, stop=stop, ncyc=n)
    M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Jt = c['J_tot'][k0:].mean(); Ek = c['EJ'][k0:].mean(); Lk = c['L'][k0:].mean()
    dr = Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean()
    return dict(ok=True, stop=stop, sp='H' if h['M1'] > 2 else 'P', mu=mu, M=M, C=h['C'], n=round(h['N0']), e=h['E0'], kap=h['KAPPA'], Jt=Jt, Jk=Jp[k0:].mean(), Lk=Lk,
                L0=h['N0'] * math.sqrt(1 - h['E0'] ** 2), Ek=Ek, D=Ek + mu / (2 * Jt * Jt), Rr=Rref(mu, M, h['C'], Jt, Lk), dr=dr, lock=abs(dr) < 1e-6, tend=c['t'][-1])
def rate(p):
    h, c, stop = load(p); s = c['k'] >= 2
    return np.polyfit(c['t'][s], c['EJ'][s], 1)[0] if s.sum() >= 3 else float('nan')
R = {os.path.basename(p)[:-4]: p for p in glob.glob(os.path.join(O, '*.txt'))}
tmp = tempfile.mkdtemp(); REFP = {}
with tarfile.open(os.path.join(D, '..', 'section-895', 'runs', 'runs895.tar.xz')) as tf:
    for m in tf.getmembers():
        if m.name.endswith('.txt'): tf.extract(m, tmp); REFP[os.path.basename(m.name)[:-4]] = os.path.join(tmp, m.name)
SS = {}
for ln in open(os.path.join(D, '..', 'section-895', 'out', 'ana895_posthoc.txt')):
    m = re.match(r'\s+([HP]) (\S+)\s+(\S+)\s+\((\w+),', ln)
    if m: SS[(m.group(2), m.group(3))] = np.mean([float(x) for x in re.findall(r'S ([-+0-9.e]+)', ln)])
ORB = {'c': ('C', 'CP'), 'e6': ('W1', 'P1'), 'e2': ('W2', 'P2')}; TAG2ORB = {v: o for o, t in ORB.items() for v in t}
CHS = {'H': ('Z', 'F0', 'F1'), 'P': ('Z', 'pPs', 'oPs')}; KS = ('k05', 'k10', 'k20')
pr("=== H899r: tempo przy kappa 0 (K: LL 1 SRET 1; K0: LL 1 SRET 0; 895 K x1: LL 0 XRET 1) ===")
okr = True; DSELF = {}
for sp in ('H', 'P'):
    for o in ('c', 'e6', 'e2'):
        a = rate(R[f'K_{sp}_Z_{o}']); b = rate(R[f'K0_{sp}_Z_{o}']); r0 = rate(REFP[f'K_{sp}_Z_{o}_x1']); ds = b - r0; DSELF[(sp, o)] = ds
        g = abs(a - r0) < 0.02 * abs(ds); okr &= g
        pr(f"  {sp} {o:2s}: K {a:+.4e}  K0 {b:+.4e}  895 x1 {r0:+.4e}  samoreakcja (K0 - x1) {ds:+.4e}  (K - x1) / samoreakcja {(a - r0) / ds:+.2e} {'T' if g else 'N'}")
pr(f"H899r (6): {'TAK' if okr else 'NIE'}")
def runs(arm, tag, ch):
    if tag in ('C', 'CP'): return [(f"{arm}_{tag}_{ch}", f"{tag}_{ch}", 1.0)]
    return [(f"{arm}_{tag}_{ch}_{kt}", f"{tag}_{ch}_{kt}", {'k05': 0.5, 'k10': 1.0, 'k20': 2.0}[kt]) for kt in KS]
pr("=== S (LL 1, SRET 1) wobec 895 ref (LL 0): blokady, Delta, P, Delta / P ===")
oka = okc = True; okb = {'H': True, 'P': True}; RES = {}
for sp, tags in (('H', ('C', 'W1', 'W2')), ('P', ('CP', 'P1', 'P2'))):
    for tag in tags:
        o = TAG2ORB[tag]
        for ch in CHS[sp]:
            npair = 0; good = True
            for nm, rn, k in runs('S', tag, ch):
                s = summ(R[nm]); r = summ(REFP[rn]); RES[nm] = (s, r)
                if not s['ok']: pr(f"  {nm:14s} BRAK DANYCH {s['stop']}"); okc = False; good = False; continue
                P = SS[(tag, ch)] * DSELF[(sp, o)] / s['kap']; Dl = s['Jk'] - r['Jk']; okc &= s['lock'] == r['lock']
                if tag in ('W2', 'P2'): okb[sp] &= s['lock']
                if s['lock'] and r['lock']: npair += 1; g = abs(Dl / P) < 0.02; good &= g
                else: g = None
                pr(f"  {nm:14s} J_phi-n {s['Jk'] - s['n']:+.4e} dryf {s['dr']:+.1e} {'B' if s['lock'] else '-'} | ref {r['Jk'] - r['n']:+.4e} {'B' if r['lock'] else '-'} | Delta {Dl:+.3e}"
                   f" P {P:+.3e} Delta/P {Dl / P:+.4f} {'' if g is None else ('T' if g else 'N')} | L_k/L0 {s['Lk'] / s['L0']:.5f} (ref {r['Lk'] / r['L0']:.5f}) | (mu/n^3) Delta {s['mu'] / s['n'] ** 3 * Dl * HA_EV * 1e6:+.3f} ueV"
                   f" | E_k {s['Ek']:.11f} D/R_ref {s['D'] / s['Rr']:.4f} {s['stop'] or ''}")
            gg = good and npair > 0; oka &= gg; pr(f"    -> {sp} {tag} {ch}: par {npair}, {'T' if gg else 'N'}")
pr(f"H899a (GLOWNA A, 18): {'TAK' if oka else 'NIE'}")
pr(f"H899b: wodor {'TAK' if okb['H'] else 'NIE'}, Ps {'TAK' if okb['P'] else 'NIE'} -> {'TAK' if okb['H'] and okb['P'] else 'NIE'}")
pr(f"H899c (42): {'TAK' if okc else 'NIE'}")
pr("=== H899n: Ps bez zwrotu (LL 1, SRET 0, k 1) ===")
okn = True
for tag in ('CP', 'P1', 'P2'):
    for ch in CHS['P']:
        nm = f"N_{tag}_{ch}" + ('' if tag == 'CP' else '_k10'); rn = f"{tag}_{ch}" + ('' if tag == 'CP' else '_k10'); s = summ(R[nm]); r = summ(REFP[rn])
        if not s['ok']: pr(f"  {nm} BRAK DANYCH {s['stop']}"); okn = False; continue
        P = SS[(tag, ch)] * DSELF[('P', TAG2ORB[tag])] / s['kap']; Dl = s['Jk'] - r['Jk']
        g = (s['lock'] and abs(Dl / P - 1) < 0.25) if tag == 'CP' else not s['lock']; okn &= g
        pr(f"  {nm:14s} J_phi-n {s['Jk'] - s['n']:+.4e} dryf {s['dr']:+.1e} {'B' if s['lock'] else '-'} | Delta {Dl:+.3e} P {P:+.3e} Delta/P {Dl / P:+.4f} {'T' if g else 'N'} {s['stop'] or ''}")
pr(f"H899n (9): {'TAK' if okn else 'NIE'}")
pr("=== linie: kolowa n = 1 (k 1) -> elipsa n = 2 (E0, kappa -> 0); S i 895 ref ===")
for lab, pick in (('S (SRET 1)', 0), ('895 ref', 1)):
    LN = {}
    for sp, (ct, et) in (('H', ('C', 'W2')), ('P', ('CP', 'P2'))):
        for ch in CHS[sp]:
            c1 = RES[f"S_{ct}_{ch}"][pick]; rs = [RES[f"S_{et}_{ch}_{kt}"][pick] for kt in KS]
            if not c1.get('ok') or any(not r.get('ok') for r in rs): continue
            x = np.array([0.5, 1, 2]); be, E0 = np.polyfit(x, [r['Ek'] for r in rs], 1); e = E0 - c1['Ek']; m = e * HA_MHZ; ref = REF[sp]; LN[(sp, ch)] = m
            pr(f"  {lab:11s} {sp} {ch:3s}: {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV, wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV"
               f"  (blokady c {'B' if c1['lock'] else '-'}, e2 {''.join('B' if r['lock'] else '-' for r in rs)})")
    if ('H', 'F0') in LN: pr(f"  {lab}: wodor F=1 - F=0 {LN[('H', 'F1')] - LN[('H', 'F0')]:+.1f} MHz (pomiar -1242,85)")
    if ('P', 'pPs') in LN: pr(f"  {lab}: Ps o-Ps - p-Ps {LN[('P', 'oPs')] - LN[('P', 'pPs')]:+.1f} MHz")
