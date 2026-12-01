# Audit 900: orbit-averaged self-reaction return (SAVG) -- verdicts H900p, l, e, s, a, d, c + report -> out/ana900.txt.
# Written after prereg900.txt and the launch, before any result.  References: 895 B / K x1 (../section-895/runs/runs895.tar.xz), 899 S / K0
# (../section-899/runs/runs899.tar.xz); S coefficients from ../section-895/out/ana895_posthoc.txt.  Definitions as ana899.py.
import os, glob, math, re, tarfile, tempfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
def load(p):
    hdr = {}; rows = []; cols = None; stop = None; s9 = []
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()
        elif ln.startswith('# 900 ') and not ln.startswith('# 900 SAVG'): s9.append([float(x) for x in ln.split()[2:]])
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop, np.array(s9)
def Rref(mu, M, C, J, L):
    al = 1 / C; N = J - L + math.sqrt(L * L - al * al); a = J * J / mu
    return mu * C * C * ((1 + al * al / (N * N)) ** -0.5 - 1) + mu / (2 * J * J) - 1 / (8 * M * C * C * a * a)
def summ(p):
    h, c, stop, _ = load(p); n = len(c['t'])
    if n < 10: return dict(ok=False, stop=stop, ncyc=n)
    M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Jt = c['J_tot'][k0:].mean(); Ek = c['EJ'][k0:].mean(); Lk = c['L'][k0:].mean()
    dr = Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean()
    return dict(ok=True, stop=stop, sp='H' if h['M1'] > 2 else 'P', mu=mu, M=M, C=h['C'], n=round(h['N0']), e=h['E0'], kap=h['KAPPA'], Jt=Jt, Jk=Jp[k0:].mean(), Lk=Lk,
                L0=h['N0'] * math.sqrt(1 - h['E0'] ** 2), Ek=Ek, D=Ek + mu / (2 * Jt * Jt), Rr=Rref(mu, M, h['C'], Jt, Lk), dr=dr, lock=abs(dr) < 1e-6, tend=c['t'][-1])
def slopes(p):
    h, c, stop, _ = load(p); s = c['k'] >= 2
    if s.sum() < 3: return float('nan'), float('nan')
    return np.polyfit(c['t'][s], c['EJ'][s], 1)[0], np.polyfit(c['t'][s], c['L'][s], 1)[0]
def bal(p):   # last 20 % of cycles of the "# 900" lines: (sum IP + IPr) / sum IP, (sum IN + INr) / sum IN
    _, _, _, s9 = load(p)
    if len(s9) < 10: return float('nan'), float('nan')
    q = s9[int(0.8 * len(s9)):]; return (q[:, 3] + q[:, 4]).sum() / q[:, 3].sum(), (q[:, 5] + q[:, 6]).sum() / q[:, 5].sum()
R = {os.path.basename(p)[:-4]: p for p in glob.glob(os.path.join(O, '*.txt'))}
tmp = tempfile.mkdtemp()
def untar(path):
    out = {}
    with tarfile.open(path) as tf:
        for m in tf.getmembers():
            if m.name.endswith('.txt'): sub = os.path.join(tmp, os.path.basename(os.path.dirname(os.path.dirname(os.path.abspath(path))))); tf.extract(m, sub); out[os.path.basename(m.name)[:-4]] = os.path.join(sub, m.name)
    return out
REFP = untar(os.path.join(D, '..', 'section-895', 'runs', 'runs895.tar.xz')); R899 = untar(os.path.join(D, '..', 'section-899', 'runs', 'runs899.tar.xz'))
SS = {}
for ln in open(os.path.join(D, '..', 'section-895', 'out', 'ana895_posthoc.txt')):
    m = re.match(r'\s+([HP]) (\S+)\s+(\S+)\s+\((\w+),', ln)
    if m: SS[(m.group(2), m.group(3))] = np.mean([float(x) for x in re.findall(r'S ([-+0-9.e]+)', ln)])
ORB = {'c': ('C', 'CP'), 'e6': ('W1', 'P1'), 'e2': ('W2', 'P2')}; TAG2ORB = {v: o for o, t in ORB.items() for v in t}
CHS = {'H': ('Z', 'F0', 'F1'), 'P': ('Z', 'pPs', 'oPs')}; KS = ('k05', 'k10', 'k20')
pr("=== K (kappa 0, Z, TEND 2e4): KA SAVG 1, KV zwrot 899 (wzdluz v), KN LL 0; dE/dt [Ha/j.a.], dL/dt [1/j.a.] ===")
okl = oke = True; DSELF = {}
for sp in ('H', 'P'):
    for o in ('c', 'e6', 'e2'):
        (ea, la), (ev, lv), (en, ln_) = slopes(R[f'KA_{sp}_Z_{o}']), slopes(R[f'KV_{sp}_Z_{o}']), slopes(R[f'KN_{sp}_Z_{o}'])
        e0 = slopes(R899[f'K0_{sp}_Z_{o}'])[0]; x1 = slopes(REFP[f'K_{sp}_Z_{o}_x1'])[0]; ds = e0 - x1; DSELF[(sp, o)] = ds
        ge = abs(ea - en) < 0.02 * abs(ds); oke &= ge
        if o != 'c': gl = abs(la - ln_) < 0.05 * abs(lv - ln_); okl &= gl
        else: gl = None
        L0 = (1 if o != 'e2' else 2) * math.sqrt(1 - {'c': 0, 'e6': 0.36, 'e2': 0.75}[o])
        tl = L0 / abs(lv - ln_) if lv != ln_ else float('inf'); ta = L0 / abs(la - ln_) if la != ln_ else float('inf')
        pr(f"  {sp} {o:2s}: dE/dt KA {ea:+.4e} KV {ev:+.4e} KN {en:+.4e} | samoreakcja (899 K0 - 895 x1) {ds:+.4e} (KA - KN) / samoreakcja {(ea - en) / ds:+.2e} {'T' if ge else 'N'}")
        pr(f"         dL/dt KA {la:+.4e} KV {lv:+.4e} KN {ln_:+.4e} | (KA - KN) / (KV - KN) {(la - ln_) / (lv - ln_) if lv != ln_ else float('nan'):+.3e} {'' if gl is None else ('T' if gl else 'N')}"
           f" | L0 / |dL/dt - KN|: KV {tl:.3e} KA {ta:.3e} j.a.")
pr(f"H900l (4): {'TAK' if okl else 'NIE'}"); pr(f"H900e (6): {'TAK' if oke else 'NIE'}")
pr("=== H900p: bilans mocy i momentu sily w ostatnich 20 % obiegow (S i KA) ===")
okp = True; worst = (0, 0, '')
for nm in sorted(n for n in R if n.startswith('S_') or n.startswith('KA_')):
    bp, bn = bal(R[nm]); g = abs(bp) < 0.01 and abs(bn) < 0.01; okp &= g
    if not (abs(bp) <= worst[0] and abs(bn) <= worst[1]): worst = (max(worst[0], abs(bp)), max(worst[1], abs(bn)), nm)
    pr(f"  {nm:14s} moc netto / LL {bp:+.2e}  moment netto / LL {bn:+.2e} {'T' if g else 'N'}")
pr(f"H900p (48): {'TAK' if okp else 'NIE'}  (max |moc| {worst[0]:.2e}, max |moment| {worst[1]:.2e})")
def runs(arm, tag, ch):
    if tag in ('C', 'CP'): return [(f"{arm}_{tag}_{ch}", f"{tag}_{ch}", 1.0)]
    return [(f"{arm}_{tag}_{ch}_{kt}", f"{tag}_{ch}_{kt}", {'k05': 0.5, 'k10': 1.0, 'k20': 2.0}[kt]) for kt in KS]
pr("=== S (LL 1, SRET 1, SAVG 1) wobec 895 ref (LL 0) i 899 S (zwrot wzdluz v): blokady, Delta, P, Delta / P, L ===")
oka = okc = oks = okd = True; RES = {}
for sp, tags in (('H', ('C', 'W1', 'W2')), ('P', ('CP', 'P1', 'P2'))):
    for tag in tags:
        o = TAG2ORB[tag]
        for ch in CHS[sp]:
            npair = 0; good = True
            for nm, rn, k in runs('S', tag, ch):
                s = summ(R[nm]); r = summ(REFP[rn]); v = summ(R899[nm]); RES[nm] = (s, r, v)
                if not s['ok']: pr(f"  {nm:14s} BRAK DANYCH {s['stop']}"); okc = False; good = False; continue
                P = SS[(tag, ch)] * DSELF[(sp, o)] / s['kap']; Dl = s['Jk'] - r['Jk']; Dv = v['Jk'] - r['Jk']; okc &= s['lock'] == r['lock']
                if s['lock'] and r['lock']: npair += 1; g = abs(Dl / P) < 0.02; good &= g
                else: g = None
                ls, lr, lv = s['Lk'] / s['L0'], r['Lk'] / r['L0'], v['Lk'] / v['L0']; gs = gd = None
                if tag in ('W1', 'P1'):
                    gs = abs(ls - lr) < 0.1 * abs(lv - lr); oks &= gs
                    if s['lock'] and r['lock'] and v['lock']: gd = abs(Dl) < 0.2 * abs(Dv); okd &= gd
                f = lambda x: '' if x is None else ('T' if x else 'N')
                pr(f"  {nm:14s} J_phi-n {s['Jk'] - s['n']:+.4e} dryf {s['dr']:+.1e} {'B' if s['lock'] else '-'} | ref {r['Jk'] - r['n']:+.4e} {'B' if r['lock'] else '-'} | Delta {Dl:+.3e}"
                   f" (899 {Dv:+.3e}) {f(gd)} P {P:+.3e} Delta/P {Dl / P:+.5f} {f(g)} | L_k/L0 {ls:.5f} (895 {lr:.5f}, 899 {lv:.5f}) {f(gs)}"
                   f" | (mu/n^3) Delta {s['mu'] / s['n'] ** 3 * Dl * HA_EV * 1e6:+.3f} ueV | E_k {s['Ek']:.11f} D/R_ref {s['D'] / s['Rr']:.4f} {s['stop'] or ''}")
            gg = good and npair > 0; oka &= gg; pr(f"    -> {sp} {tag} {ch}: par {npair}, {'T' if gg else 'N'}")
pr(f"H900s (18): {'TAK' if oks else 'NIE'}"); pr(f"H900a (GLOWNA A, 18): {'TAK' if oka else 'NIE'}"); pr(f"H900d: {'TAK' if okd else 'NIE'}"); pr(f"H900c (42): {'TAK' if okc else 'NIE'}")
pr("=== linie: kolowa n = 1 (k 1) -> elipsa n = 2 (E0, kappa -> 0); 900, 895 ref, 899 ===")
for lab, pick in (('900 SAVG', 0), ('895 ref', 1), ('899 SRET', 2)):
    LN = {}
    for sp, (ct, et) in (('H', ('C', 'W2')), ('P', ('CP', 'P2'))):
        for ch in CHS[sp]:
            c1 = RES[f"S_{ct}_{ch}"][pick]; rs = [RES[f"S_{et}_{ch}_{kt}"][pick] for kt in KS]
            if not c1.get('ok') or any(not r.get('ok') for r in rs): continue
            x = np.array([0.5, 1, 2]); be, E0 = np.polyfit(x, [r['Ek'] for r in rs], 1); e = E0 - c1['Ek']; m = e * HA_MHZ; ref = REF[sp]; LN[(sp, ch)] = m
            pr(f"  {lab:9s} {sp} {ch:3s}: {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV, wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV"
               f"  (blokady c {'B' if c1['lock'] else '-'}, e2 {''.join('B' if r['lock'] else '-' for r in rs)})")
    if ('H', 'F0') in LN: pr(f"  {lab}: wodor F=1 - F=0 {LN[('H', 'F1')] - LN[('H', 'F0')]:+.1f} MHz (pomiar -1242,85)")
    if ('P', 'pPs') in LN: pr(f"  {lab}: Ps o-Ps - p-Ps {LN[('P', 'oPs')] - LN[('P', 'pPs')]:+.1f} MHz")
