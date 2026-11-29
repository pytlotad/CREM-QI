# Audit 882: energy-balanced guidance (GBAL) + beat-power drag -- verdicts H882c, k, a, j, t, d, e + report -> out/ana882.txt.
# Written after prereg882.txt and the launch, before any result.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
PQM = {'H': 5.6797e-9, 'Ps': 1.4215e-9}; AE1 = {'H': 1.5154e-8, 'Ps': 7.581e-9}
E880 = {('H', 'F0'): -0.4997148761, ('H', 'F1'): -0.4997147951, ('Ps', 'p-Ps'): -0.2500006773, ('Ps', 'o-Ps'): -0.2499906729}   # 880 O n = 1 E_k
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'Ps': 1233607216.4}   # Parthey 2011, Fee 1993 (1S-2S)
def load(p):
    hdr = {}; ex = {}; rows = []; stop = False
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# 882'): t = ln.split()[2:]; ex = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    return hdr, ex, np.array(rows), stop
def summ(p):
    name = os.path.basename(p)[:-4]; h, ex, q, stop = load(p); sp = 'H' if h['M1'] > 2 else 'Ps'
    ch = {(-0.5, 0.5): 'F0', (0.5, 0.5): 'F1'}[(h['MS1'], h['MS2'])]
    if sp == 'Ps': ch = {'F0': 'p-Ps', 'F1': 'o-Ps'}[ch]
    mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); E1, E2 = -mu / 2, -mu / 8
    P, TD, NJv, gb, rr = ex['PFIX'], ex['TDRAG'], ex['NJ'], int(ex['GBAL']), int(ex['RR']); f = P / PQM[sp]
    t = q[:, 1]; Jp = q[:, 2] - (h['MS1'] * q[:, 7] + h['MS2'] * q[:, 8]) / (2 * math.pi); E = q[:, 6]; n = len(q)
    p2 = np.clip((E - E1) / (E2 - E1), 0, 1); JE = np.sqrt(mu / (-2 * E))
    k0 = int(0.8 * n); Jk = Jp[k0:].mean(); dr = Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean()
    if stop or Jk < 0.9: cls = 'SPADEK'
    elif abs(Jk - 2) < 0.005 and abs(dr) < 0.002: cls = 'TRZYMA2'
    elif abs(Jk - 1) < 0.005 and abs(dr) < 0.002: cls = 'PRZEJSCIE'
    else: cls = 'W TOKU'
    w = t >= TD
    dl = {1.865010: 0.05, 1.970659: 0.01}.get(round(NJv, 6)) if rr == 4 else None
    th = th_p = float('nan')
    if dl:
        th_p = math.log((1 - dl) / dl) / (4 * f * AE1[sp]); i = np.where(w & (p2 <= 0.5))[0]; th = t[i[0]] - TD if len(i) else float('nan')
    Ef = q[:, 15] if gb else np.zeros(n); Efmin = Ef[w].min() if gb and w.any() else float('nan'); Efk = Ef[-1] if gb else float('nan')
    iw = np.where(w)[0]; dE = E[-1] - E[iw[0]] if len(iw) else float('nan')
    R = dE / (-P * (t[-1] - t[iw[0]])) if rr == 3 and len(iw) else float('nan')
    pre = (t < TD) & (t > 0.8 * TD); E2b = E[pre].mean() if pre.any() else float('nan'); Ek = E[k0:].mean()
    return dict(name=name, sp=sp, ch=ch, f=f, P=P, TD=TD, rr=rr, gb=gb, dl=dl, Jk=Jk, JEk=JE[k0:].mean(), dr=dr, cls=cls, th=th, th_p=th_p,
                Efmin=Efmin, Efk=Efk, dE=dE, R=R, Wg=q[w, 13].sum(), Wr=q[w, 14].sum(), rat=q[k0:, 4].mean() / q[0, 4],
                rmin=q[w, 9].min() if w.any() else float('nan'), stop=stop, tend=t[-1], E2b=E2b, Ek=Ek, q=q, t=t, p2=p2, mu=mu)
R = {os.path.basename(p)[:-4]: summ(p) for p in sorted(glob.glob(os.path.join(O, '*.txt'))) if not os.path.basename(p).startswith('C')}
pr("=== wszystkie biegi 882 ===")
for r in sorted(R.values(), key=lambda r: (r['name'][0], r['sp'], r['ch'], r['f'])):
    pr(f"  {r['name']:16s} {r['ch']:5s} f {r['f']:6.0f} RR {r['rr']} GBAL {r['gb']} delta {r['dl'] or 0:.2f}  J_k {r['Jk']:.6f} J_E,k {r['JEk']:.6f} dryf {r['dr']:+.1e} {r['cls']:9s}"
       f" t_half {r['th']:8.0f} / {r['th_p']:8.0f}  E_f min {r['Efmin']:+.3e} kon {r['Efk']:+.3e}  dE {r['dE']:+.4e}  R {r['R']:.4f}  Wg {r['Wg']:+.4e} Wrr {r['Wr']:+.4e}"
       f"  L_k/L0 {r['rat']:.3f} rmin {r['rmin']:.4f} t_k {r['tend']:.0f}{'  STOP' if r['stop'] else ''}")
cid = [l.strip() for l in open(os.path.join(D, 'out', 'runs882.log')) if l[:2] in ('C1', 'C2', 'C3')]
okc = len(cid) == 3 and all('IDENT' in l for l in cid); pr(f"H882c (kontrola bajtowa GBAL=0: {cid}): {'TAK' if okc else 'NIE'}")
k = R['K']; m = k['t'] >= k['TD']; pa = 1 / (1 + (0.05 / 0.95) * np.exp(4 * k['f'] * AE1['H'] * (k['t'][m] - k['TD']))); dk = np.abs(k['p2'][m] - pa).max()
pr(f"H882k (kappa 0: max |p_2 - logistyka| = {dk:.2e} < 0,01): {'TAK' if dk < 0.01 else 'NIE'}")
CHS = ('F0', 'F1', 'p-Ps', 'o-Ps'); sel = lambda pre: [r for r in R.values() if r['name'].startswith(pre)]
by = lambda pre, ch, f: [r for r in sel(pre) if r['ch'] == ch and round(r['f']) == f][0]
oka = True
for ch in CHS:
    for f in (1, 10):
        r = by('A_', ch, f); g = r['R'] >= 0.99; oka &= g
        pr(f"  A {ch:5s} f {f:3d}: R {r['R']:.4f} J_k {r['Jk']:.6f} J_E,k {r['JEk']:.6f} E_f min {r['Efmin']:+.2e} {r['cls']} {'T' if g else 'N'}")
    r = by('A_', ch, 100); pr(f"  A {ch:5s} f 100: R {r['R']:.4f} J_k {r['Jk']:.6f} J_E,k {r['JEk']:.6f} {r['cls']} (raport)")
pr(f"H882a (A: R >= 0,99, 8/8): {'TAK' if oka else 'NIE'}")
FJ = {'H': (1000, 3000, 10000), 'Ps': (2000, 6000, 20000)}; spof = lambda ch: 'H' if ch in ('F0', 'F1') else 'Ps'
okj = True
for ch in CHS:
    for f in FJ[spof(ch)][1:]:
        r = by('J_', ch, f); g = r['cls'] == 'PRZEJSCIE'; okj &= g
        pr(f"  J {ch:5s} f {f:6d}: {r['cls']} J_k {r['Jk']:.6f} dryf {r['dr']:+.1e} J_E,k {r['JEk']:.6f} {'T' if g else 'N'}")
pr(f"H882j (GLOWNA; PRZEJSCIE 8/8): {'TAK' if okj else 'NIE'}")
okt = True; st = [r for r in sel('J_') + sel('D_') if r['th'] < 1.5e5]
for r in sorted(st, key=lambda r: r['name']):
    x = r['th'] / r['th_p']; g = 0.7 <= x <= 1.43; okt &= g; pr(f"  {r['name']:16s}: t_half {r['th']:.0f} / {r['th_p']:.0f} = {x:.3f} {'T' if g else 'N'}")
okt &= len(st) == 16; pr(f"H882t (t_half / logistyka w [0,7; 1,43], {len(st)}/16): {'TAK' if okt else 'NIE'}")
okd = True
for ch in CHS:
    f = FJ[spof(ch)][1]; a, b = by('D_', ch, f), by('J_', ch, f); x = a['th'] / b['th']; g = 1.25 <= x <= 1.87; okd &= g
    pr(f"  {ch:5s} f {f}: t_half(0,01) / t_half(0,05) = {x:.3f} (logistyka 1,561) {'T' if g else 'N'}")
pr(f"H882d (4/4): {'TAK' if okd else 'NIE'}")
oke = True
for r in sorted(sel('J_') + sel('D_'), key=lambda r: r['name']):
    g = r['Efmin'] >= -1e-3 * abs(r['dE']); oke &= g; pr(f"  {r['name']:16s}: E_f min {r['Efmin']:+.3e}  |dE| {abs(r['dE']):.4e}  E_f kon {r['Efk']:+.3e} {'T' if g else 'N'}")
pr(f"H882e (E_f min >= -1e-3 |dE|): {'TAK' if oke else 'NIE'}")
pr("=== RAPORT: biegi PRZEJSCIE -- energia n = 1 wobec 880 i energia emitowana ===")
for r in sorted(sel('J_') + sel('D_'), key=lambda r: r['name']):
    if r['cls'] != 'PRZEJSCIE': continue
    d1 = (r['Ek'] - E880[(r['sp'], r['ch'])]) * HA_EV * 1e6; em = (r['E2b'] - r['Ek']) * HA_MHZ; nm = 299792458 / (em * 1e6) * 1e9
    pr(f"  {r['name']:16s}: E_1,k {r['Ek']:.10f} wobec 880 {d1:+.2f} ueV; emitowane {em:,.1f} MHz = {nm:.4f} nm = {em / HA_MHZ * HA_EV:.6f} eV;"
       f" wobec 1S-2S {(em - REF[r['sp']]) / REF[r['sp']]:+.3e} = {(em - REF[r['sp']]) / HA_MHZ * HA_EV * 1e6:+.1f} ueV")
