# Audit 885: n = 1 lock shift at an empty field account and the cycle-mean fix -- verdicts H885c, s, z, e, p, d, r + report -> out/ana885.txt.
# Written after prereg885.txt and the launch, before any result.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
PQM = {'H': 5.6797e-9, 'Ps': 1.4215e-9}; AE1 = {'H': 1.5154e-8, 'Ps': 7.581e-9}
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'Ps': 1233607216.4}   # Parthey 2011, Fee 1993
J884 = {'F0': 0.999740, 'F1': 0.999740, 'p-Ps': 0.999667, 'o-Ps': 0.999667}   # 884 R1 lock, mean over f
CHS = ('F0', 'F1', 'p-Ps', 'o-Ps')
def load(p):
    hdr = {}; ex = {}; rows = []; stop = False; cols = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# 882'): t = ln.split()[2:]; ex = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return hdr, ex, {c: q[:, i] for i, c in enumerate(cols)}, stop
def summ(p):
    name = os.path.basename(p)[:-4]; h, ex, c, stop = load(p); sp = 'H' if h['M1'] > 2 else 'Ps'
    ch = {(-0.5, 0.5): 'F0', (0.5, 0.5): 'F1'}[(h['MS1'], h['MS2'])]; ch = {'F0': 'p-Ps', 'F1': 'o-Ps'}[ch] if sp == 'Ps' else ch
    mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); E1, E2 = -mu / 2, -mu / 8; t = c['t']; n = len(t); k0 = int(0.8 * n)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); E = c['E']
    Jk = Jp[k0:].mean(); dr = Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean(); TD = ex.get('TDRAG', 20000.0)
    bad = np.where(np.abs(Jp - Jk) >= 1e-5)[0]; tset = (t[bad[-1] + 1] - TD) if len(bad) and bad[-1] + 1 < n else (0.0 if not len(bad) else float('nan'))
    r = dict(name=name, sp=sp, ch=ch, gam=h['GAM'], Jk=Jk, dr=dr, stop=stop, tset=tset, tend=t[-1])
    if 'Ef' in c: w = t >= TD; r.update(Efk=c['Ef'][-1], Efmin=c['Ef'][w].min(), Efmax=c['Ef'][w].max())
    if 'Ebar' in c: r.update(Ebk=c['Ebar'][-1], Ebmin=c['Ebar'][t >= TD + 200].min())
    if name[0] in 'DR':
        f = ex['PFIX'] / PQM[sp]
        if stop or Jk < 0.9: cls = 'SPADEK'
        elif abs(Jk - 1) < 0.005 and abs(dr) < 0.002: cls = 'PRZEJSCIE'
        else: cls = 'W TOKU'
        i0 = np.where(t >= TD)[0][0]; dE = E[-1] - E[i0]; Wg, Wr = c['Wg'][i0 + 1:].sum(), c['Wrr'][i0 + 1:].sum(); Lw = c['Lret'][-1] - c['Lret'][i0]
        ph = -Wr + Lw; p2 = np.clip((E - E1) / (E2 - E1), 0, 1); ii = np.where((t >= TD) & (p2 <= 0.5))[0]
        pre = (t < TD) & (t > 0.8 * TD)
        r.update(f=f, cls=cls, dE=dE, phi=ph / abs(dE), Lw=Lw, bal=abs(dE - (Wg + Wr)) / abs(dE), th=(t[ii[0]] - TD) if len(ii) else float('nan'),
                 thp=math.log(19) / (4 * f * AE1[sp]), E2b=E[pre].mean(), Ek=E[k0:].mean())
    return r
R = {os.path.basename(p)[:-4]: summ(p) for p in sorted(glob.glob(os.path.join(O, '*.txt'))) if not os.path.basename(p).startswith('C')}
cid = [l.strip() for l in open(os.path.join(D, 'out', 'runs885.log')) if l[:2] in ('C1', 'C2', 'C3')]
okc = len(cid) == 3 and all('IDENT' in l for l in cid); pr(f"H885c (kontrola bajtowa: {cid}): {'TAK' if okc else 'NIE'}")
g = lambda k, ch: R[f"{k}_{'H' if ch in ('F0', 'F1') else 'P'}_{ch.replace('-', '')}"]
pr("=== S, G (statyczna blokada n = 1, bez oporu) ===")
for ch in CHS:
    J0 = g('S0', ch)['Jk']
    for k in ('S0', 'S1', 'S2', 'S3', 'S4', 'G', 'G2'):
        r = g(k, ch) if k[0] == 'S' else R[f"G_{'H' if ch in ('F0', 'F1') else 'P'}_{ch.replace('-', '')}_{'g05' if k == 'G' else 'g20'}"]
        ef = f"  E_f kon {r['Efk']:+.3e} min {r['Efmin']:+.2e} max {r['Efmax']:+.2e}" if 'Efk' in r else ''
        eb = f"  E_bar kon {r['Ebk']:+.3e} min {r['Ebmin']:+.2e}" if 'Ebk' in r else ''
        pr(f"  {r['name']:12s} {ch:5s} Gamma {r['gam']:.0e}  J_k {r['Jk']:.7f} dryf {r['dr']:+.1e}  d {r['Jk'] - J0:+.3e}  ustalenie {r['tset']:.0f}{ef}{eb}{'  STOP' if r['stop'] else ''}")
oks = okz = oke = okp = True
for ch in CHS:
    J0 = g('S0', ch)['Jk']; d1, d2, d3, d4 = (g(k, ch)['Jk'] - J0 for k in ('S1', 'S2', 'S3', 'S4'))
    a = abs(g('S1', ch)['Jk'] - J884[ch]) < 3e-5 and d1 < -2e-4; b = abs(d2) < 3e-6; e = abs(d3 - d1) < 3e-5; p = abs(d4) < 0.1 * abs(d1)
    oks &= a; okz &= b; oke &= e; okp &= p
    pr(f"  {ch:5s}: J_S1 {g('S1', ch)['Jk']:.7f} vs 884 {J884[ch]:.6f}  d1 {d1:+.3e} {'T' if a else 'N'} | d2 {d2:+.2e} {'T' if b else 'N'} | d3 - d1 {d3 - d1:+.2e} {'T' if e else 'N'}"
       f" | d4 {d4:+.2e} = {d4 / d1 if d1 else float('nan'):+.3f} d1 {'T' if p else 'N'}")
pr(f"H885s (GLOWNA H; 4/4): {'TAK' if oks else 'NIE'}"); pr(f"H885z (4/4): {'TAK' if okz else 'NIE'}"); pr(f"H885e (4/4): {'TAK' if oke else 'NIE'}")
pr(f"H885p (GLOWNA P; 4/4): {'TAK' if okp else 'NIE'}")
pr("=== D (przejscie z GCYC), R (884 R2 dluzej) ===")
okd = okr = True
for r in sorted([x for x in R.values() if x['name'][0] in 'DR'], key=lambda x: (x['name'][0], CHS.index(x['ch']), x['f'])):
    J0 = g('S0', r['ch'])['Jk']; d1 = g('S1', r['ch'])['Jk'] - J0
    if r['name'][0] == 'D': gg = r['cls'] == 'PRZEJSCIE' and 1 - r['phi'] < 1e-3 and abs(r['Jk'] - J0) < 0.1 * abs(d1); okd &= gg
    else: gg = r['cls'] == 'PRZEJSCIE' and 1 - r['phi'] < 1e-3; okr &= gg
    pr(f"  {r['name']:15s} {r['ch']:5s} f {r['f']:5.0f} {r['cls']:9s} J_k {r['Jk']:.7f} (S0 {J0:.7f}, d {r['Jk'] - J0:+.2e}) dryf {r['dr']:+.1e}  dE {r['dE']:+.5e}"
       f"  E_f kon {r['Efk']:+.2e}  L/|dE| {r['Lw'] / abs(r['dE']):.4f}  1-phi {1 - r['phi']:+.2e}  bilans {r['bal']:.1e}  t_half/log {r['th'] / r['thp']:.4f} {'T' if gg else 'N'}")
pr(f"H885d (D: 8/8): {'TAK' if okd else 'NIE'}"); pr(f"H885r (R: 4/4): {'TAK' if okr else 'NIE'}")
pr("=== RAPORT: linie (D, R; z blokad n = 2 przed oporem i n = 1 na koncu) ===")
L = {}
for r in sorted([x for x in R.values() if x['name'][0] in 'DR'], key=lambda x: (x['name'][0], CHS.index(x['ch']), x['f'])):
    e = (r['E2b'] - r['Ek']) * HA_MHZ; L[(r['name'][0], r['ch'], round(r['f']))] = e
    pr(f"  {r['name']:15s}: {e:,.1f} MHz = {299792458 / (e * 1e6) * 1e9:.4f} nm = {e / HA_MHZ * HA_EV:.6f} eV; wobec 1S-2S {(e - REF[r['sp']]) / REF[r['sp']]:+.3e}"
       f" = {(e - REF[r['sp']]) / HA_MHZ * HA_EV * 1e6:+.1f} ueV{'' if r['cls'] == 'PRZEJSCIE' else '  (' + r['cls'] + ')'}")
for (a, ch, f), e in sorted(L.items()):
    if ch == 'F1': pr(f"  {a} f {f}: F=1 - F=0 {e - L[(a, 'F0', f)]:+.1f} MHz (pomiar -1242,85)")
    if ch == 'o-Ps': pr(f"  {a} f {f}: o-Ps - p-Ps {e - L[(a, 'p-Ps', f)]:+.1f} MHz")
