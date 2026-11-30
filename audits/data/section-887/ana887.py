# Audit 887: field debt repayment (signed return) -- verdicts H887c, m, a, t, z, k + report -> out/ana887.txt.
# Written after prereg887.txt and the launch, before any result.  Reference B = 884 R1 f 3000 / 6000 from ../section-884/runs/runs884.tar.xz.
import os, glob, math, tarfile, tempfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
PQM = {'H': 5.6797e-9, 'Ps': 1.4215e-9}; AE1 = {'H': 1.5154e-8, 'Ps': 7.581e-9}
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'Ps': 1233607216.4}   # Parthey 2011, Fee 1993
JS0 = {'H': 0.9999996, 'Ps': 0.9999984}   # 885 S0
CHS = ('F0', 'F1', 'p-Ps', 'o-Ps'); TD = 30000.0
def load(p):
    hdr = {}; ex = {}; rows = []; stop = False; cols = None; edeb = 0.0
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# 882'): t = ln.split()[2:]; ex = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# 886 EDEB'): edeb = float(ln.split()[3])
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return hdr, ex, {c: q[:, i] for i, c in enumerate(cols)}, stop, edeb
def summ(p, name):
    h, ex, c, stop, edeb = load(p); sp = 'H' if h['M1'] > 2 else 'Ps'
    ch = {(-0.5, 0.5): 'F0', (0.5, 0.5): 'F1'}[(h['MS1'], h['MS2'])]; ch = {'F0': 'p-Ps', 'F1': 'o-Ps'}[ch] if sp == 'Ps' else ch
    mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); E1, E2 = -mu / 2, -mu / 8; t = c['t']; n = len(t); k0 = int(0.8 * n)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); E = c['E']
    Jk = Jp[k0:].mean(); dr = Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean(); f = ex['PFIX'] / PQM[sp]
    if stop or Jk < 0.9: cls = 'SPADEK'
    elif abs(Jk - 1) < 0.005 and abs(dr) < 0.002: cls = 'PRZEJSCIE'
    else: cls = 'W TOKU'
    ic = np.where(Jp < 1.001)[0]; v = float('nan')
    if len(ic): tc = t[ic[0]]; m = (t > tc - 300) & (t < tc + 300); v = -np.polyfit(t[m], Jp[m], 1)[0]
    tr = float('nan')
    if len(ic):
        bad = np.where((t >= tc) & (np.abs(Jp - JS0[sp]) >= 3e-5))[0]
        tr = (t[bad[-1] + 1] - tc) if len(bad) and bad[-1] + 1 < n else (0.0 if not len(bad) else float('nan'))
    i0 = np.where(t >= TD)[0][0]; dE = E[-1] - E[i0]; Wg, Wr = c['Wg'][i0 + 1:].sum(), c['Wrr'][i0 + 1:].sum(); Lw = c['Lret'][-1] - c['Lret'][i0]
    p2 = np.clip((E - E1) / (E2 - E1), 0, 1); ii = np.where((t >= TD) & (p2 <= 0.5))[0]; pre = (t < TD) & (t > 0.8 * TD)
    w = t >= TD
    return dict(name=name, sp=sp, ch=ch, mu=mu, f=f, kap=h.get('KAPPA', float('nan')), edeb=edeb, cls=cls, Jk=Jk, d=Jk - JS0[sp], dr=dr, v=v,
                dE=dE, phi=(-Wr + Lw) / abs(dE), Lw=Lw, bal=abs(dE - (Wg + Wr)) / abs(dE), Efk=c['Ef'][-1], Efmin=c['Ef'][w].min(),
                th=(t[ii[0]] - TD) if len(ii) else float('nan'), thp=math.log(19) / (4 * f * AE1[sp]), E2b=E[pre].mean(), Ek=E[k0:].mean(),
                J2=Jp[pre].mean(), tr=tr, stop=stop, tend=t[-1])
R = {os.path.basename(p)[:-4]: summ(p, os.path.basename(p)[:-4]) for p in sorted(glob.glob(os.path.join(O, '*.txt'))) if not os.path.basename(p).startswith('C')}
tmp = tempfile.mkdtemp(); BN = {'F0': 'R1_H_F0_f3000', 'F1': 'R1_H_F1_f3000', 'p-Ps': 'R1_P_pPs_f6000', 'o-Ps': 'R1_P_oPs_f6000'}
with tarfile.open(os.path.join(D, '..', 'section-884', 'runs', 'runs884.tar.xz')) as tf:
    for b in BN.values(): tf.extract(f'runs/{b}.txt', tmp)
B = {ch: summ(os.path.join(tmp, 'runs', b + '.txt'), 'B(884 ' + b + ')') for ch, b in BN.items()}
cid = [l.strip() for l in open(os.path.join(D, 'out', 'runs887.log')) if l[:2] in ('C1', 'C2', 'C3')]
okc = len(cid) == 3 and all('IDENT' in l for l in cid); pr(f"H887c (kontrola bajtowa: {cid}): {'TAK' if okc else 'NIE'}")
g = lambda arm, ch: R[f"{arm}_{'H' if ch in ('F0', 'F1') else 'P'}_{ch.replace('-', '')}"]
ARMS = ('X0', 'X5', 'X4', 'X3', 'Y3'); GAM = 1e-3
pr("=== wszystkie biegi (B = archiwum 884 R1) ===")
for ch in CHS:
    for r in [B[ch]] + [g(a, ch) for a in ARMS]:
        pr(f"  {r['name']:24s} {ch:5s} EDEB {r['edeb']:.0e} {r['cls']:9s} J_k {r['Jk']:.7f} d {r['d']:+.3e} dryf {r['dr']:+.1e}  v {r['v']:.3e}  t_r {r['tr']:.0f}"
           f"  E_f kon {r['Efk']:+.2e} min {r['Efmin']:+.2e}  1-phi {1 - r['phi']:+.2e}  L/|dE| {r['Lw'] / abs(r['dE']):+.4f}  bilans {r['bal']:.1e}"
           f"  t_half/log {r['th'] / r['thp']:.4f}{'  STOP' if r['stop'] else ''}")
okm = oka = okt = okz = okk = True
pr("=== reguly ===")
for ch in CHS:
    b = B[ch]; x0, x5, x4, x3 = (g(a, ch) for a in ('X0', 'X5', 'X4', 'X3'))
    gm = x3['cls'] == 'PRZEJSCIE' and abs(x3['d']) < 3e-5 and abs(1 - x3['phi']) < 1e-5
    ga = x4['cls'] == 'PRZEJSCIE' and abs(x4['d']) < 3e-5 and abs(1 - x4['phi']) < 1e-5
    tp = x5['mu'] * abs(b['d']) / (2 * GAM * x5['edeb']); rt = x5['tr'] / tp
    gt = x5['cls'] == 'PRZEJSCIE' and abs(x5['d']) < 3e-5 and 0.5 <= rt <= 2
    gz = abs(x0['d'] - b['d']) < 3e-5
    okm &= gm; oka &= ga; okt &= gt; okz &= gz
    pr(f"  {ch:5s}: X3 d {x3['d']:+.2e} 1-phi {1 - x3['phi']:+.2e} {'T' if gm else 'N'} | X4 d {x4['d']:+.2e} 1-phi {1 - x4['phi']:+.2e} {'T' if ga else 'N'}"
       f" | X5 d {x5['d']:+.2e} t_r {x5['tr']:.0f} / przewid. {tp:.0f} = {rt:.3f} {'T' if gt else 'N'} | X0 d - d_B {x0['d'] - b['d']:+.2e} {'T' if gz else 'N'}")
    for a in ARMS:
        r = g(a, ch); gk = r['bal'] < 1e-6 and r['Efmin'] >= -r['edeb'] * (1 + 1e-3) - 1e-9; okk &= gk
        if not gk: pr(f"    H887k N: {r['name']} bilans {r['bal']:.1e} min E_f {r['Efmin']:+.3e}")
pr(f"H887m (GLOWNA M, 4/4): {'TAK' if okm else 'NIE'}"); pr(f"H887a (4/4): {'TAK' if oka else 'NIE'}"); pr(f"H887t (4/4): {'TAK' if okt else 'NIE'}")
pr(f"H887z (4/4): {'TAK' if okz else 'NIE'}"); pr(f"H887k (20/20): {'TAK' if okk else 'NIE'}")
pr("=== RAPORT: linie z poziomow i z fotonu ===")
L = {}
for a in ('B',) + ARMS:
    for ch in CHS:
        r = B[ch] if a == 'B' else g(a, ch); e = (r['E2b'] - r['Ek']) * HA_MHZ; ef = e * r['phi']; L[(a, ch)] = (e, ef); ref = REF[r['sp']]
        pr(f"  {a:3s} {ch:5s}: poziomy {e:,.1f} MHz = {299792458 / (e * 1e6) * 1e9:.4f} nm = {e / HA_MHZ * HA_EV:.6f} eV, {(e - ref) / ref:+.3e} = {(e - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV"
           f" | foton {ef:,.1f} MHz = {299792458 / (ef * 1e6) * 1e9:.4f} nm = {ef / HA_MHZ * HA_EV:.6f} eV, {(ef - ref) / ref:+.3e} = {(ef - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV"
           f"{'' if r['cls'] == 'PRZEJSCIE' else '  (' + r['cls'] + ')'}")
    pr(f"  {a:3s}: F=1 - F=0 poziomy {L[(a, 'F1')][0] - L[(a, 'F0')][0]:+.1f} / foton {L[(a, 'F1')][1] - L[(a, 'F0')][1]:+.1f} MHz (pomiar -1242,85);"
       f" o-Ps - p-Ps {L[(a, 'o-Ps')][0] - L[(a, 'p-Ps')][0]:+.1f} / {L[(a, 'o-Ps')][1] - L[(a, 'p-Ps')][1]:+.1f} MHz")
