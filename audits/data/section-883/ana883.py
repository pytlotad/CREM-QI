# Audit 883: drag power from the field ring beat -- verdicts H883c, z, j, s, n, u + report -> out/ana883.txt.
# Written after prereg883.txt and the launch, before any result.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
PQM = {'H': 5.6797e-9, 'Ps': 1.4215e-9}; AE1 = {'H': 1.5154e-8, 'Ps': 7.581e-9}; NJ = 1.865010
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'Ps': 1233607216.4}   # Parthey 2011, Fee 1993
U882 = {'F0': {1000: 1.1769e-2 / 0.35601, 3000: 6.5256e-3 / 0.35594, 10000: 2.3789e-3 / 0.35570},   # 882 E_f(end) / |dE|
        'F1': {1000: 1.1769e-2 / 0.35601, 3000: 6.5240e-3 / 0.35594, 10000: 2.3732e-3 / 0.35570},
        'p-Ps': {2000: 8.0850e-3 / 0.17811, 6000: 4.6215e-3 / 0.17809, 20000: 2.1703e-3 / 0.17800},
        'o-Ps': {2000: 8.0569e-3 / 0.17810, 6000: 4.4397e-3 / 0.17808, 20000: 1.5520e-3 / 0.17799}}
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
    P, TD, rr, jump = ex['PFIX'], ex['TDRAG'], int(ex['RR']), ex['TJ'] >= 0; f = P / PQM[sp]
    t = q[:, 1]; Jp = q[:, 2] - (h['MS1'] * q[:, 7] + h['MS2'] * q[:, 8]) / (2 * math.pi); E = q[:, 6]; n = len(q); JE = np.sqrt(mu / (-2 * E))
    k0 = int(0.8 * n); Jk = Jp[k0:].mean(); dr = Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean()
    if stop or Jk < 0.9: cls = 'SPADEK'
    elif abs(Jk - 2) < 0.005 and abs(dr) < 0.002: cls = 'TRZYMA2'
    elif abs(Jk - 1) < 0.005 and abs(dr) < 0.002: cls = 'PRZEJSCIE'
    elif jump and abs(Jk - NJ) < 0.02 and abs(dr) < 0.002: cls = 'STOI'
    else: cls = 'W TOKU'
    w = t >= TD; iw = np.where(w)[0]; pre = (t < TD) & (t > 0.8 * TD)
    a1p = a2p = a1k = a2k = Ph1 = Ph2 = float('nan')
    if rr == 5:
        a1, a2 = q[:, 16], q[:, 17]; a1p, a2p = a1[pre].mean(), a2[pre].mean(); a1k, a2k = a1[-1], a2[-1]
        tm = 0.5 * (TD + t[-1]); h1, h2 = w & (t < tm), t >= tm; Ph1, Ph2 = (4 * a1 * a2)[h1].mean(), (4 * a1 * a2)[h2].mean()
    dE = E[-1] - E[iw[0]]; Ef = q[:, 15]; u = Ef[-1] / abs(dE)
    p2 = np.clip((E - E1) / (E2 - E1), 0, 1); i = np.where(w & (p2 <= 0.5))[0]; th = t[i[0]] - TD if len(i) else float('nan')
    thp = math.log(19) / (4 * f * AE1[sp]) if jump else float('nan')
    E2b = E[pre].mean(); Ek = E[k0:].mean()
    return dict(name=name, sp=sp, ch=ch, f=f, rr=rr, jump=jump, Jk=Jk, JEk=JE[k0:].mean(), dr=dr, cls=cls, a1p=a1p, a2p=a2p, a1k=a1k, a2k=a2k,
                Ph1=Ph1, Ph2=Ph2, Efk=Ef[-1], Efmin=Ef[w].min(), dE=dE, u=u, th=th, thp=thp, Wr=q[w, 14].sum(), E2b=E2b, Ek=Ek, tend=t[-1], stop=stop,
                rat=q[k0:, 4].mean() / q[0, 4])
R = {os.path.basename(p)[:-4]: summ(p) for p in sorted(glob.glob(os.path.join(O, '*.txt'))) if not os.path.basename(p).startswith('C')}
pr("=== wszystkie biegi 883 ===")
for r in sorted(R.values(), key=lambda r: (r['name'][0], r['sp'], r['ch'], r['f'])):
    pr(f"  {r['name']:16s} {r['ch']:5s} f {r['f']:6.0f} RR {r['rr']}  J_k {r['Jk']:.6f} J_E,k {r['JEk']:.6f} dryf {r['dr']:+.1e} {r['cls']:9s}"
       f" a1/a2 przed {r['a1p']:.3e} / {r['a2p']:.3e} kon {r['a1k']:.3e} / {r['a2k']:.3e}  P/(fP_QM) {r['Ph1']:.2e} / {r['Ph2']:.2e}"
       f"  E_f kon {r['Efk']:+.3e} min {r['Efmin']:+.2e} dE {r['dE']:+.4e} u {r['u']:.4f}  t_half {r['th']:.0f} / {r['thp']:.0f}  L_k/L0 {r['rat']:.3f} t_k {r['tend']:.0f}{'  STOP' if r['stop'] else ''}")
cid = [l.strip() for l in open(os.path.join(D, 'out', 'runs883.log')) if l[:2] in ('C1', 'C2', 'C3')]
okc = len(cid) == 3 and all('IDENT' in l for l in cid); pr(f"H883c (kontrola bajtowa: {cid}): {'TAK' if okc else 'NIE'}")
CHS = ('F0', 'F1', 'p-Ps', 'o-Ps'); sel = lambda pre: [r for r in R.values() if r['name'].startswith(pre)]
okz = True
for r in sorted(sel('Z_') + sel('J_'), key=lambda r: r['name']):
    g = 0.8 <= r['a2p'] <= 1.25 and r['a1p'] < 1e-3; okz &= g; pr(f"  {r['name']:16s}: a_2 przed {r['a2p']:.4f}  a_1 przed {r['a1p']:.2e} {'T' if g else 'N'}")
pr(f"H883z (kalibracja 12/12): {'TAK' if okz else 'NIE'}")
okj = oks = True
for r in sorted(sel('J_'), key=lambda r: (r['ch'], r['f'])):
    okj &= r['cls'] == 'PRZEJSCIE'; g = r['cls'] == 'STOI' and r['Ph2'] < 1e-3; oks &= g
    pr(f"  J {r['ch']:5s} f {r['f']:6.0f}: {r['cls']} J_k {r['Jk']:.6f} dryf {r['dr']:+.1e}  P/(fP_QM) 2. pol. {r['Ph2']:.2e}")
pr(f"H883j (GLOWNA; PRZEJSCIE 8/8): {'TAK' if okj else 'NIE'}")
pr(f"H883s (STOI i P/(fP_QM) < 1e-3, 8/8): {'TAK' if oks else 'NIE'}")
okn = True
for r in sorted(sel('Z_'), key=lambda r: r['ch']):
    okn &= r['cls'] == 'TRZYMA2'; pr(f"  Z {r['ch']:5s}: {r['cls']} J_k {r['Jk']:.6f}  P/(fP_QM) {r['Ph1']:.2e} / {r['Ph2']:.2e}")
pr(f"H883n (Z: TRZYMA2 4/4): {'TAK' if okn else 'NIE'}")
oku = True
for r in sorted(sel('S_'), key=lambda r: r['ch']):
    u0 = U882[r['ch']]; flo = min(u0); g = r['cls'] == 'PRZEJSCIE' and r['u'] > u0[flo]; oku &= g
    fs = np.array([r['f']] + sorted(u0)); us = np.array([r['u']] + [u0[x] for x in sorted(u0)]); b = -np.polyfit(np.log(fs), np.log(us), 1)[0]
    pr(f"  S {r['ch']:5s} f {r['f']:.0f}: {r['cls']} u {r['u']:.4f} (882 f {flo}: {u0[flo]:.4f})  b = {b:.3f}  u(f 1) ekstrapol. {r['u'] * r['f'] ** b:.3g}"
       f"  t_half {r['th']:.0f} / {r['thp']:.0f}  {'T' if g else 'N'}")
pr(f"H883u (S: PRZEJSCIE i u rosnie, 4/4): {'TAK' if oku else 'NIE'}")
pr("=== RAPORT: K (kappa 0, RR=5) i biegi PRZEJSCIE ===")
k = R['K']; pr(f"  K: {k['cls']} J_k {k['Jk']:.6f} a1/a2 kon {k['a1k']:.3e} / {k['a2k']:.3e} P/(fP_QM) {k['Ph1']:.2e} / {k['Ph2']:.2e}")
for r in sorted(sel('J_') + sel('S_') + sel('Z_'), key=lambda r: r['name']):
    if r['cls'] != 'PRZEJSCIE': continue
    em = (r['E2b'] - r['Ek']) * HA_MHZ; nm = 299792458 / (em * 1e6) * 1e9; ph = -r['Wr'] * HA_MHZ
    pr(f"  {r['name']:16s}: emitowane {em:,.1f} MHz = {nm:.4f} nm = {em / HA_MHZ * HA_EV:.6f} eV; wobec 1S-2S {(em - REF[r['sp']]) / REF[r['sp']]:+.3e}"
       f" = {(em - REF[r['sp']]) / HA_MHZ * HA_EV * 1e6:+.1f} ueV; energia oporu (foton) {-r['Wr']:.6f} Ha = {-r["Wr"] / abs(r["dE"]):.4f} |dE okna|")
