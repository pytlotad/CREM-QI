# Audit 884: a_1 floor (F, L) and field energy return (R1 GRET=1, R2 GRET=2) -- verdicts H884c, f, g, x, l, r, k, t + report -> out/ana884.txt.
# Written after prereg884.txt and the launch, before any result.
import os, glob, math, io, tarfile, numpy as np
from scipy.special import ive
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
PQM = {'H': 5.6797e-9, 'Ps': 1.4215e-9}; AE1 = {'H': 1.5154e-8, 'Ps': 7.581e-9}
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'Ps': 1233607216.4}   # Parthey 2011, Fee 1993
U88 = {'F0': {300: 0.0576, 1000: 1.1769e-2 / 0.35601, 3000: 6.5256e-3 / 0.35594}, 'F1': {300: 0.0576, 1000: 1.1769e-2 / 0.35601, 3000: 6.5240e-3 / 0.35594},
       'p-Ps': {600: 0.0777, 2000: 8.0850e-3 / 0.17811, 6000: 4.6215e-3 / 0.17809}, 'o-Ps': {600: 0.0775, 2000: 8.0569e-3 / 0.17810, 6000: 4.4397e-3 / 0.17808}}   # 882 / 883 u
def Am(m, R, s):   # < e^{-i m theta} > of the 2D Gaussian (sigma s) centred at distance R
    r = np.linspace(0, R + 14 * s, 40001); y = (r / s ** 2) * np.exp(-(r - R) ** 2 / (2 * s ** 2)) * ive(m, r * R / s ** 2); return np.trapezoid(y, r)
def formula(m, J, a, mu, gam, W):   # (A) of prereg884
    am, sm, sJ = m * m / mu, gam * 2 * math.pi * m ** 3 / mu, gam * 2 * math.pi * J ** 3 / mu
    return (a * Am(m, a, W) / (am * Am(m, am, W))) ** 2 * ((1 - math.exp(-sm)) / (2 * math.pi)) ** 2 / ((J - m) ** 2 + (sJ / (2 * math.pi)) ** 2)
def parse(lines):
    hdr = {}; ex = {}; rows = []; stop = False; gret = 0
    for ln in lines:
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# 882'): t = ln.split()[2:]; ex = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# 884 GRET'): gret = int(ln.split()[3])
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    return hdr, ex, np.array(rows), stop, gret
def chan(h):
    sp = 'H' if h['M1'] > 2 else 'Ps'; ch = {(-0.5, 0.5): 'F0', (0.5, 0.5): 'F1'}[(h['MS1'], h['MS2'])]
    return sp, ({'F0': 'p-Ps', 'F1': 'o-Ps'}[ch] if sp == 'Ps' else ch)
def amean(h, q, sel):   # J_phi, radius, a1, a2 averaged over rows sel (RR=5 layout without Ef: a1 col 15, a2 col 16)
    Jp = q[:, 2] - (h['MS1'] * q[:, 7] + h['MS2'] * q[:, 8]) / (2 * math.pi); ac = 15 if q.shape[1] == 17 else 16
    return Jp[sel].mean(), (0.5 * (q[:, 9] + q[:, 10]))[sel].mean(), q[sel, ac].mean(), q[sel, ac + 1].mean()
def pred(h, J, a):
    mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); return formula(1, J, a, mu, h['GAM'], h['W']), formula(2, J, a, mu, h['GAM'], h['W'])
pr(f"kontrola A_1: wodor A_1(4,0022; W 2) {Am(1, 4.002177, 2.0):.5f} (papier 0,8445), A_1(1,0005) {Am(1, 1.000544, 2.0):.5f} (0,3038)")
# reference Gamma 1e-3, W/DX 5: 883 Z runs, cycles 0.8 TDRAG .. TDRAG
REF883 = {}
with tarfile.open(os.path.join(D, '..', 'section-883', 'runs', 'runs883.tar.xz')) as tf:
    for m in tf.getmembers():
        b = os.path.basename(m.name)
        if b.startswith('Z_') and b.endswith('.txt'):
            h, ex, q, _, _ = parse(io.TextIOWrapper(tf.extractfile(m), encoding='utf-8')); sp, ch = chan(h)
            sel = (q[:, 1] > 0.8 * ex['TDRAG']) & (q[:, 1] < ex['TDRAG']); J, a, a1, a2 = amean(h, q, sel); p1, p2 = pred(h, J, a)
            REF883[ch] = dict(J=J, a=a, a1=a1, a2=a2, p1=p1, p2=p2)
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    name = os.path.basename(p)[:-4]
    if name.startswith('C'): continue
    h, ex, q, stop, gret = parse(open(p)); sp, ch = chan(h); n = len(q); k0 = int(0.8 * n); sel = np.arange(n) >= k0
    r = dict(name=name, sp=sp, ch=ch, h=h, ex=ex, stop=stop, gret=gret, tend=q[-1, 1], n=n)
    if name[0] in 'FL':
        J, a, a1, a2 = amean(h, q, sel); p1, p2 = pred(h, J, a); r.update(J=J, a=a, a1=a1, a2=a2, p1=p1, p2=p2)
    else:
        mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); E1, E2 = -mu / 2, -mu / 8; TD = ex['TDRAG']; f = ex['PFIX'] / PQM[sp]
        t = q[:, 1]; Jp = q[:, 2] - (h['MS1'] * q[:, 7] + h['MS2'] * q[:, 8]) / (2 * math.pi); E = q[:, 6]
        Jk = Jp[k0:].mean(); dr = Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean()
        if stop or Jk < 0.9: cls = 'SPADEK'
        elif abs(Jk - 2) < 0.005 and abs(dr) < 0.002: cls = 'TRZYMA2'
        elif abs(Jk - 1) < 0.005 and abs(dr) < 0.002: cls = 'PRZEJSCIE'
        elif abs(Jk - 1.865010) < 0.02 and abs(dr) < 0.002: cls = 'STOI'
        else: cls = 'W TOKU'
        iw = np.where(t >= TD)[0]; i0 = iw[0]; dE = E[-1] - E[i0]; Wg, Wr = q[i0 + 1:, 13].sum(), q[i0 + 1:, 14].sum()
        Ef = q[:, 15]; L = q[:, 16]; Lw = L[-1] - L[i0]; ph = -Wr + Lw; phi = ph / abs(dE)
        p2 = np.clip((E - E1) / (E2 - E1), 0, 1); ii = np.where((t >= TD) & (p2 <= 0.5))[0]; th = t[ii[0]] - TD if len(ii) else float('nan')
        thp = math.log(19) / (4 * f * AE1[sp]); pre = (t < TD) & (t > 0.8 * TD)
        r.update(f=f, Jk=Jk, dr=dr, cls=cls, dE=dE, Wg=Wg, Wr=Wr, Lw=Lw, Efk=Ef[-1], Ef0=Ef[i0], Efmax=Ef[iw].max(), ph=ph, phi=phi,
                 bal=abs(dE - (Wg + Wr)) / abs(dE), th=th, thp=thp, E2b=E[pre].mean(), Ek=E[k0:].mean(), Eaj=E[i0])
    R[name] = r
cid = [l.strip() for l in open(os.path.join(D, 'out', 'runs884.log')) if l[:2] in ('C1', 'C2', 'C3')]
okc = len(cid) == 3 and all('IDENT' in l for l in cid); pr(f"H884c (kontrola bajtowa: {cid}): {'TAK' if okc else 'NIE'}")
CHS = ('F0', 'F1', 'p-Ps', 'o-Ps'); sel_ = lambda pre: sorted([r for r in R.values() if r['name'].startswith(pre)], key=lambda r: (CHS.index(r['ch']), r['name']))
pr("=== odniesienie 883 (Gamma 1e-3, W/DX 5, Z przed oporem) ===")
for ch in CHS:
    x = REF883[ch]; pr(f"  {ch:5s}: J {x['J']:.6f} a {x['a']:.5f}  a1 {x['a1']:.4e} / wzor {x['p1']:.4e} = {x['a1'] / x['p1']:.4f}  a2 {x['a2']:.4f} / {x['p2']:.4f} = {x['a2'] / x['p2']:.4f}")
okf = True; pr("=== F (bez oporu, bez skoku) ===")
for r in sel_('F_'):
    q1, q2 = r['a1'] / r['p1'], r['a2'] / r['p2']; g = 0.97 <= q1 <= 1.03 and 0.98 <= q2 <= 1.02; okf &= g
    pr(f"  {r['name']:14s} {r['ch']:5s} Gamma {r['h']['GAM']:.1e} DX {r['h']['DX']:.3f}  J {r['J']:.6f} a {r['a']:.5f}  a1 {r['a1']:.4e} / wzor {r['p1']:.4e} = {q1:.4f}"
       f"  a2 {r['a2']:.4f} / {r['p2']:.4f} = {q2:.4f} {'T' if g else 'N'}{'  STOP' if r['stop'] else ''}")
pr(f"H884f (GLOWNA A; 12/12): {'TAK' if okf else 'NIE'}")
okg = okx = True
for ch in CHS:
    x = REF883[ch]; g20 = R[[k for k in R if k.startswith('F_') and k.endswith('_g20') and R[k]['ch'] == ch][0]]
    g05 = R[[k for k in R if k.startswith('F_') and k.endswith('_g05') and R[k]['ch'] == ch][0]]; dx8 = R[[k for k in R if k.startswith('F_') and k.endswith('_dx8') and R[k]['ch'] == ch][0]]
    m1, w1 = g20['a1'] / x['a1'], g20['p1'] / x['p1']; m2, w2 = x['a1'] / g05['a1'], x['p1'] / g05['p1']; gg = abs(m1 / w1 - 1) <= 0.03 and abs(m2 / w2 - 1) <= 0.03; okg &= gg
    qx = dx8['a1'] / x['a1']; gx = 0.98 <= qx <= 1.02; okx &= gx
    pr(f"  {ch:5s}: a1(2e-3)/a1(1e-3) {m1:.4f} (wzor {w1:.4f})  a1(1e-3)/a1(5e-4) {m2:.4f} (wzor {w2:.4f}) {'T' if gg else 'N'}  |  a1(DX 8)/a1(DX 5) {qx:.4f} {'T' if gx else 'N'}")
pr(f"H884g (skalowanie Gamma, 4/4): {'TAK' if okg else 'NIE'}"); pr(f"H884x (DX, 4/4): {'TAK' if okx else 'NIE'}")
okl = True; pr("=== L (skok, bez oporu) ===")
for r in sel_('L_'):
    q1, q2 = r['a1'] / r['p1'], r['a2'] / r['p2']; g = 0.97 <= q1 <= 1.03 and (r['name'].endswith('d20') or 0.9 <= q2 <= 1.1); okl &= g
    pr(f"  {r['name']:14s} {r['ch']:5s} J {r['J']:.6f} a {r['a']:.5f}  a1 {r['a1']:.4e} / wzor {r['p1']:.4e} = {q1:.4f}  a2 {r['a2']:.4e} / {r['p2']:.4e} = {q2:.4f} {'T' if g else 'N'}"
       f"{'  STOP' if r['stop'] else ''}")
pr(f"H884l (L: a1 12/12, a2 8/8): {'TAK' if okl else 'NIE'}")
okr = okk = okt = True; pr("=== R (prawo 882, konto pola ze zwrotem) ===")
for r in sorted(sel_('R1') + sel_('R2'), key=lambda r: (r['gret'], CHS.index(r['ch']), r['f'])):
    g = r['cls'] == 'PRZEJSCIE' and 1 - r['phi'] < 1e-3; okr &= g; okk &= r['bal'] < 1e-4; tr = r['th'] / r['thp']; okt &= 0.9 <= tr <= 1.05
    u0 = U88[r['ch']].get(round(r['f']), float('nan'))
    pr(f"  {r['name']:15s} GRET {r['gret']} {r['ch']:5s} f {r['f']:5.0f}  {r['cls']:9s} J_k {r['Jk']:.6f} dryf {r['dr']:+.1e}  dE {r['dE']:+.5e}  E_f kon {r['Efk']:+.3e} max {r['Efmax']:.3e}"
       f"  L/|dE| {r['Lw'] / abs(r['dE']):.4f} (u 882/883 {u0:.4f})  1-phi {1 - r['phi']:+.2e}  bilans {r['bal']:.1e}  t_half/log {tr:.4f} ({r['th']:.0f} / {r['thp']:.0f}) {'T' if g else 'N'}")
pr(f"H884r (GLOWNA B; PRZEJSCIE i 1-phi < 1e-3, 20/20): {'TAK' if okr else 'NIE'}")
pr(f"H884k (bilans < 1e-4, 20/20): {'TAK' if okk else 'NIE'}"); pr(f"H884t (t_half/logistyka [0,9; 1,05], 20/20): {'TAK' if okt else 'NIE'}")
pr("=== RAPORT: linie (R, PRZEJSCIE) ===")
for r in sorted(sel_('R1') + sel_('R2'), key=lambda r: (r['gret'], CHS.index(r['ch']), r['f'])):
    if r['cls'] != 'PRZEJSCIE': continue
    em = (r['E2b'] - r['Ek']) * HA_MHZ; eph = (r['ph'] + r['E2b'] - r['Eaj']) * HA_MHZ
    for lab, e in (('blokady', em), ('foton+skok', eph)):
        pr(f"  {r['name']:15s} {lab:10s}: {e:,.1f} MHz = {299792458 / (e * 1e6) * 1e9:.4f} nm = {e / HA_MHZ * HA_EV:.6f} eV; wobec 1S-2S {(e - REF[r['sp']]) / REF[r['sp']]:+.3e}"
           f" = {(e - REF[r['sp']]) / HA_MHZ * HA_EV * 1e6:+.1f} ueV")
