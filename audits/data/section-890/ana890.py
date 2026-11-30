# Audit 890: elliptic (MODE 0) and relativistic (MODE 1) static locks -- verdicts H890s, e, k, f, r, q + report -> out/ana890.txt.
# Written after prereg890.txt and the launch, before any result.  MODE 0 circular reference: 889 from ../section-889/runs/runs889.tar.xz.
import os, glob, math, tarfile, tempfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
def load(p):
    hdr = {}; rows = []; cols = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return hdr, {c: q[:, i] for i, c in enumerate(cols)}
def cks(h):
    M1, M2, G1, G2 = h['M1'], h['M2'], h['G1'], h['G2']; MT = M1 + M2
    return (G1 / 2 - 0.5) * M2 / MT + (G1 / 2) * M1 / MT, (G2 / 2 - 0.5) * M1 / MT + (G2 / 2) * M2 / MT
def spred(h, L, ms1=None, ms2=None):
    M1, M2, C = h['M1'], h['M2'], h['C']; mu = M1 * M2 / (M1 + M2); c1, c2 = cks(h)
    ms1 = h['MS1'] if ms1 is None else ms1; ms2 = h['MS2'] if ms2 is None else ms2
    return (ms1 * c1 / M1 + ms2 * c2 / M2) * mu / (C * C * L * L)
def summ(p, name):
    h, c = load(p); mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); n = len(c['t']); k0 = int(0.8 * n)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi)
    return dict(name=name, h=h, mu=mu, n=round(h['N0']), e=h['E0'], mode=int(h['MODE']), Jk=Jp[k0:].mean(), sk=(c['J_tot'] - Jp)[k0:].mean(), Ek=c['E'][k0:].mean(),
                Lk=c['L'][k0:].mean(), L0=h['N0'] * math.sqrt(1 - h['E0'] ** 2), dr=Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean(), tend=c['t'][-1], ncyc=n)
R = {os.path.basename(p)[:-4]: summ(p, os.path.basename(p)[:-4]) for p in sorted(glob.glob(os.path.join(O, '*.txt')))}
tmp = tempfile.mkdtemp()
with tarfile.open(os.path.join(D, '..', 'section-889', 'runs', 'runs889.tar.xz')) as tf:
    for b in ('H_Z_n1', 'H_F0_n1', 'H_F1_n1', 'P_Z_n1', 'P_pPs_n1', 'P_oPs_n1', 'H_Z_n2', 'H_F0_n2', 'H_F1_n2', 'P_Z_n2', 'P_pPs_n2', 'P_oPs_n2'):
        tf.extract(f'runs/{b}.txt', tmp); R['C889_' + b] = summ(os.path.join(tmp, 'runs', b + '.txt'), 'C889_' + b)
EB = lambda mu, J: -mu / (2 * J * J)
def Erel(r, som=False):
    mu, C = r['mu'], r['h']['C']; a = 1 / C; J = r['Jk'] + r['sk']; L = r['Lk']
    if r['e'] < 0.1: N = math.sqrt(J * J - a * a)
    else: N = (J - L + math.sqrt(L * L - a * a)) if som else (J - a * a / math.sqrt(L * L - a * a))
    return mu * C * C * ((1 + a * a / (N * N)) ** -0.5 - 1)
pr("=== wszystkie biegi ===")
for k, r in sorted(R.items()):
    mu, n = r['mu'], r['n']; sp = spred(r['h'], r['Lk']) if r['mode'] == 0 else float('nan')
    extra = f"  E - E_B(J+s) {r['Ek'] - EB(mu, r['Jk'] + r['sk']):+.3e}"
    if r['mode'] == 1: extra += f"  przewid. rel {Erel(r) - EB(mu, r['Jk'] + r['sk']):+.4e} (Sommerfeld {Erel(r, True) - EB(mu, r['Jk'] + r['sk']):+.4e})"
    pr(f"  {k:16s} MODE {r['mode']} n {n} e {r['e']:.4f}  J_k - n {r['Jk'] - n:+.3e} dryf {r['dr']:+.1e}  s_k {r['sk']:.6e} s_przewid(L_k) {sp:.6e}"
       f"  L_k {r['Lk']:.6f} L_k/L0 {r['Lk'] / r['L0']:.5f}  E_k {r['Ek']:.10f}{extra}  cykle {r['ncyc']} t_k {r['tend']:.0f}")
oks = oke = okk = True
pr("=== A (MODE 0, elipsy) ===")
for k, r in sorted(R.items()):
    if not k.startswith('A_'): continue
    mu = r['mu']; ge = abs(r['Ek'] - EB(mu, r['Jk'] + r['sk'])) < 3e-9; gk = abs(r['Lk'] / r['L0'] - 1) < 0.01; oke &= ge; okk &= gk
    line = f"  {k:14s}: E {'T' if ge else 'N'}  L {'T' if gk else 'N'}"
    if '_Z_' not in k:
        sp = spred(r['h'], r['Lk']); g = abs(r['sk']) < 1e-9 if 'pPs' in k else abs(r['sk'] / sp - 1) < 0.01; oks &= g
        line += f"  s_k / s_przewid {r['sk'] / sp if sp else float('nan'):.6f} {'T' if g else 'N'}"
    pr(line)
pr(f"H890s (GLOWNA S, 8): {'TAK' if oks else 'NIE'}"); pr(f"H890e (12): {'TAK' if oke else 'NIE'}"); pr(f"H890k (12): {'TAK' if okk else 'NIE'}")
pr("=== H890f: kolowa n = 1 (889) -> elipsa n = 2 (A) ===")
m1 = ((R['A_H_F1_e2']['Ek'] - R['C889_H_F1_n1']['Ek']) - (R['A_H_F0_e2']['Ek'] - R['C889_H_F0_n1']['Ek'])) * HA_MHZ
p1 = sum(sg * R[x]['mu'] * spred(R[x]['h'], R[x]['Lk'] if R[x]['e'] >= 0.1 else R[x]['Jk'] + R[x]['sk']) / R[x]['n'] ** 3 for x, sg in
         (('A_H_F1_e2', 1), ('C889_H_F1_n1', -1), ('A_H_F0_e2', -1), ('C889_H_F0_n1', 1))) * HA_MHZ
m2 = ((R['A_P_oPs_e2']['Ek'] - R['C889_P_oPs_n1']['Ek']) - (R['A_P_pPs_e2']['Ek'] - R['C889_P_pPs_n1']['Ek'])) * HA_MHZ
p2 = sum(sg * R[x]['mu'] * spred(R[x]['h'], R[x]['Lk'] if R[x]['e'] >= 0.1 else R[x]['Jk'] + R[x]['sk']) / R[x]['n'] ** 3 for x, sg in
         (('A_P_oPs_e2', 1), ('C889_P_oPs_n1', -1), ('A_P_pPs_e2', -1), ('C889_P_pPs_n1', 1))) * HA_MHZ
okf = abs(m1 / p1 - 1) < 0.01 and abs(m2 / p2 - 1) < 0.01
pr(f"  wodor F=1 - F=0 {m1:+.1f} MHz (wzor z L_k {p1:+.1f}; pomiar -1242,85)   Ps o-Ps - p-Ps {m2:+.1f} MHz (wzor {p2:+.1f})")
pr(f"H890f: {'TAK' if okf else 'NIE'}")
pr("=== B (MODE 1) ===")
okr = True
for t in ('c1', 'c2', 'e2'):
    r = R[f'B_H_Z_{t}']; mu = r['mu']; EBk = EB(mu, r['Jk'] + r['sk']); pe = Erel(r); g = abs(r['Ek'] - pe) < 0.03 * abs(pe - EBk); okr &= g
    pr(f"  B_H_Z_{t}: E_k - E_B {r['Ek'] - EBk:+.4e}  przewid. {pe - EBk:+.4e}  Sommerfeld {Erel(r, True) - EBk:+.4e}  stosunek {(r['Ek'] - EBk) / (pe - EBk):.4f} {'T' if g else 'N'}")
pr(f"H890r (GLOWNA R, 3/3): {'TAK' if okr else 'NIE'}")
a, b = R['B_H_Z_c1'], R['B_H_Z_e2']
lm = ((b['Ek'] - EB(b['mu'], b['Jk'])) - (a['Ek'] - EB(a['mu'], a['Jk']))) * HA_MHZ; lp = ((Erel(b) - EB(b['mu'], b['Jk'])) - (Erel(a) - EB(a['mu'], a['Jk']))) * HA_MHZ
ls = ((Erel(b, True) - EB(b['mu'], b['Jk'])) - (Erel(a, True) - EB(a['mu'], a['Jk']))) * HA_MHZ
okq = abs(lm / lp - 1) < 0.05
pr(f"  linia kolowa 1 -> elipsa 2 minus Bohr(J_k): {lm:+.1f} MHz (przewid. {lp:+.1f}; Sommerfeld {ls:+.1f}; Dirac przy C 137 +30 111)")
pr(f"H890q: {'TAK' if okq else 'NIE'}")
pr("=== RAPORT: linie ===")
def line(lab, a, b, sp):
    e = R[b]['Ek'] - R[a]['Ek']; m = e * HA_MHZ; ref = REF[sp]; B = 3 * R[a]['mu'] / 8
    pr(f"  {lab:34s}: {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV; wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV;"
       f" wobec Bohra {(e - B) * HA_MHZ:+,.1f} MHz")
    return m
LL = {}
for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('Z', 'pPs', 'oPs'))):
    for ch in chs:
        LL[('M0 c1->e2', sp, ch)] = line(f"MODE 0 kolowa1(889)->elipsa2 {sp} {ch}", f'C889_{sp}_{ch}_n1', f'A_{sp}_{ch}_e2', sp)
        LL[('M0 c1->c2', sp, ch)] = line(f"MODE 0 kolowa1->kolowa2 (889) {sp} {ch}", f'C889_{sp}_{ch}_n1', f'C889_{sp}_{ch}_n2', sp)
        LL[('M1 c1->e2', sp, ch)] = line(f"MODE 1 kolowa1->elipsa2 {sp} {ch}", f'B_{sp}_{ch}_c1', f'B_{sp}_{ch}_e2', sp)
        LL[('M1 c1->c2', sp, ch)] = line(f"MODE 1 kolowa1->kolowa2 {sp} {ch}", f'B_{sp}_{ch}_c1', f'B_{sp}_{ch}_c2', sp)
for t in ('M0 c1->e2', 'M0 c1->c2', 'M1 c1->e2', 'M1 c1->c2'):
    pr(f"  {t}: F=1 - F=0 {LL[(t, 'H', 'F1')] - LL[(t, 'H', 'F0')]:+.1f} MHz (pomiar -1242,85); o-Ps - p-Ps {LL[(t, 'P', 'oPs')] - LL[(t, 'P', 'pPs')]:+.1f} MHz")
