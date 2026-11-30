# Audit 889: lock energy decomposition -- verdicts H889z, s, e, c, f, l + report -> out/ana889.txt.
# Written after prereg889.txt and the launch, before any result.  v2 (after results): p-Ps branches select by channel name, as the prereg text
# says, instead of 'predicted == 0' (float -2.7e-16); first output kept as out/ana889_v1.txt.  Dynamic reference: 888 A4 from ../section-888/runs/runs888.tar.xz.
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
def spred(h, n):
    M1, M2, G1, G2, C = h['M1'], h['M2'], h['G1'], h['G2'], h['C']; MT = M1 + M2; mu = M1 * M2 / MT
    c1 = (G1 / 2 - 0.5) * M2 / MT + (G1 / 2) * M1 / MT; c2 = (G2 / 2 - 0.5) * M1 / MT + (G2 / 2) * M2 / MT
    return (h['MS1'] * c1 / M1 + h['MS2'] * c2 / M2) * mu / (C * C * n * n)
def summ(p):
    h, c = load(p); mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); n = len(c['t']); k0 = int(0.8 * n)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi)
    Jk = Jp[k0:].mean(); sk = (c['J_tot'] - Jp)[k0:].mean(); Ek = c['E'][k0:].mean(); nn = round(h['N0'])
    return dict(h=h, mu=mu, n=nn, Jk=Jk, sk=sk, Ek=Ek, sp=spred(h, nn), dr=Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean(), tend=c['t'][-1])
R = {os.path.basename(p)[:-4]: summ(p) for p in sorted(glob.glob(os.path.join(O, '*.txt')))}
EB = lambda mu, J: -mu / (2 * J * J)
pr("=== wszystkie biegi ===")
for k, r in R.items():
    n, mu = r['n'], r['mu']
    pr(f"  {k:16s} n {n} C {r['h']['C']:.0f}  J_k - n {r['Jk'] - n:+.3e} dryf {r['dr']:+.1e}  s_k {r['sk']:.6e} s_przewid {r['sp']:.6e}"
       f" ({(r['sk'] / r['sp'] - 1) if r['sp'] else float('nan'):+.2e})  E_k + mu/2n^2 {r['Ek'] + mu / (2 * n * n):+.6e}"
       f" = J_phi {mu * (r['Jk'] - n) / n ** 3:+.4e} + spin {mu * r['sk'] / n ** 3:+.4e} + reszta {r['Ek'] - EB(mu, r['Jk'] + r['sk']):+.1e}  t_k {r['tend']:.0f}")
okz = oks = oke = okc = True
for k, r in R.items():
    mu = r['mu']; ge = abs(r['Ek'] - EB(mu, r['Jk'] + r['sk'])) < 2e-9; oke &= ge
    if k.split('_')[1] == 'Z':
        g = abs(r['Ek'] - EB(mu, r['Jk'])) < 2e-9 and abs(r['sk']) < 1e-12; okz &= g; pr(f"  H889z {k}: {'T' if g else 'N'}")
    else:
        g = abs(r['sk']) < 1e-9 if 'pPs' in k else abs(r['sk'] - r['sp']) < 0.01 * abs(r['sp']); oks &= g   # prereg: p-Ps |s_k| < 1e-9 (poprawka v2)
        if not g: pr(f"  H889s N: {k} s_k {r['sk']:.6e} przewid {r['sp']:.6e}")
    if not ge: pr(f"  H889e N: {k} {r['Ek'] - EB(mu, r['Jk'] + r['sk']):+.2e}")
for a in ('H_E_n1', 'H_E_n2', 'H_Pp_n1', 'H_Pp_n2', 'P_oPs_n1', 'P_oPs_n2'):
    q = R[a + '_C274']['sk'] / R[a]['sk']; g = abs(q / 0.25 - 1) < 0.005; okc &= g; pr(f"  H889c {a}: s(274)/s(137) {q:.5f} {'T' if g else 'N'}")
pr(f"H889z (4/4): {'TAK' if okz else 'NIE'}"); pr(f"H889s (GLOWNA S, 24): {'TAK' if oks else 'NIE'}"); pr(f"H889e (28/28): {'TAK' if oke else 'NIE'}")
pr(f"H889c (6/6): {'TAK' if okc else 'NIE'}")
pr("=== linie statyczne: rozklad (Ha i MHz) ===")
LN = {}
for sp, chs in (('H', ('F0', 'F1', 'E', 'Z')), ('P', ('pPs', 'oPs', 'E', 'Z'))):
    for ch in chs:
        r1, r2 = R[f"{sp}_{ch}_n1"], R[f"{sp}_{ch}_n2"]; mu = r1['mu']; B = 3 * mu / 8
        e = r2['Ek'] - r1['Ek']; dl = e - B; jp = mu * (r2['Jk'] - 2) / 8 - mu * (r1['Jk'] - 1); spn = mu * (r2['sk'] / 8 - r1['sk']); LN[(sp, ch)] = e
        m = e * HA_MHZ; ref = REF[sp]
        pr(f"  {sp} {ch:4s}: linia {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV, wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV"
           f" | Bohr {B * HA_MHZ:,.1f} MHz; odchylka {dl * HA_MHZ:+,.1f} MHz = spin {spn * HA_MHZ:+,.1f} + J_phi {jp * HA_MHZ:+,.1f} + reszta {(dl - spn - jp) * HA_MHZ:+,.2f}")
f1 = (LN[('H', 'F1')] - LN[('H', 'F0')]) * HA_MHZ; f2 = (LN[('P', 'oPs')] - LN[('P', 'pPs')]) * HA_MHZ
okf = abs(f1 / -516.0 - 1) < 0.01 and abs(f2 / -63774.6 - 1) < 0.01
pr(f"  H F=1 - F=0 {f1:+.1f} MHz (przewid. -516,0; pomiar -1242,85; Fermi -(7/8) E_F przy C 137 -1242,1)  Ps o-Ps - p-Ps {f2:+.1f} MHz (przewid. -63 774,6)")
pr(f"H889f: {'TAK' if okf else 'NIE'}")
pr("=== 888 A4 (dynamicznie) ===")
tmp = tempfile.mkdtemp(); oks2 = True
with tarfile.open(os.path.join(D, '..', 'section-888', 'runs', 'runs888.tar.xz')) as tf:
    for nm, sp in (('A4_H_F0', 'H'), ('A4_H_F1', 'H'), ('A4_P_pPs', 'P'), ('A4_P_oPs', 'P')):
        tf.extract(f'runs/{nm}.txt', tmp); h, c = load(os.path.join(tmp, 'runs', nm + '.txt')); mu = h['M1'] * h['M2'] / (h['M1'] + h['M2'])
        t = c['t']; n = len(t); k0 = int(0.8 * n); Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi)
        pre = (t < 30000) & (t > 24000); E2, J2 = c['E'][pre].mean(), Jp[pre].mean(); Ek, Jk = c['E'][k0:].mean(), Jp[k0:].mean()
        dl = (E2 - Ek) - 3 * mu / 8; spn = mu * (spred(h, 2) / 8 - spred(h, 1)); jp = mu * (J2 - 2) / 8 - mu * (Jk - 1); res = dl - spn - jp
        g = abs(res) < (2e-8 if 'pPs' in nm else 0.02 * abs(spn)); oks2 &= g   # prereg: p-Ps < 2e-8 Ha (poprawka v2)
        pr(f"  {nm:9s}: odchylka od Bohra {dl:+.4e} Ha = {dl * HA_MHZ:+,.1f} MHz = spin {spn * HA_MHZ:+,.1f} + J_phi {jp * HA_MHZ:+,.1f} (J_2 {J2:.7f}, J_k {Jk:.7f})"
           f" + reszta {res * HA_MHZ:+,.2f} MHz = {res:+.2e} Ha {'T' if g else 'N'}")
pr(f"H889l (GLOWNA L, 4/4): {'TAK' if oks2 else 'NIE'}")
pr("=== RAPORT: pomiar wobec Bohra ===")
for sp, mu in (('H', 1836.15267343 / 1837.15267343), ('P', 0.5)):
    B = 3 * mu / 8 * HA_MHZ; pr(f"  {sp}: pomiar - Bohr {REF[sp] - B:+,.1f} MHz ({(REF[sp] - B) / B:+.4e})")
