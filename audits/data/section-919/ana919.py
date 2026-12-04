# Audit 919: rules H919b, r, a, x, m, t + report (pre-registered in prereg919.txt).  Print only.  Clock increments per cycle from the 918 archive
# (A, Phi1, Phi2, dtheta-2pi, Jr, nT) and from the new 919 columns (dps dpr thps cps thch cch Nps Nch); torque budget with the "# 900" lines (IN, INr).
import os, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
CH = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}; ARM = {'Z': 'Q', 'F0': 'F', 'F1': 'F', 'pPs': 'P', 'oPs': 'P'}
TF = tarfile.open(os.path.join(D, '..', 'section-918', 'runs', 'runs918.tar.xz')); TW = 2 * math.pi
NEW = ('dps', 'dpr', 'thps', 'cps', 'thch', 'cch', 'Nps', 'Nch')
def parse(lines):
    h = {}; cols = None; R = []; N9 = {}
    for l in lines:
        if isinstance(l, bytes): l = l.decode()
        if l.startswith('# 871'): t = l.split()[2:]; h = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif l.startswith('# k t'): cols = l.split()[1:]
        elif l.startswith('# 900 ') and len(l.split()) == 9: t = l.split(); N9[int(t[2])] = (float(t[7]), float(t[8]))   # IN (N_LL), INr (N_ret)
        elif l.strip() and not l.startswith('#'): R.append([float(x) for x in l.split()])
    q = np.array(R); return h, {c: q[:, i] for i, c in enumerate(cols)}, N9
def tail(c, key): n = len(c['t']); return c[key][int(0.8 * n):].mean()
def clocks(h, c, n):
    p = (c['dtheta-2pi'] / TW)[int(0.8 * len(c['t'])):]
    sp = c['A'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW if 'dps' not in c else c['dps']
    sp = sp[int(0.8 * len(c['t'])):]; dr = (c['dpr'] if 'dpr' in c else c['Jr'] - c['nT'] / 4)[int(0.8 * len(c['t'])):]
    m = np.round(dr.mean())
    return dict(p=p.mean(), xps=(sp - n).mean(), yps=(sp / (1 + p) - n).mean(), xch=(dr - m).mean(), ych=(dr / (1 + p) - m).mean(), J=tail(c, 'J_tot') - n, L=tail(c, 'L') - 0.5)
# --- H919b
pr("=== H919b: biegi 919 po usunieciu 8 kolumn PHD = archiwum 918 bajtowo ===")
NM = sorted(os.path.basename(p)[:-4] for p in os.listdir(O) if p.endswith('.txt')) if os.path.isdir(O) else []
nb = 0
for nm in NM:
    a = open(os.path.join(O, nm + '.txt')).read().splitlines(); b = TF.extractfile(f"runs/{nm}.txt").read().decode().splitlines(); g = len(a) == len(b)
    if g:
        for x, y in zip(a, b):
            if x.startswith('# k t'): g &= x == y + ' ' + ' '.join(NEW)
            elif x.startswith('#') or not x.strip(): g &= x == y
            else: g &= x.rsplit(' ', 8)[0] == y
    nb += g
    if not g: pr(f"  {nm}: ROZNE")
pr(f"H919b: {'TAK' if nb == len(NM) == 20 else 'NIE'} ({nb} / {len(NM)})")
# --- archive 918 (90 P runs) and 919 runs
pr("=== zegary na cykl (srednie ostatnich 20 % cykli): p = precesja / 2 pi; psi x = dphi_s / 2 pi - n, y = na obrot katowy; chi x, y (Maslov wliczony) ===")
AR = {}; NW = {}
for m_ in TF.getmembers():
    nm = os.path.basename(m_.name)[:-4]
    if not (m_.name.endswith('.txt') and nm.startswith('P_')): continue
    t = nm.split('_'); sp, ch, n, q, kt = t[2], t[3], int(t[4][1:]), int(t[6][1:]), t[7]
    h, c, _ = parse(TF.extractfile(m_).readlines()); AR[(sp, ch, n, q, kt)] = clocks(h, c, n)
for nm in NM:
    t = nm.split('_'); sp, ch, n, q, kt = t[2], t[3], int(t[4][1:]), int(t[6][1:]), t[7]
    h, c, N9 = parse(open(os.path.join(O, nm + '.txt'))); r = clocks(h, c, n); k = len(c['t']); i0 = int(0.8 * k)
    r.update({x: c[x][i0:].mean() for x in ('thps', 'cps', 'thch', 'cch', 'Nps', 'Nch')})
    kk = c['k'][i0:].astype(int); r['NLL'] = np.mean([N9[j][0] for j in kk if j in N9]); r['Nret'] = np.mean([N9[j][1] for j in kk if j in N9])
    r['dL'] = np.mean(np.diff(c['L'][i0 - 1:]))   # cycle-mean L step per cycle
    sp_old = (c['A'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW)[i0:].mean(); r['chk'] = c['dps'][i0:].mean() - sp_old
    NW[(sp, ch, n, q, kt)] = r
def line(lab, r): return (f"{lab}: p {r['p']:+.3e} | psi x {r['xps']:+.3e} y {r['yps']:+.3e} | chi x {r['xch']:+.3e} y {r['ych']:+.3e} | J - n {r['J']:+.2e} L - 1/2 {r['L']:+.2e}")
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n, kts in ((1, ('k05', 'k10', 'k20')), (2, ('k20', 'k40', 'k80'))):
            for q in (10, 30, 100):
                for kt in kts:
                    if (sp, ch, n, q, kt) in AR: pr("  " + line(f"918 {sp} {ch:3s} n{n} q{q:3d} {kt}", AR[(sp, ch, n, q, kt)]))
                    if (sp, ch, n, q, kt) in NW: pr("  " + line(f"919 {sp} {ch:3s} n{n} q{q:3d} {kt}", NW[(sp, ch, n, q, kt)]) + f" | dps - (A - spin) {NW[(sp, ch, n, q, kt)]['chk']:+.1e}")
def rule(key, lab):
    ok = {}
    for ch in CH['H']:
        v = [r[key] for d in (AR, NW) for (sp, c_, n, q, kt), r in d.items() if sp == 'H' and c_ == ch and n == 1]
        ok[ch] = len(v) > 0 and max(abs(x) for x in v) <= 2e-5
        pr(f"  {ch:3s}: {len(v)} biegow 1S, {key} od {min(v):+.3e} do {max(v):+.3e} {'T' if ok[ch] else 'N'}")
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if ok[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(ok.values()) else 'NIE'}")
pr("=== H919r: |x_psi| <= 2e-5 w 1S (918 + 919) ==="); rule('xps', 'H919r')
pr("=== H919a (GLOWNA A): |y_psi| <= 2e-5 w 1S (918 + 919) ==="); rule('yps', 'H919a')
pr("=== H919x: |x_chi| <= 2e-5 w 1S (918 + 919) ==="); rule('xch', 'H919x')
pr("=== H919m: |thps|, |thch| <= 0,05 rad przy cps, cch >= 0,5 (1S, 919) ===")
okm = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        v = [NW[(sp, ch, 1, q, 'k10')] for q in (10, 30, 100) if (sp, ch, 1, q, 'k10') in NW]
        okm[ch] = len(v) == 3 and all(abs(r['thps']) <= 0.05 and abs(r['thch']) <= 0.05 and r['cps'] >= 0.5 and r['cch'] >= 0.5 for r in v)
        pr(f"  {sp} {ch:3s}: " + '; '.join(f"q{q} thps {r['thps']:+.4f} (c {r['cps']:.3f}) thch {r['thch']:+.4f} (c {r['cch']:.3f})" for q, r in zip((10, 30, 100), v)) + f" {'T' if okm[ch] else 'N'}")
pr("H919m: " + ', '.join(f"{c} {'T' if okm[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okm[c] for c in CH['H']) else 'NIE'}")
pr("=== H919t: bilans L na cykl |Nps + Nch + N_LL + N_ret - dL| <= 0,1 max(|Nps|, |Nch|, |N_LL|) (1S, 919); 2S i Ps raport ===")
okt = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        g = True
        for n, kt, qs in ((1, 'k10', (10, 30, 100)), (2, 'k40', (10,))):
            for q in qs:
                r = NW.get((sp, ch, n, q, kt))
                if r is None: g = g and n != 1; continue
                s = r['Nps'] + r['Nch'] + r['NLL'] + r['Nret']; sc = max(abs(r['Nps']), abs(r['Nch']), abs(r['NLL'])); ok = abs(s - r['dL']) <= 0.1 * sc
                if n == 1: g &= ok
                pr(f"  {sp} {ch:3s} n{n} q{q:3d}: Nps {r['Nps']:+.3e} Nch {r['Nch']:+.3e} N_LL {r['NLL']:+.3e} N_ret {r['Nret']:+.3e} suma {s:+.3e} dL {r['dL']:+.3e}"
                   f" reszta {s - r['dL']:+.2e} ({'T' if ok else 'N'})")
        okt[ch] = g
pr("H919t: " + ', '.join(f"{c} {'T' if okt[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okt[c] for c in CH['H']) else 'NIE'}")
pr("=== RAPORT: granice po k (archiwum 918, liniowo k -> 0) i q -> 0 (liniowo) dla psi y, chi x, J - n, L - 1/2 (1S i 2S) ===")
KV = {'k05': .5, 'k10': 1., 'k20': 2., 'k40': 4., 'k80': 8.}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n, kts in ((1, ('k05', 'k10', 'k20')), (2, ('k20', 'k40', 'k80'))):
            out = []
            for key in ('yps', 'xps', 'xch', 'J', 'L'):
                z = [np.polyfit([KV[k] for k in kts], [AR[(sp, ch, n, q, k)][key] for k in kts], 1)[1] for q in (10, 30, 100)]
                out.append(f"{key} q10/30/100 " + '/'.join(f"{x:+.2e}" for x in z) + f" -> q0 {np.polyfit((10, 30, 100), z, 1)[1]:+.2e}")
            pr(f"  {sp} {ch:3s} n{n}: " + ' | '.join(out))
