# Audit 903: rules H903e, w, g, m, r, l (pre-registered in prereg903.txt); H903b checked before the runs (recorded in UZUPELNIENIE).
import glob, os, numpy as np
HA_MEV = 27.211386245988e3
def load(p):
    E0 = None; rows = []; cols = None; stop = None
    for ln in open(p):
        if ln.startswith('# 902 WDG'): E0 = float(ln.split()[-1])
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return E0, {c: q[:, i] for i, c in enumerate(cols)}, stop
R = {}
for p in sorted(glob.glob('out/runs/*.txt')):
    nm = os.path.basename(p)[:-4]; E0, c, st = load(p); tok = nm.split('_'); n = int(tok[3][1:])
    dE = c['E12'] - E0; res = dE - (c['Wps'] + c['Wch']); m = max(1, len(c['k']) // 5); Lm = c['L'][-m:].mean(); Lt = min([0.5, 1.5][:n], key=lambda x: abs(x - Lm))
    dk = dE[-1]; i0 = np.nonzero(dE < -0.1 * abs(dk))[0] if dk < 0 else []
    R[nm] = dict(arm=tok[0], sp=tok[1], ch=tok[2], n=n, par=tok[4], E0=E0, st=st, dE=dk, Wp=c['Wps'][-1], Wc=c['Wch'][-1], rmax=np.max(np.abs(res)),
                 dmax=np.max(np.abs(dE)), rel=dk / abs(E0), Lm=Lm, dL=Lm - Lt, Jk=c['J_tot'][-1] - n, Jr=c['Jr'][-1], t0=c['t'][i0[0]] if len(i0) else float('nan'))
def pr(*a): print(*a)
def g(nm): return R.get(nm)
pr(f"=== wszystkie biegi ({len(R)}) ===")
for nm, r in R.items():
    pr(f"  {nm:18s} dE {r['dE']:+.5e} ({r['rel']:+.3e} |E0|, {r['dE'] * HA_MEV:+.4f} meV) W_psi {r['Wp']:+.5e} W_chi {r['Wc']:+.1e} max|R| {r['rmax']:.1e}"
       f" | sr L {r['Lm']:.4f} ({r['dL']:+.4f}) J-n {r['Jk']:+.2e} J_r {r['Jr']:.4f} t_skok {r['t0']:.0f} {r['st'] or ''}")
pr("=== H903e: bilans max|R| <= 0,02 max|dE| + 1e-7 (biegi bez STOP) ===")
oke = True
for nm, r in R.items():
    if r['st']: continue
    ok = r['rmax'] <= 0.02 * r['dmax'] + 1e-7; oke &= ok
    if not ok: pr(f"  ZLE {nm}: max|R| {r['rmax']:.2e}, max|dE| {r['dmax']:.2e}")
pr(f"  max |R| {max(r['rmax'] for r in R.values() if not r['st']):.2e} Ha"); pr(f"H903e: {'TAK' if oke else 'NIE'}")
pr("=== H903w: biegi ze skokiem |W_psi - dE| <= 0,02 |dE| ===")
okw = True; nw = 0
for nm, r in R.items():
    if abs(r['rel']) < 1e-5: continue
    nw += 1; ok = abs(r['Wp'] - r['dE']) <= 0.02 * abs(r['dE']); okw &= ok
    if not ok: pr(f"  ZLE {nm}: W_psi {r['Wp']:+.3e}, dE {r['dE']:+.3e}")
pr(f"  biegi ze skokiem {nw}"); pr(f"H903w: {'TAK' if okw else 'NIE'}")
pr("=== H903g (GLOWNA G): sprzezenia stale, |dE(5e-4)| > |dE(1e-3)| > |dE(2e-3)| w kazdej serii bez STOP ===")
okg = True
for sp in ('H', 'P'):
    for n in (1, 2):
        rs = [g(f"G_{sp}_Z_n{n}_{t}") for t in ('g05', 'g10', 'g20')]
        if any(x is None or x['st'] for x in rs): okg = False; pr(f"  {sp} Z n{n}: STOP / brak -> N  [{', '.join((x['st'] or '-') if x else 'brak' for x in rs)}]"); continue
        a = [abs(x['dE']) for x in rs]; ok = a[0] > a[1] > a[2]; okg &= ok
        pr(f"  {sp} Z n{n}: |dE| {a[0]:.4e} / {a[1]:.4e} / {a[2]:.4e} Ha ({a[0] * HA_MEV:.3f} / {a[1] * HA_MEV:.3f} / {a[2] * HA_MEV:.3f} meV), wykladnik "
           f"{np.polyfit(np.log([5e-4, 1e-3, 2e-3]), np.log(a), 1)[0]:+.2f}, t_skok {rs[0]['t0']:.0f} / {rs[1]['t0']:.0f} / {rs[2]['t0']:.0f} {'T' if ok else 'N'}")
pr(f"H903g: {'TAK' if okg else 'NIE'}")
pr("=== H903m: skalowanie modelu KAPPA ~ Gamma^2, wykladnik |dE| ~ Gamma^a, ten sam znak w 4 seriach ===")
sg = []
for sp in ('H', 'P'):
    for n in (1, 2):
        rs = [g(f"M_{sp}_Z_n{n}_g05"), g(f"G_{sp}_Z_n{n}_g10"), g(f"M_{sp}_Z_n{n}_g20")]
        if any(x is None or x['st'] for x in rs): sg.append(0); pr(f"  {sp} Z n{n}: STOP / brak [{', '.join((x['st'] or '-') if x else 'brak' for x in rs)}]"); continue
        a = [abs(x['dE']) for x in rs]; e = np.polyfit(np.log([5e-4, 1e-3, 2e-3]), np.log(a), 1)[0]; sg.append(np.sign(e))
        pr(f"  {sp} Z n{n}: |dE| {a[0]:.4e} / {a[1]:.4e} / {a[2]:.4e} Ha, wykladnik a {e:+.2f}, sr L {rs[0]['Lm']:.4f} / {rs[1]['Lm']:.4f} / {rs[2]['Lm']:.4f}, t_skok {rs[0]['t0']:.0f} / {rs[1]['t0']:.0f} / {rs[2]['t0']:.0f}")
okm = all(x != 0 for x in sg) and len(set(sg)) == 1; pr(f"H903m: {'TAK' if okm else 'NIE'}")
pr("=== H903r (GLOWNA R): |dE(8000)| < |dE(0)|; w Z |dE(8000)| < |dE(2000)| < |dE(0)| ===")
okr = True
for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('Z', 'pPs', 'oPs'))):
    for ch in chs:
        for n in (1, 2):
            r0 = g(f"G_{sp}_Z_n{n}_g10") if ch == 'Z' else g(f"R_{sp}_{ch}_n{n}_r0"); r8 = g(f"R_{sp}_{ch}_n{n}_r8000"); r2 = g(f"R_{sp}_Z_n{n}_r2000") if ch == 'Z' else None
            if r0 is None or r8 is None or r0['st'] or r8['st'] or (ch == 'Z' and (r2 is None or r2['st'])): okr = False; pr(f"  {sp} {ch} n{n}: STOP / brak -> N"); continue
            ok = abs(r8['dE']) < abs(r0['dE']) and (ch != 'Z' or abs(r8['dE']) < abs(r2['dE']) < abs(r0['dE'])); okr &= ok
            pr(f"  {sp} {ch:3s} n{n}: dE KRAMP 0 {r0['dE'] * HA_MEV:+.4f} meV" + (f" / 2000 {r2['dE'] * HA_MEV:+.4f}" if r2 else '') + f" / 8000 {r8['dE'] * HA_MEV:+.4f} meV"
               f" (8000 / 0 = {r8['dE'] / r0['dE']:+.3f}), t_skok {r0['t0']:.0f}" + (f" / {r2['t0']:.0f}" if r2 else '') + f" / {r8['t0']:.0f} {'T' if ok else 'N'}")
pr(f"H903r: {'TAK' if okr else 'NIE'}")
pr("=== H903l: KRAMP 8000, sr L w 0,05 od l + 1/2 ===")
okl = True
for nm, r in R.items():
    if r['arm'] == 'R' and r['par'] == 'r8000':
        ok = (not r['st']) and abs(r['dL']) < 0.05; okl &= ok; pr(f"  {nm}: sr L {r['Lm']:.4f} ({r['dL']:+.4f}) {r['st'] or ''} {'T' if ok else 'N'}")
pr(f"H903l: {'TAK' if okl else 'NIE'}")
