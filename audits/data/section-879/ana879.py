# Audit 879: locks n = 1, 2 at wide field -- verdicts H879c, g, o, w, e, r + report -> out/ana879.txt.  Written after prereg879.txt and the launch, before any result.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HZ = 6.579683920502e9   # hartree / h in MHz (CODATA 2018)
HC = 1239.84198433      # eV nm
EVH = 27.211386245988   # eV per hartree
REF = {'H': 2466061413.187, 'P': 1233607216.4}   # 1S-2S: Parthey 2011, Fee 1993
def load(p):
    hdr = {}; rows = []; stop = False
    for ln in open(p):
        if ln.startswith('# 871'):
            t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    return hdr, (np.array(rows) if rows else np.zeros((0, 13))), stop
def summ(p):
    name = os.path.basename(p)[:-4]; hdr, q, stop = load(p); n = len(q)
    N0, e, w = hdr['N0'], hdr['E0'], hdr['W']; mu = hdr['M1'] * hdr['M2'] / (hdr['M1'] + hdr['M2']); a = N0 ** 2 / mu; nn = round(N0)
    ch = {(-0.5, 0.5): 'F0', (0.5, 0.5): 'F1'}.get((hdr['MS1'], hdr['MS2']), '-'); sp = 'H' if hdr['M1'] > 2 else 'Ps'
    if sp == 'Ps' and ch != '-': ch = {'F0': 'p-Ps', 'F1': 'o-Ps'}[ch]
    r = dict(name=name, sp=sp, ch=ch, n=nn, N0=N0, e=e, w=w, dx=hdr['DX'], kappa=hdr['KAPPA'], wa=w / a, q=w / (a * (1 - e)), cyc=n, stop=stop)
    if n < 10: r.update(ok=False, cls='SPADA' if stop else '?', lock=False); return r
    k0 = int(0.8 * n); L0 = q[0, 4]; Lk = q[k0:, 4].mean(); J = q[k0:, 2].mean()
    drift = abs(q[int(0.9 * n):, 2].mean() - q[int(0.7 * n):k0, 2].mean()); fin = bool(np.all(np.isfinite(q))) and not stop
    rat = Lk / L0; cls = 'SPADA' if (stop or rat < 0.2) else ('TRZYMA' if rat > 0.8 else 'POSREDNIE')
    lock = fin and drift < 0.002 and abs(J - nn) < 0.005
    cap = np.where(np.abs(q[:, 2] - nn) < 0.005)[0]; tcap = q[cap[0], 1] if len(cap) else float('nan')
    r.update(ok=True, L0=L0, Lk=Lk, rat=rat, rmin=q[:, 9].min(), J=J, drift=drift, lock=lock, cls=cls, tcap=tcap,
             A0=q[0, 3], Ak=q[-1, 3], E0=q[0, 6], Ek=q[-1, 6], Ekm=q[k0:, 6].mean(), Ekstd=q[k0:, 6].std(), tend=q[-1, 1])
    return r
def row(r):
    if not r['ok']: return f"  {r['name']:9s} {r['sp']:2s} {r['ch']:5s} cykli {r['cyc']} -- {r['cls']}"
    return (f"  {r['name']:9s} {r['sp']:2s} {r['ch']:5s} n {r['n']} e {r['e']:.2f} w {r['w']:.2f} dx {r['dx']:.2f} w/a {r['wa']:.2f} q {r['q']:6.2f} obiegi {r['cyc']:5d}"
            f"  L0 {r['L0']:.4f} L_k/L0 {r['rat']:.4f} rmin {r['rmin']:.4f} J {r['J']:.6f} dryf {r['drift']:.1e} LOCK {'T' if r['lock'] else 'N'}"
            f"  t_wych {r['tcap']:.0f}  {r['cls']}{'  STOP' if r['stop'] else ''}")
R = {os.path.basename(p)[:-4]: summ(p) for p in sorted(glob.glob(os.path.join(O, '*.txt')))}
pr("=== wszystkie biegi 879 ==="); [pr(row(r)) for r in R.values()]
good = lambda r: r['ok'] and r['cls'] == 'TRZYMA' and r['lock']
k = R['K']; dl, da, de = abs(k['Lk'] / k['L0'] - 1), abs(k['Ak'] / k['A0'] - 1), abs(k['Ek'] / k['E0'] - 1)
pr(f"H879c (kappa 0: L {dl:.1e}, A {da:.1e}, E {de:.1e} < 1e-6): {'TAK' if dl < 1e-6 and da < 1e-6 and de < 1e-6 and not k['stop'] else 'NIE'}")
d, e = R['D'], R['E_H1_F0']; okg = d['ok'] and e['ok'] and d['cls'] == e['cls'] and d['lock'] == e['lock'] and abs(d['J'] - e['J']) < 1e-4
pr(f"H879g (D {d['cls']} LOCK {d.get('lock')} J {d.get('J', float('nan')):.6f} wobec E_H1_F0 {e['cls']} LOCK {e.get('lock')} J {e.get('J', float('nan')):.6f}; "
   f"|dJ| {abs(d.get('J', 0) - e.get('J', 0)):.1e} < 1e-4): {'TAK' if okg else 'NIE'}")
def arm(pre, label):
    sub = [r for x, r in R.items() if x.startswith(pre + '_')]; ok = True
    for ch in ('F0', 'F1', 'p-Ps', 'o-Ps'):
        s = [r for r in sub if r['ch'] == ch]; g = sum(good(r) for r in s); ok &= g == len(s) == 2
        pr(f"  {pre} {ch:5s}: TRZYMA i LOCK {g}/{len(s)}  {[(r['name'], r['cls'], 'LOCK' if r['lock'] else '-') for r in s]}")
    pr(f"{label}: {'TAK' if ok else 'NIE'}"); return ok
oko = arm('O', "H879o (GLOWNA; kolowe w 2,0 / 4,0: TRZYMA i LOCK 8/8)")
okw = arm('W', "H879w (kolowe w 1,8 / 3,6: TRZYMA i LOCK 8/8)")
oke = arm('E', "H879e (e 0,85: TRZYMA i LOCK 8/8)")
Rr = [r for x, r in R.items() if x.startswith('R_')]; okr = True
for ch in ('F0', 'F1', 'p-Ps', 'o-Ps'):
    s1 = [r for r in Rr if r['ch'] == ch and r['n'] == 1]; s2 = [r for r in Rr if r['ch'] == ch and r['n'] == 2]
    a1 = all(r['cls'] == 'SPADA' for r in s1) and len(s1) == 1; a2 = all(good(r) for r in s2) and len(s2) == 1; okr &= a1 and a2
    pr(f"  R {ch:5s}: n = 1 {[r['cls'] for r in s1]} (SPADA?) {'T' if a1 else 'N'}; n = 2 {[(r['cls'], 'LOCK' if r['lock'] else '-') for r in s2]} {'T' if a2 else 'N'}")
pr(f"H879r (e 0,95: n = 1 SPADA 4/4 i n = 2 TRZYMA i LOCK 4/4): {'TAK' if okr else 'NIE'}")
pr("=== RAPORT (bez reguly) ===")
pr("czas wychwytu (t pierwszego |J - n| < 0,005; 874 przy w 0,5-1,6: t 5 400-10 300):")
for r in R.values():
    if r['ok']: pr(f"  {r['name']:9s} t_wych {r['tcap']:.0f}  (Gamma t {1e-3 * r['tcap']:.1f})")
pr("1S-2S z blokad kolowych (E_k srednia ostatnich 20 %; n = 2 - n = 1, ten sam kanal i w):")
lines = {}
for pre in ('O', 'W'):
    for sp, chs in (('H', ('F0', 'F1')), ('P', ('pPs', 'oPs'))):
        for ch in chs:
            r1, r2 = R.get(f"{pre}_{sp}1_{ch}"), R.get(f"{pre}_{sp}2_{ch}")
            if not (r1 and r2 and good(r1) and good(r2)): pr(f"  {pre} {sp} {ch}: brak (n = 1 lub 2 bez LOCK)"); continue
            dE = r2['Ekm'] - r1['Ekm']; f = dE * HZ; ref = REF[sp]; rel = f / ref - 1; ueV = (f - ref) * 1e6 * 4.135667696e-15 * 1e6
            ev = dE * EVH; nm = HC / ev; lines[(pre, sp, ch)] = f
            pr(f"  {pre} {sp} {ch:3s}: {f:,.1f} MHz = {nm:.4f} nm = {ev:.6f} eV; wzgl. {rel:+.3e} = {ueV:+.1f} ueV (E_k std n1 {r1['Ekstd']:.1e}, n2 {r2['Ekstd']:.1e})".replace(',', ' '))
    for sp, a, b in (('H', 'F1', 'F0'), ('P', 'oPs', 'pPs')):
        if (pre, sp, a) in lines and (pre, sp, b) in lines:
            df = lines[(pre, sp, a)] - lines[(pre, sp, b)]; pr(f"  {pre} {sp} {a} - {b}: {df:+.3f} MHz = {df * 1e6 * 4.135667696e-15 * 1e6:+.3f} ueV")
