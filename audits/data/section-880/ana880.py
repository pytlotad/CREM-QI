# Audit 880: prospective lock confirmation on the total phase J_phi, C 137 -- verdicts H880c, s, o, u, e, r, t + report -> out/ana880.txt.
# Written after prereg880.txt and the launch, before any result.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HZ = 6.579683920502e9; HC = 1239.84198433; EVH = 27.211386245988; HEV = 4.135667696e-15
REF = {'H': 2466061413.187, 'Ps': 1233607216.4}; HFS = -(1420.405751768 - 177.55683)   # Parthey 2011, Fee 1993; Hellwig 1970, Kolachevsky 2009
SP10 = {'O_H1_F0': 0.00248, 'O_H1_F1': 0.00248, 'O_H2_F0': 0.00062, 'O_H2_F1': 0.00062, 'O_P1_oPs': 0.003724, 'O_P2_oPs': 0.000938}   # 879, C 10
def load(p):
    hdr = {}; rows = []; stop = False
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    return hdr, (np.array(rows) if rows else np.zeros((0, 13))), stop
def summ(p):
    name = os.path.basename(p)[:-4]; h, q, stop = load(p); n = len(q); nn = round(h['N0']); sp = 'H' if h['M1'] > 2 else 'Ps'
    ch = {(-0.5, 0.5): 'F0', (0.5, 0.5): 'F1'}.get((h['MS1'], h['MS2']), '-')
    if sp == 'Ps' and ch != '-': ch = {'F0': 'p-Ps', 'F1': 'o-Ps'}[ch]
    r = dict(name=name, sp=sp, ch=ch, n=nn, N0=h['N0'], e=h['E0'], w=h['W'], C=h['C'], cyc=n, stop=stop)
    if n < 10: r.update(ok=False, cls='SPADA' if stop else '?', lock=False); return r
    Jp = q[:, 2] - (h['MS1'] * q[:, 7] + h['MS2'] * q[:, 8]) / (2 * math.pi); k0 = int(0.8 * n)
    J = Jp[k0:].mean(); dr = abs(Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean()); L0 = q[0, 4]; rat = q[k0:, 4].mean() / L0
    cls = 'SPADA' if (stop or rat < 0.2) else ('TRZYMA' if rat > 0.8 else 'POSREDNIE'); fin = bool(np.all(np.isfinite(q))) and not stop
    lock = fin and cls == 'TRZYMA' and dr < 0.002 and abs(J - nn) < 0.005
    cap = np.where(np.abs(Jp - nn) < 0.005)[0]; tc = q[cap[0], 1] if len(cap) else float('nan')
    r.update(ok=True, L0=L0, rat=rat, rmin=q[:, 9].min(), Jorb=q[k0:, 2].mean(), spin=(q[k0:, 2] - Jp[k0:]).mean(), Jp=J, dr=dr, cls=cls, lock=lock, tc=tc,
             A0=q[0, 3], Ak=q[-1, 3], E0=q[0, 6], Ek=q[-1, 6], Ekm=q[k0:, 6].mean(), tend=q[-1, 1])
    return r
def row(r):
    if not r['ok']: return f"  {r['name']:9s} {r['sp']:2s} {r['ch']:5s} cykli {r['cyc']} -- {r['cls']}"
    return (f"  {r['name']:9s} {r['sp']:2s} {r['ch']:5s} n {r['n']} e {r['e']:.2f} N0 {r['N0']:.2f} obiegi {r['cyc']:6d} L0 {r['L0']:.4f} L_k/L0 {r['rat']:.4f} rmin {r['rmin']:.4f}"
            f"  J {r['Jorb']:.6f} spin {r['spin']:+.3e} J_phi {r['Jp']:.6f} dryf {r['dr']:.1e} LOCK_phi {'T' if r['lock'] else 'N'}  t_wych {r['tc']:.0f}  {r['cls']}{'  STOP' if r['stop'] else ''}")
R = {os.path.basename(p)[:-4]: summ(p) for p in sorted(glob.glob(os.path.join(O, '*.txt')))}
pr("=== wszystkie biegi 880 ==="); [pr(row(r)) for r in R.values()]
k = R['K']; dl, da, de = abs(k['rat'] - 1), abs(k['Ak'] / k['A0'] - 1), abs(k['Ek'] / k['E0'] - 1)
pr(f"H880c (kappa 0: L {dl:.1e}, A {da:.1e}, E {de:.1e} < 1e-6): {'TAK' if dl < 1e-6 and da < 1e-6 and de < 1e-6 and not k['stop'] else 'NIE'}")
oks = True
for nm, v in SP10.items():
    r = R[nm]; exp = v / 187.7; dev = r['spin'] / exp - 1; g = abs(dev) < 0.10; oks &= g
    pr(f"  {nm}: spin_k {r['spin']:+.4e} wobec {exp:.4e} (C 10 / 187,7): {dev:+.3f} {'T' if g else 'N'}")
for nm in ('O_P1_pPs', 'O_P2_pPs'):
    r = R[nm]; g = abs(r['spin']) < 1e-9; oks &= g; pr(f"  {nm}: |spin_k| {abs(r['spin']):.1e} < 1e-9 {'T' if g else 'N'}")
pr(f"H880s (skala spinu 1 / c^2, 8/8): {'TAK' if oks else 'NIE'}")
def arm(pre, label):
    ok = True
    for ch in ('F0', 'F1', 'p-Ps', 'o-Ps'):
        s = [r for x, r in R.items() if x.startswith(pre + '_') and r['ch'] == ch]; g = sum(r['lock'] for r in s); ok &= g == len(s) == 2
        pr(f"  {pre} {ch:5s}: LOCK_phi {g}/{len(s)}  {[(r['name'], r['cls'], 'T' if r['lock'] else 'N') for r in s]}")
    pr(f"{label}: {'TAK' if ok else 'NIE'}"); return ok
arm('O', "H880o (GLOWNA; kolowe od gory: LOCK_phi 8/8)"); arm('U', "H880u (kolowe od dolu: LOCK_phi 8/8)"); arm('E', "H880e (e 0,85: LOCK_phi 8/8)")
okr = True
for ch in ('F0', 'F1', 'p-Ps', 'o-Ps'):
    s1 = [r for x, r in R.items() if x.startswith('R_') and r['ch'] == ch and r['n'] == 1]; s2 = [r for x, r in R.items() if x.startswith('R_') and r['ch'] == ch and r['n'] == 2]
    a1 = len(s1) == 1 and s1[0]['cls'] == 'TRZYMA'; a2 = len(s2) == 1 and s2[0]['lock']; okr &= a1 and a2
    pr(f"  R {ch:5s}: n = 1 {s1[0]['cls']} (LOCK_phi {'T' if s1[0]['lock'] else 'N'}, bez reguly) {'T' if a1 else 'N'}; n = 2 LOCK_phi {'T' if a2 else 'N'}")
pr(f"H880r (e 0,95: n = 1 TRZYMA 4/4, n = 2 LOCK_phi 4/4): {'TAK' if okr else 'NIE'}")
okt = True
for nm, lo, hi in (('O_H1_F0', 2e4, 6e4), ('O_H1_F1', 2e4, 6e4), ('O_P1_pPs', 1e4, 4e4), ('O_P1_oPs', 1e4, 4e4)):
    t = R[nm]['tc']; g = lo <= t <= hi; okt &= g; pr(f"  {nm}: t_wych {t:.0f} w [{lo:.0f}, {hi:.0f}] {'T' if g else 'N'}")
pr(f"H880t (czas wychwytu): {'TAK' if okt else 'NIE'}")
pr("=== RAPORT (bez reguly) ===")
pr("czas wychwytu (t pierwszego |J_phi - n| < 0,005):"); [pr(f"  {r['name']:9s} {r['tc']:.0f}") for r in R.values() if r['ok']]
pr("O wobec U (ta sama blokada?):")
for x in [x for x in R if x.startswith('O_')]:
    a, b = R[x], R['U' + x[1:]]; pr(f"  {x[2:]:7s}: |dJ_phi| {abs(a['Jp'] - b['Jp']):.2e}  |dE_k| {abs(a['Ekm'] - b['Ekm']):.2e}  (E_k O {a['Ekm']:.10f})")
pr("1S-2S = (E_k(n = 2) - E_k(n = 1)) / h, C 137 bez przeskalowania:"); f = {}
for pre in ('O', 'U'):
    for sp, s, chs in (('H', 'H', ('F0', 'F1')), ('P', 'Ps', ('pPs', 'oPs'))):
        for ch in chs:
            r1, r2 = R[f"{pre}_{sp}1_{ch}"], R[f"{pre}_{sp}2_{ch}"]
            if not (r1['lock'] and r2['lock']): pr(f"  {pre} {s} {ch}: brak (bez LOCK_phi)"); continue
            dE = r2['Ekm'] - r1['Ekm']; v = dE * HZ; f[(pre, ch)] = v; ref = REF[s]
            pr(f"  {pre} {s:2s} {ch:3s}: {v:,.1f} MHz = {HC / (dE * EVH):.4f} nm = {dE * EVH:.6f} eV; wzgl. {v / ref - 1:+.3e} = {(v - ref) * 1e6 * HEV * 1e6:+.1f} ueV".replace(',', ' '))
    if (pre, 'F1') in f and (pre, 'F0') in f:
        d = f[(pre, 'F1')] - f[(pre, 'F0')]; pr(f"  {pre} wodor F = 1 - F = 0: {d:+.2f} MHz = {d * 1e6 * HEV * 1e6:+.3f} ueV (pomiar {HFS:+.2f} MHz = {HFS * 1e6 * HEV * 1e6:+.3f} ueV; stosunek {d / HFS:.3f})")
    if (pre, 'oPs') in f and (pre, 'pPs') in f:
        d = f[(pre, 'oPs')] - f[(pre, 'pPs')]; pr(f"  {pre} o-Ps - p-Ps: {d:+.2f} MHz = {d * 1e6 * HEV * 1e6:+.3f} ueV (bez odniesienia pomiarowego)")
