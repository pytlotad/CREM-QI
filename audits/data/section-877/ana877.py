# Audit 877: verdicts H877c, r, p, f, q, k, t + report (2 -> 1 time, 1S-2S) -> out/ana877.txt.  Written after prereg877.txt and the launch,
# before any result.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
GAM = 1e-3; EH = 6579683920.502; CL = 299792458.0; HEV = 4.135667696e-15; AUT = 2.4188843265857e-17
def load(p):
    hdr = {}; rows = []; stop = False
    for ln in open(p):
        if ln.startswith('# 871'):
            t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    return hdr, np.array(rows) if rows else np.zeros((0, 15)), stop
def summ(p):
    nm = os.path.basename(p)[:-4]; hdr, q, stop = load(p); c = hdr['C']; mu = hdr['M1'] * hdr['M2'] / (hdr['M1'] + hdr['M2']); n = round(hdr['N0'])
    r = dict(name=nm, g=nm.split('_')[0], sp='H' if hdr['M1'] > 2 else 'Ps', n=n, c=c, stop=stop, ncyc=len(q))
    if len(q) < 10: r.update(ok=False, cls='PEKA' if stop else '?'); return r
    h = q[len(q) // 2:] if not stop else q; k = np.arange(len(h)); s = np.polyfit(k, h[:, 2], 1)[0]; Jl = h[:, 2].mean()
    s0 = -4 * math.pi / (3 * c ** 3 * Jl ** 2); k0 = int(0.8 * len(q)); tail = q[k0:]; Jk = tail[:, 2].mean()
    Tc = np.diff(q[:, 1])[k0 - 1:]; rm = 0.5 * (tail[:, 9] + tail[:, 10]); PLT = (2 / (3 * c ** 3)) * Tc / (mu ** 2 * rm ** 4)
    Erad = -tail[:, 14]; Wg = tail[:, 13]; Tm = Tc.mean(); b = 2 * GAM * Tm; Rp = b * b / (b * b + 4 * math.pi ** 2)
    surv = (not stop) and abs(Jk - n) < 0.005 and abs(s) < 0.1 * abs(s0); cls = 'PRZETRWA' if surv else ('PEKA' if stop or abs(Jk - n) >= 0.005 else 'POSREDNIE')
    r.update(ok=True, s=s, s0=s0, Jk=Jk, Jl=Jl, cls=cls, wg=(Wg / PLT).mean(), er=(Erad / PLT).mean(), Rp=Rp, Tm=Tm, Ek=tail[:, 6].mean(), mu=mu)
    return r
R = {os.path.basename(p)[:-4]: summ(p) for p in sorted(glob.glob(os.path.join(O, '*.txt'))) if not os.path.basename(p).startswith(('C', 'PH_'))}
pr("=== biegi 877 ===")
for k, r in R.items():
    if not r['ok']: pr(f"  {k:10s} {r['sp']:2s} n {r['n']} c {r['c']:.1f} cykli {r['ncyc']} {r['cls']}"); continue
    pr(f"  {k:10s} {r['sp']:2s} n {r['n']} c {r['c']:7.3f} cykli {r['ncyc']:5d}  J_k {r['Jk']:.6f}  s {r['s']:+.3e}  s/s0 {r['s'] / r['s0']:+.4e}  "
       f"W_g/(P_L T) {r['wg']:+.4e}  E_rad/(P_L T) {r['er']:.4e}  R_p {r['Rp']:.3e}  E_rad/(P_L T R_p) {r['er'] / r['Rp']:.4f}  {r['cls']}{'  STOP' if r['stop'] else ''}")
lg = open(os.path.join(D, 'out', 'runs877.log')).read(); okc = 'C1 IDENT' in lg and 'C2 IDENT' in lg
pr(f"H877c (RR=0 = local876 bajt w bajt): {'TAK' if okc else 'NIE'}")
G = lambda g: [r for r in R.values() if r['g'] == g]
okr = all(r['ok'] and 0.9 <= r['s'] / r['s0'] <= 1.1 for r in G('R')) and len(G('R')) == 4
pr(f"H877r (R: s/s0 w [0,9; 1,1] -> {[round(r['s'] / r['s0'], 4) if r['ok'] else None for r in G('R')]}): {'TAK' if okr else 'NIE'}")
okp = all(r['ok'] and r['cls'] == 'PRZETRWA' and 0.8 <= r['wg'] <= 1.2 for r in G('P')) and len(G('P')) == 4
pr(f"H877p (P: PRZETRWA i W_g/(P_L T) w [0,8; 1,2] -> {[(r['cls'], round(r['wg'], 4)) if r['ok'] else r['cls'] for r in G('P')]}): {'TAK' if okp else 'NIE'}")
okf = True
for ch in ('F0', 'F1', 'pPs', 'oPs'):
    sub = [r for r in G('F') if r['name'].endswith('_' + ch)]; g = sum(r['ok'] and r['cls'] == 'PRZETRWA' and abs(r['wg']) < 1e-2 for r in sub)
    pr(f"  F {ch}: PRZETRWA i |W_g|/(P_L T) < 1e-2 {g}/{len(sub)}"); okf &= g == 2
pr(f"H877f (GLOWNA): {'TAK' if okf else 'NIE'}")
okq = all(r['ok'] and 0.5 <= r['er'] / r['Rp'] <= 2 for r in G('F')) and len(G('F')) == 8
pr(f"H877q (F: E_rad/(P_L T R_p) w [0,5; 2] -> {[round(r['er'] / r['Rp'], 4) if r['ok'] else None for r in G('F')]}): {'TAK' if okq else 'NIE'}")
okk = sum(r['ok'] and r['cls'] == 'PRZETRWA' for r in G('Fk')) == 4
pr(f"H877k (Fk c 10: PRZETRWA 4/4 -> {[r['cls'] for r in G('Fk')]}): {'TAK' if okk else 'NIE'}")
tt = []
for r in G('T'):
    q = r['s'] / (r['Rp'] * r['s0']) if r['ok'] else float('nan'); pr(f"  T {r['name']}: s / (R_p s0) {q:.4f}{'  (n = 1 tylko raport)' if r['n'] == 1 else ''}")
    if r['n'] == 2: tt.append(0.5 <= q <= 2)
pr(f"H877t (n = 2, 2/2): {'TAK' if len(tt) == 2 and all(tt) else 'NIE'}")
pr("=== RAPORT ===")
mu = MH = 1836.15267343 / 1837.15267343; c = 137.035999084; ns = np.linspace(1, 2, 20001)
rate = lambda n: (lambda T: (lambda b: b * b / (b * b + 4 * math.pi ** 2))(2 * GAM * T))(2 * math.pi * n ** 3 / mu) * 2 * mu / (3 * c ** 3 * n ** 5)
tcl = 15.75 * c ** 3 / mu; tf = np.trapezoid(1 / np.array([rate(n) for n in ns]), ns)
pr(f"  wodor 2 -> 1 bez pola, reakcja od czastki: {tcl:.4e} j.a. = {tcl * AUT * 1e9:.3f} ns; reakcja od pola R_p: {tf:.4e} j.a. = {tf * AUT:.4e} s; QM tau(2P) 1,596 ns")
for k in ('F_H2_F0', 'F_H2_F1', 'F_P2_pPs', 'F_P2_oPs'):
    r = R.get(k)
    if r and r['ok']: pr(f"  {k}: s = {r['s']:+.3e} na obieg (T {r['Tm']:.3f}) -> {'brak przejscia (s >= 0)' if r['s'] >= 0 else f'czas do n = 1 ~ {1 / abs(r["s"]) * r["Tm"] * AUT:.3e} s'}")
for a, b, ref, lab in (('F_H1_F0', 'F_H2_F0', 2466061413.187, 'wodor F = 0'), ('F_H1_F1', 'F_H2_F1', 2466061413.187, 'wodor F = 1'),
                       ('F_P1_pPs', 'F_P2_pPs', 1233607216.4, 'p-Ps'), ('F_P1_oPs', 'F_P2_oPs', 1233607216.4, 'o-Ps')):
    if R[a]['ok'] and R[b]['ok']:
        f = (R[b]['Ek'] - R[a]['Ek']) * EH; d = f / ref - 1
        pr(f"  1S-2S {lab}: {f:.1f} MHz = {CL / (f * 1e6) * 1e9:.4f} nm = {HEV * f * 1e6:.6f} eV; odchylka {d:+.3e} = {HEV * (f - ref) * 1e6 * 1e6:+.1f} ueV")
