# 901 POST HOC (po wynikach): skad przesuw J_phi i odstep L od l + 1/2 -- energia Keplera (MODE 0) poczatek / koniec, skala z q i z k
import glob, os, numpy as np
def load(p):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
print('nazwa                      dE/|E| (kon. 20 % - pierwszy cykl)   J-n      J_r-1/2    L-L_cel   L-(J-J_r)   STOP')
for p in sorted(glob.glob('out/runs/*.txt')):
    nm = os.path.basename(p)[:-4]
    if '_Z_' not in nm: continue
    h, c, st = load(p); n = int(nm.split('_')[3][1:]); m = max(1, len(c['k']) // 5)
    E0 = c['E'][0]; Ek = c['E'][-m:].mean(); J = c['J_tot'][-m:].mean() - 0.0; Jr = c['Jr'][-m:].mean(); L = c['L'][-m:].mean()
    Lt = min([0.5, 1.5, 2.5][:n], key=lambda x: abs(x - L))
    print(f"{nm:26s} {(Ek - E0) / abs(E0):+.3e}   {J - n:+.2e} {Jr - 0.5 - round(Jr - 0.5):+.2e} {L - Lt:+.2e} {L - (J - Jr):+.2e}  {st or ''}")
print()
print('LIBRACJA L wokol l + 1/2 (ostatnie 50 % cykli, wszystkie biegi bez STOP z |sr L - L_cel| < 0,05): sr, min, max, polowa rozpietosci, L + J_r')
print('  oraz energia: dE/|E| po 10 % i po 50 % czasu (krok przy wychwycie czy dryf?)')
for p in sorted(glob.glob('out/runs/*.txt')):
    nm = os.path.basename(p)[:-4]; h, c, st = load(p)
    if st: continue
    n = int(nm.split('_')[3][1:]); N = len(c['k']); L = c['L'][N // 2:]; Jr = c['Jr'][N // 2:]; m = L.mean()
    Lt = min([0.5, 1.5, 2.5][:n], key=lambda x: abs(x - m))
    if abs(m - Lt) > 0.05: continue
    E = c['E']; E0 = E[0]
    print(f"  {nm:26s} sr {m:.5f} min {L.min():.5f} max {L.max():.5f} pol.rozp {(L.max() - L.min()) / 2:.4f} | L+J_r {np.mean(L + Jr):.5f} +- {np.std(L + Jr):.1e} | dE/|E| 10 % {(E[N // 10] - E0) / abs(E0):+.2e} 50 % {(E[N // 2] - E0) / abs(E0):+.2e} kon {(E[-1] - E0) / abs(E0):+.2e}")
print()
print('TEST KROKU (H 0,005 / 0,0025 / 0,00125; wodor Z n 1 e 0,8 q 3000, TEND 8000, wydruki out/hh): dE/|E| -4,324e-4 / -4,319e-4 / -4,315e-4,')
print('  J - 1 -2,21e-4 / -2,20e-4 / -2,20e-4 -- przesuw energii NIE jest bledem kroku.')
