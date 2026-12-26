# Audit 1360: contact density rho = 1/(2 L_kep) on the 1S torus captured in 1357 (Ps o / p, Langer ellipse) and 1335 L95 (circle L = 1); L_kep from rmin / rmax
# of each cycle (Kepler orbit), mean over the last 20 % of cycles; lifetimes tau = tau_engine(rho = 1) / rho.  Rules K1-K3 (prereg1360.txt).
# python3 -B ana1360.py -> out/ana1360.txt.  ENV NOWRITE.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
SRC = [('1357', os.path.join(DD, '..', 'section-1357', 'runs', 'runs1357.tar.xz'), ['E_Ps_o', 'E_Ps_p', 'E_H_F0', 'E_H_F1']),
       ('1335', os.path.join(DD, '..', 'section-1335', 'runs', 'runs1335_Ps.tar.xz'), ['L95_Ps_o', 'L95_Ps_p']),
       ('1335', os.path.join(DD, '..', 'section-1335', 'runs', 'runs1335_H.tar.xz'), ['L95_H_F0', 'L95_H_F1'])]
TAU = {'p': (125.161446, 125.142349, 0.026623, 'ps'), 'o': (142.045709, 142.037384, 0.025836, 'ns')}
RES = {}; ok = True
for aud, path, names in SRC:
    with tarfile.open(path) as tf:
        for nm in names:
            try: ls = tf.extractfile(f'runs/{nm}.txt').read().decode().splitlines()
            except KeyError: P(f'{nm}: brak pliku'); ok = False; continue
            h871 = [l for l in ls if l.startswith('# 871 ')][0].split(); M1 = float(h871[h871.index('M1') + 1]); M2 = float(h871[h871.index('M2') + 1]); mu = M1 * M2 / (M1 + M2)
            hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
            a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
            k0 = int(0.8 * len(a)); rmin, rmax, Lc = c('rmin')[k0:], c('rmax')[k0:], c('L')[k0:]
            Lk = np.sqrt(2 * mu * rmin * rmax / (rmin + rmax)); rho = 1 / (2 * Lk)
            end = any(l.startswith('# END') for l in ls); n = len(Lk)
            if not end or n < 100: ok = False
            RES[nm] = dict(mu=mu, Lk=float(Lk.mean()), Lc=float(Lc.mean()), rat=float((Lk / Lc).mean()), rho=float(rho.mean()), srho=float(rho.std()), n=n, end=end)
            s = RES[nm]
            P(f'{aud} {nm:9s} mu {mu:.9f} cykle(20 %) {n} END {end}: L_kep {s["Lk"]:.6f} L_kol {s["Lc"]:.6f} L_kep/L_kol {s["rat"]:.6f} rho {s["rho"]:.6f} (odch. std {s["srho"]:.1e})')
nr = '' if ok else ' (NIEROZSTRZYGNIETA)'
k1 = all(abs(RES[k]['rho'] - 1) <= 1e-3 for k in ('E_Ps_o', 'E_Ps_p'))
k2 = len(RES) == 8 and all(abs(s['rat'] - 1) <= 1e-3 for s in RES.values())
k3 = all(abs(RES[k]['rho'] - .5) <= 1e-3 for k in ('L95_Ps_o', 'L95_Ps_p'))
P(f'K1 (GLOWNA): {"TAK" if k1 else "NIE"}{nr} (Ps o i p na elipsie Langera 1357: |rho - 1| <= 1e-3)')
P(f'K2: {"TAK" if k2 else "NIE"}{nr} (8 biegow: |L_kep / L_kol - 1| <= 1e-3)')
P(f'K3: {"TAK" if k3 else "NIE"}{nr} (Ps o i p na kole 1335 L95: |rho - 1/2| <= 1e-3)')
P('RAPORT (nie werdykt): czasy zycia tau = tau_silnik(rho = 1) / rho wobec pomiarow')
for ch, lab in (('p', 'p-Ps (Al-Ramadhan, Gidley 1994)'), ('o', 'o-Ps (Vallery i in. 2003)')):
    t1, tm, sm, u = TAU[ch]
    for nm, tor in ((f'E_Ps_{ch}', 'elipsa Langera'), (f'L95_Ps_{ch}', 'kolo L = 1')):
        t = t1 / RES[nm]['rho']; P(f'  {lab:34s} {tor:15s} rho {RES[nm]["rho"]:.6f}: tau {t:.6f} {u}, pomiar {tm:.6f}({sm:.6f}) {u}, roznica {t - tm:+.6f} {u}, z {(t - tm) / sm:+.2f}')
P('RAPORT (nie werdykt): wodor (nie anihiluje) -- rho skaluje kontakt Fermiego 1S')
for nm in ('L95_H_F0', 'L95_H_F1', 'E_H_F0', 'E_H_F1'): P(f'  {nm:9s} rho {RES[nm]["rho"]:.6f}')
P('kanaly: p-Ps, o-Ps; wodor F = 0, F = 1 -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1360.txt'), 'w').write('\n'.join(OUT) + '\n')
