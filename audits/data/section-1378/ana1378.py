# Audit 1378: survival of Ps (p-Ps, o-Ps) under the engine annihilation rule fed by the prototype's own contact density per cycle,
# rho(t) = 1 / (2 L_kep), L_kep from rmin / rmax of the cycle (1360; rho = 1 on the Langer 1S ellipse).  Gamma(t) = rho(t) / tau1, tau1 = engine
# lifetime at rho = 1 (p 125.161446 ps, o 142.045709 ns; 1360).  W(t) = exp(-int Gamma dt).  Offline from archives 1335 (L95 circle), 1357 (E),
# 1361 (W60 / W75 / W90), 1369 (W60 / W75 long); no runs, code unchanged.  Rules P1-P3 (prereg1378.txt).  python3 -B ana1378.py -> out/ana1378.txt.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
AU = 2.4188843265857e-17                       # s per atomic unit of time (CODATA 2018)
TAU = {'p': (125.161446e-12, 125.142349, 0.026623, 'ps', 1e12), 'o': (142.045709e-9, 142.037384, 0.025836, 'ns', 1e9)}   # engine rho=1; measurement (1360)
SRC = [('1335', 'section-1335/runs/runs1335_Ps.tar.xz', r'L95_(Ps_[op])\.txt$'), ('1357', 'section-1357/runs/runs1357.tar.xz', r'E_(Ps_[op])\.txt$'),
       ('1361', 'section-1361/runs/runs1361.tar.xz', r'(?:W60|W75|W90)_(Ps_[op])\.txt$'), ('1369', 'section-1369/runs/runs1369.tar.xz', r'(?:W60|W75)_(Ps_[op])\.txt$')]
RES = []; ok = True
for aud, path, pat in SRC:
    with tarfile.open(os.path.join(DD, '..', path)) as tf:
        for m in sorted(tf.getmembers(), key=lambda m: m.name):
            mm = re.search(pat, m.name)
            if not mm: continue
            ls = tf.extractfile(m).read().decode().splitlines(); ch = mm.group(1)[-1]; name = os.path.basename(m.name)[:-4]
            h871 = [l for l in ls if l.startswith('# 871 ')][0].split(); M1 = float(h871[h871.index('M1') + 1]); M2 = float(h871[h871.index('M2') + 1])
            mu = M1 * M2 / (M1 + M2); u0 = -float(h871[h871.index('KAPPA') + 1])
            hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
            a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
            t = c('t'); rmin, rmax = c('rmin'), c('rmax'); Lk = np.sqrt(2 * mu * rmin * rmax / (rmin + rmax)); rho = 1 / (2 * Lk); L = c('L')
            J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi); cap = np.abs(J - 1) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
            lk = np.nonzero(np.abs(L - .5) <= .02)[0]; il = int(lk[0]) if len(lk) else -1
            end = any(l.startswith('# END') for l in ls); ok &= end and ic >= 0
            dt = np.diff(np.concatenate([[0.0], t]))                     # cycle durations (first cycle from t = 0)
            A = np.cumsum(rho * dt) * u0                                 # int rho d(U0 t), U0-free contact integral
            t1 = TAU[ch][0] / AU                                         # engine lifetime at rho = 1 in a.u.
            Wc = math.exp(-A[ic] / (u0 * t1)) if ic >= 0 else float('nan'); We = math.exp(-A[-1] / (u0 * t1))
            k0 = int(.9 * len(a)); rho_end = float(rho[k0:].mean()); tau_end = TAU[ch][0] / rho_end * TAU[ch][4]
            z = (tau_end - TAU[ch][1]) / TAU[ch][2]
            s = dict(aud=aud, name=name, ch=ch, u0=u0, N=len(a), ic=ic, il=il, tcap=float(t[ic]) if ic >= 0 else float('nan'), tend=float(t[-1]),
                     rho_pre=float(rho[:ic].mean()) if ic > 0 else float('nan'), Acap=float(A[ic]) if ic >= 0 else float('nan'), Aend=float(A[-1]),
                     losscap=1 - Wc, lossend=1 - We, rho_end=rho_end, L_end=float(L[k0:].mean()), tau_end=tau_end, z=z, end=end,
                     u0half=float(A[ic]) / (t1 * math.log(2)) if ic >= 0 else float('nan'))
            RES.append(s)
            P(f'{aud} {name:9s} U0 {u0:.0e} Ha, cykle {s["N"]}, END {end}; wychwyt w cyklu {ic} (t {s["tcap"]:.4g} j.a.), |L - 1/2| <= 0,02 od cyklu {il}; '
              f'rho przed wychwytem {s["rho_pre"]:.4f}, A(wychwyt) = int rho d(U0 t) {s["Acap"]:.5f}, A(koniec) {s["Aend"]:.5f}; '
              f'strata wagi do wychwytu {s["losscap"]:.3e}, do konca (t {s["tend"]:.4g}) {s["lossend"]:.3e}; U0 przy stracie 1/2 do wychwytu {s["u0half"]:.3e} Ha')
            P(f'      koniec (ostatnie 10 %): L {s["L_end"]:.5f} rho {rho_end:.5f} -> tau {tau_end:.4f} {TAU[ch][3]} wobec pomiaru {TAU[ch][1]:.6f}({TAU[ch][2]:.6f}) {TAU[ch][3]}, z {z:+.1f}')
full = ok and len(RES) == 14; nr = '' if full else ' (NIEROZSTRZYGNIETA)'
p1 = full and all(s['losscap'] <= (1e-2 if s['ch'] == 'p' else 1e-5) for s in RES)
lang = [s for s in RES if abs(s['L_end'] - .5) <= .02]; other = [s for s in RES if abs(s['L_end'] - .5) > .02]
p2 = full and len(lang) > 0 and all(abs(s['z']) <= 2 for s in lang)
p3 = full and len(other) > 0 and all(abs(s['z']) > 2 for s in other)
P(f'P1: {"TAK" if p1 else "NIE"}{nr} (strata wagi do wychwytu przy U0 biegu: p-Ps <= 1 %, o-Ps <= 1e-5, kazdy bieg)')
P(f'P2 (GLOWNA): {"TAK" if p2 else "NIE"}{nr} (biegi konczace na elipsie Langera ({len(lang)}): tau z rho konca zgodne z pomiarem, |z| <= 2)')
P(f'P3: {"TAK" if p3 else "NIE"}{nr} (biegi konczace poza elipsa ({len(other)}): |z| > 2 -- pomiar wyklucza ich gestosc kontaktu)')
P('kanaly: p-Ps, o-Ps -- kazdy osobno; wodor F = 0 / F = 1: brak kanalu anihilacji (warunek pary), W = 1 z reguly')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1378.txt'), 'w').write('\n'.join(OUT) + '\n')
