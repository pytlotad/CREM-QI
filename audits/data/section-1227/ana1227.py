# Audit 1227: p-Ps and o-Ps lifetimes from track 1116 (no runs): Gamma = Gamma_LO x rho x QED factor (import #11, exactly the engine's
# paraRateQedFactor / orthoRateQedFactor, physical_constants.hpp).  rho = |psi(0)|^2 of the Langer 1S orbit (1, 1/2) relative to LO, read from
# the virtual-annihilation shift of 1217 (same vertex, no g factor; 1225: 1.000029).  Reports: rho from the contact (/(g_e/2)^2) and the contact count.
import os, re, math, tarfile
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): OUT.append(s); print(s)
t17 = open(os.path.join(D, '..', 'section-1217', 'out', 'ana1217.txt')).read()
Xc, Xa = (float(re.search(rx, t17).group(1)) for rx in (r'kontakt X ([-+0-9.]+)', r'anihilacja ([-+0-9.]+) \(962'))
a = 1 / 137.035999177; ap = a / math.pi; hb, me, c = 1.054571817e-34, 9.1093837015e-31, 299792458
X = (7.2973525693e-3) ** 4 * 1.2355899662e20 / 1e6; G = (2.00231930436 / 2) ** 2   # as 1225 (LO without s^2)
rho = {'anihilacja (glowny)': Xa / (8 * 3 / 96 * X), 'kontakt / (g_e/2)^2': Xc / (8 * 4 / 96 * X * G)}
# contact count of the 1217 runs (pericentre passages) vs mu / (2 pi n^3) t
cnt = {}
with tarfile.open(os.path.join(D, '..', 'section-1217', 'runs', 'runs1217.tar.xz')) as tf:
    for nm in ('O1_k4', 'P1_k4'):
        s = tf.extractfile(f'runs/{nm}.txt').read().decode()
        t = float(re.search(r'# END t ([0-9.]+)', s).group(1)); k = int(re.search(r'# 947 contacts (\d+)', s).group(1)); cnt[nm] = k / (0.5 / (2 * math.pi) * t)
G0p = a ** 5 * me * c ** 2 / (2 * hb); G0o = G0p * 4 * (math.pi ** 2 - 9) * a / (9 * math.pi)
Qp = 1 - (5 - math.pi ** 2 / 4) * ap + 2 * a * a * math.log(1 / a) + 5.1243 * ap * ap
Qo = 1 - 10.286606 * ap - (a * a / 3) * math.log(1 / a) + 45.06 * ap * ap
TP, SP = 1e6 / 7990.9, 1e6 * 1.7 / 7990.9 ** 2; TO, SO = 1e3 / 7.0404, 1e3 * math.hypot(0.0010, 0.0008) / 7.0404 ** 2
ENG = {'p': 125.161, 'o': 142.045709}; P1196 = {'p': 125.2136, 'o': 142.0717}
CH = {'p': (G0p * Qp, 1e12, 'ps', TP, SP, 'Al-Ramadhan, Gidley, PRL 72, 1632 (1994)', 'P1_k4'), 'o': (G0o * Qo, 1e9, 'ns', TO, SO, 'Vallery i in., PRL 90, 203402 (2003)', 'O1_k4')}
P(f'czynniki QED (import #11): p-Ps {Qp:.8f}, o-Ps {Qo:.8f}; Gamma_LO p-Ps {G0p / 1e6:.4f} us^-1, o-Ps {G0o / 1e6:.6f} us^-1')
P('rho (|psi(0)|^2 / LO): ' + ', '.join(f'{k} {v:.6f}' for k, v in rho.items()) + '; tempo kontaktu (zliczenia) ' + ', '.join(f'{k} {v:.6f}' for k, v in cnt.items()))
e_ok = True; t_ok = True
for ch, (Gm, u, un, m, s, cit, run) in CH.items():
    nm = 'p-Ps' if ch == 'p' else 'o-Ps'; t1 = u / Gm; e_ok &= abs(t1 / ENG[ch] - 1) <= 1e-5
    P(f'== {nm} ==  pomiar {m:.6f}({s:.6f}) {un} -- {cit}')
    P(f'  rho = 1 (kontrola): {t1:.6f} {un} wobec silnika {ENG[ch]} ({t1 / ENG[ch] - 1:+.1e})')
    for k, r in list(rho.items()) + [('zliczenia ' + run, cnt[run])]:
        t = t1 / r; d = t - m
        P(f'  rho {k}: tau {t:.6f} {un} (tempo {u / t / 1e6:.6f} us^-1); - pomiar {d:+.6f} {un} (z {d / s:+.2f}, wzgl. {d / m:+.2e})')
        if k.startswith('anihilacja'): t_ok &= abs(d / s) <= 2
    P(f'  1196 (orbita L 1, tylko rzad alpha): {P1196[ch]} {un} (z {(P1196[ch] - m) / s:+.2f}); silnik {ENG[ch]} (z {(ENG[ch] - m) / s:+.2f})')
P(f'H1227e (rho = 1 odtwarza silnik do 1e-5): {"TAK" if e_ok else "NIE"}')
P(f'H1227t (GLOWNA: rho z anihilacji, |z| <= 2 dla p-Ps i o-Ps): {"TAK" if t_ok else "NIE"}')
open(os.path.join(D, 'out', 'ana1227.txt'), 'w').write('\n'.join(OUT) + '\n')
