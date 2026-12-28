# Audit 1391: fraction of directly formed 1S Ps above the prototype saddle, and measurement limit on it.
import os
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'ana1391.txt')
ch = {
  'p-Ps': dict(s=0.824, tau1=125.161446, d=-6.279e-5, tauK=250.2, meas=125.142349, sig=0.026623, unit='ps'),
  'o-Ps': dict(s=0.829, tau1=142.045709, d=+1.722e-5, tauK=283.5, meas=142.037384, sig=0.025836, unit='ns'),
}
L = []; P = L.append
res = {}
for k, c in ch.items():
    tl = c['tau1']; tlt = c['tau1'] * (1 + 2 * c['d'])
    wmax = (c['meas'] + 2 * c['sig'] - tl) / (c['tauK'] - tl)
    wmax_t = (c['meas'] + 2 * c['sig'] - tlt) / (c['tauK'] - tlt)
    s = c['s']; rules = {'F1 (3D, 2x)': 1 - s * s, 'F2 (plaska)': 1 - s, 'F3 (silnik)': 0.0}
    below06 = {'F1': 0.36, 'F2': 0.6}
    P(f'{k}: tau_L A {tl:.6f} {c["unit"]} (z {(tl - c["meas"]) / c["sig"]:+.2f}), torus {tlt:.6f} (z {(tlt - c["meas"]) / c["sig"]:+.2f}); '
      f'tau_K {c["tauK"]}; w_max A {wmax:.3e}, torus {wmax_t:.3e}')
    r = {}
    for name, w in rules.items():
        tb = (1 - w) * tl + w * c['tauK']; z = (tb - c['meas']) / c['sig']
        ratio = w / wmax
        P(f'   {name}: w {w:.4f}  tau_bar {tb:.6f} {c["unit"]}  z {z:+.1f}  w / w_max {ratio:.1f}')
        r[name] = (w, z, ratio)
    P(f'   G4 raport: udzial ponizej 0,6 -- F1 {0.6**2:.2f}, F2 {0.6:.2f}')
    res[k] = r
G1 = all(res[k]['F1 (3D, 2x)'][2] > 100 for k in res)
G2 = all(res[k]['F2 (plaska)'][2] > 100 for k in res)
G3 = all(res[k]['F3 (silnik)'][0] == 0 and abs(res[k]['F3 (silnik)'][1]) <= 2 for k in res)
P(f'G1 (GLOWNA): {"TAK" if G1 else "NIE"}')
P(f'G2: {"TAK" if G2 else "NIE"}')
P(f'G3: {"TAK" if G3 else "NIE"}')
open(OUT, 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
