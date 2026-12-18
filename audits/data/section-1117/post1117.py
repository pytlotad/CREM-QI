# Audit 1117 POST HOC: J oscillation (max - min of J over 1e4-wide windows) and mean sin(thps) per window, A125 / A225 / B080 F0.
import os, math, numpy as np
RUNS = os.environ['RUNS']
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ana1117.py')).read().split('R = {}; ok = True')[0].split("RUNS = os.environ['RUNS']")[1].split('\n', 1)[1])
for tag in ('B080', 'A125', 'A225'):
    c = cols(os.path.join(RUNS, tag + '_F0.txt')); t = c['t']; J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); jr = J[2:22].mean(); out = []
    for a in range(0, 50000, 10000):
        u = (t >= a) & (t < a + 1e4); out.append(f"{a // 1000}-{a // 1000 + 10} tys.: J-Jref {J[u].mean() - jr:+.2e}, rozpietosc {np.ptp(J[u]):.2e}, <sin> {np.mean(np.sin(c['thps'][u])):+.3f}")
    print(tag + ': ' + ';  '.join(out))
