# Audit 1171 post hoc (not a preregistered rule): split the J component of the 1112 reading into J_tot alone and the Lcm correction.
import os, math, numpy as np
D = DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
def P(t): OUT.append(t); print(t, flush=True)
W7 = [(3e5 + 1e5 * i, 4e5 + 1e5 * i) for i in range(7)]
for name, sub, M1 in (('P_F0', 'h', 1836.15267343), ('P_F1', 'h', 1836.15267343), ('ZH', 'z', 1836.15267343), ('ZX', 'z', 50.0), ('ZP', 'z', 1.0)):
    mu = M1 / (M1 + 1); c = cols(os.path.join(DD, 'out', sub, 'runs', name + '.txt'))
    corr = c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); J0 = c['J_tot']; J1 = J0 + corr
    q = dict(t=c['t'], E=HA * c['EJs'], J0=HA * mu / (2 * J0 * J0), J1=HA * mu / (2 * J1 * J1), K=HA * (mu / (2 * J1 * J1) - mu / (2 * J0 * J0)))
    q['D0'] = q['E'] + q['J0']; q['D1'] = q['E'] + q['J1']
    sd = {k: float(np.std([av(q, k, *w) for w in W7], ddof=1)) for k in ('E', 'J0', 'J1', 'K', 'D0', 'D1')}
    u = (c['t'] >= 3e5); P(f'{name}: std okien [MHz]: ' + ', '.join(f'{k} {v:.4f}' for k, v in sd.items()) + f'; srednia |poprawka Lcm| w J {float(np.mean(np.abs(corr[u]))):.3e}, Lcm sr. {float(np.mean(c["Lcm"][u])):+.3e}')
open(os.path.join(DD, 'out', 'posthoc1171.txt'), 'w').write('\n'.join(OUT) + '\n')
