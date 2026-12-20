# Audit 1188: rules of prereg1188.txt; reading exactly as ana1186 (XRET 0) (J = J_tot + Lcm (dtheta-2pi)/2pi; Jref cycles 2-21; J_end last 10 %;
# power Wp / (-Wrr) and <sin thps> over t > 1e4).  RUNS=<dir> python3 -B ana1188.py
import os, math, numpy as np
RUNS = os.environ.get('RUNS', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'runs')); US = 8.90528e-8; OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def cols(path):
    ls = open(path).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    c = {h: a[:, i] for i, h in enumerate(hd)}; c['ok'] = ls[-1].startswith('# END') and not any('STOP' in l for l in ls); return c
R = {}; ok = True
for tag, f in (('X080', .8), ('X125', 1.25), ('X225', 2.25)):
    c = cols(os.path.join(RUNS, f'{tag}.txt')); ok &= c['ok']; t = c['t']; J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); m = len(J)
    jr = J[2:22].mean(); je = J[-max(1, m // 10):].mean(); u = t > 1e4
    pw = c['Wp'][u].mean() / (-c['Wrr'][u].mean()); sd = float(np.mean(np.sin(c['thps'][u])))
    R[tag] = dict(dj=je - jr, mn=float((J - jr).min()), pw=pw, sd=sd, s=1 / f)
    seg = [float(J[(t >= a) & (t < a + 2e4)].mean() - jr) for a in range(0, 100000, 20000) if ((t >= a) & (t < a + 2e4)).any()]
    P(f"{tag} (SRET 0, U0 = {f} U* = {f * US:.4e} Ha): J_end - Jref {je - jr:+.3e}, min {R[tag]['mn']:+.3e}; moc prowadzenia / samoreakcji LL {pw:.3f};"
      f" <sin thps> {sd:+.3f} (U*/U0 {1 / f:.3f}); cykli {m}; okna 2e4: " + ' '.join(f'{x:+.2e}' for x in seg))
H = {'h': ok, 'b': R['X080']['dj'] < -5e-3, 'a': R['X125']['dj'] > -3e-3 and R['X125']['mn'] > -3e-3, 'z': R['X225']['dj'] > -3e-3 and R['X225']['mn'] > -3e-3,
     'w': 1.7 <= R['X225']['pw'] <= 2.3, 'd': abs(abs(R['X225']['sd']) - R['X225']['s']) <= .1}
for q in 'hbazwd': P(f"H1188{q}: {'TAK' if H[q] else 'NIE'}")
P(f"H1188g (GLOWNA: b i a): {'TAK' if H['b'] and H['a'] else 'NIE'}")
P('Kanaly: bez spinu -- p-Ps = o-Ps z konstrukcji (ten sam bieg); prog nie zalezy od spinu (1117: F = 0 i F = 1 do 1e-7).')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'ana1188.txt'), 'w').write('\n'.join(OUT) + '\n')
