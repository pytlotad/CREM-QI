# Audit 1186: rules of prereg1186.txt; reading exactly as ana1117 (J = J_tot + Lcm (dtheta-2pi)/2pi; Jref cycles 2-21; J_end last 10 %;
# power Wp / (-Wrr) and <sin thps> over t > 1e4).  RUNS=<dir> python3 -B ana1186.py
import os, math, numpy as np
RUNS = os.environ.get('RUNS', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'runs')); US = 8.90528e-8; OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def cols(path):
    ls = open(path).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    c = {h: a[:, i] for i, h in enumerate(hd)}; c['ok'] = ls[-1].startswith('# END') and not any('STOP' in l for l in ls); return c
R = {}; ok = True
for tag, f in (('K', None), ('B080', .8), ('A125', 1.25), ('A225', 2.25)):
    c = cols(os.path.join(RUNS, f'{tag}.txt')); ok &= c['ok']; t = c['t']; J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); m = len(J)
    jr = J[2:22].mean(); je = J[-max(1, m // 10):].mean(); u = t > 1e4
    pw = c['Wp'][u].mean() / (-c['Wrr'][u].mean()) if 'Wp' in c and 'Wrr' in c else float('nan'); sd = float(np.mean(np.sin(c['thps'][u]))) if 'thps' in c else float('nan')
    R[tag] = dict(dj=je - jr, mn=float((J - jr).min()), pw=pw, sd=sd, s=(1 / f if f else float('nan')))
    seg = [float(J[(t >= a) & (t < a + 2e4)].mean() - jr) for a in range(0, 100000, 20000) if ((t >= a) & (t < a + 2e4)).any()]
    P(f"{tag:4s} ({'SRET 1, U0 2e-7' if f is None else f'SRET 0, U0 = {f} U* = {f * US:.4e} Ha'}): J_end - Jref {je - jr:+.3e}, min {R[tag]['mn']:+.3e};"
      f" moc prowadzenia / promieniowania {pw:.3f}; <sin thps> {sd:+.3f} (U*/U0 {R[tag]['s']:.3f}); cykli {m}; okna 2e4: " + ' '.join(f'{x:+.2e}' for x in seg))
H = {}
H['h'] = ok
H['k'] = abs(R['K']['dj']) <= 1e-3 and R['K']['mn'] > -3e-3
H['b'] = R['B080']['dj'] < -5e-3
H['a'] = R['A225']['dj'] > -3e-3 and R['A225']['mn'] > -3e-3
H['c'] = R['A125']['dj'] > -3e-3
H['w'] = .85 <= R['A225']['pw'] <= 1.15
H['d'] = abs(abs(R['A225']['sd']) - R['A225']['s']) <= .1
for q in 'hkbacwd': P(f"H1186{q}: {'TAK' if H[q] else 'NIE'}")
P(f"H1186g (GLOWNA: b i a): {'TAK' if H['b'] and H['a'] else 'NIE'}")
P('Kanaly: bez spinu -- p-Ps = o-Ps z konstrukcji (ten sam bieg); prog U* nie zalezy od spinu (1117: F = 0 i F = 1 do 1e-7).')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'ana1186.txt'), 'w').write('\n'.join(OUT) + '\n')
