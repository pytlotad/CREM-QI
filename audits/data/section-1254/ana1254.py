# Audit 1254: rules of prereg1254.txt; reading exactly as ana1187 (J = J_tot + Lcm (dtheta-2pi)/2pi; Jref cycles 2-21; J_end last 10 %;
# power Wp / (-Wrr) and <sin thps> over t > 1e4).  RUNS=<dir> PSREF=<1187 runs dir> python3 -B ana1254.py
import os, math, numpy as np
H0 = os.path.dirname(os.path.abspath(__file__))
RUNS = os.environ.get('RUNS', os.path.join(H0, 'out', 'runs')); PSREF = os.environ['PSREF']; OUT = []
FU = 0.625 * 1.335792e-7
def P(t): OUT.append(t); print(t, flush=True)
def cols(path):
    ls = open(path).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    c = {h: a[:, i] for i, h in enumerate(hd)}; c['ok'] = ls[-1].startswith('# END') and not any('STOP' in l for l in ls); return c
R = {}; ok = True
for tag, f in (('K080', .8), ('K125', 1.25)):
    c = cols(os.path.join(RUNS, f'{tag}.txt')); ok &= c['ok']; t = c['t']; J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); m = len(J)
    jr = J[2:22].mean(); je = J[-max(1, m // 10):].mean(); u = t > 1e4
    pw = c['Wp'][u].mean() / (-c['Wrr'][u].mean()); sd = float(np.mean(np.sin(c['thps'][u])))
    R[tag] = dict(dj=je - jr, mn=float((J - jr).min()), pw=pw, sd=sd, ratio=sd * f, wrr=float(-c['Wrr'][u].mean()))
    seg = [float(J[(t >= a) & (t < a + 4e4)].mean() - jr) for a in range(0, 200000, 40000) if ((t >= a) & (t < a + 4e4)).any()]
    P(f"{tag} (SRET 0, U0 = {f} f U* = {f * FU:.4e} Ha): J_end - Jref {je - jr:+.3e}, min {R[tag]['mn']:+.3e}; moc prowadzenia / promieniowania {pw:.3f};"
      f" <sin thps> {sd:+.3f}; <sin> U0 / (f U*) {sd * f:.3f}; -Wrr/cykl {R[tag]['wrr']:.4e}; cykli {m}; okna 4e4: " + ' '.join(f'{x:+.2e}' for x in seg))
c = cols(os.path.join(PSREF, 'S125.txt')); wps = float(-c['Wrr'][c['t'] > 1e4].mean()); rw = R['K125']['wrr'] / wps
P(f"Ps S125 (1187): -Wrr/cykl {wps:.4e}; stosunek K125 / Ps {rw:.4f} (przewidywane 1,875)")
H = {'h': ok, 'b': R['K080']['dj'] < -5e-3, 'a': R['K125']['dj'] > -3e-3 and R['K125']['mn'] > -3e-3,
     'd': .90 <= abs(R['K125']['ratio']) <= 1.10, 'w': .85 <= R['K125']['pw'] <= 1.15, 'r': 1.78 <= rw <= 1.97}
for q in 'hbadwr': P(f"H1254{q}: {'TAK' if H[q] else 'NIE'}")
P(f"H1254g (GLOWNA: b i a i d): {'TAK' if H['b'] and H['a'] and H['d'] else 'NIE'}")
P('Kanaly: bez spinu -- F = 0 i F = 1 (p-Ps / o-Ps) z konstrukcji ten sam bieg; prog nie zalezy od spinu (1117).')
open(os.path.join(H0, 'out', 'ana1254.txt'), 'w').write('\n'.join(OUT) + '\n')
