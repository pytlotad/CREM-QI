# Audit 1190: rules of prereg1190.txt.  Reading as ana1117/ana1186 (J = J_tot + Lcm (dtheta-2pi)/2pi; Jref cycles 2-21; J_end last 10 %),
# plus slope dJ/dt (least squares over t > 1e4).  RUNS=<dir> python3 -B ana1190.py
import os, math, numpy as np
RUNS = os.environ.get('RUNS', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'runs')); OUT = []; AU = 2.4188843265857e-17
def P(t): OUT.append(t); print(t, flush=True)
def cols(path):
    ls = open(path).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    c = {h: a[:, i] for i, h in enumerate(hd)}; c['ok'] = ls[-1].startswith('# END') and not any('STOP' in l for l in ls); return c
DESC = {'HF0': 'wodor 1S (L 1) F = 0, XRET 0', 'HF1': 'wodor 1S (L 1) F = 1, XRET 0', 'HK0': 'wodor F = 0, XRET 1 (kontrola)', 'P0': 'Ps bez spinu, XRET 0',
        'PF0': 'p-Ps (F = 0), XRET 0', 'PF1': 'o-Ps (F = 1), XRET 0', 'KF0': 'p-Ps, XRET 1, U0 2e-7 (kontrola)', 'KF1': 'o-Ps, XRET 1, U0 2e-7 (kontrola)'}
R = {}; ok = True
for tag in DESC:
    c = cols(os.path.join(RUNS, f'{tag}.txt')); ok &= c['ok']; t = c['t']; J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); m = len(J)
    jr = J[2:22].mean(); je = J[-max(1, m // 10):].mean(); u = t > 1e4; sl = float(np.polyfit(t[u], J[u], 1)[0])
    R[tag] = dict(dj=je - jr, mn=float((J - jr).min()), sl=sl, jr=jr)
    seg = [float(J[(t >= a) & (t < a + 2e4)].mean() - jr) for a in range(0, 100000, 20000) if ((t >= a) & (t < a + 2e4)).any()]
    ex = f"; do J = 0 przy stalym tempie {jr / -sl:.3e} j.a. = {jr / -sl * AU:.3e} s (ekstrapolacja)" if sl < 0 and tag[0] == 'P' else ''
    P(f"{tag:3s} ({DESC[tag]}): Jref {jr:.6f}; J_end - Jref {je - jr:+.3e}, min {R[tag]['mn']:+.3e}; dJ/dt {sl:+.3e} /j.a.; cykli {m}; okna 2e4: "
      + ' '.join(f'{x:+.2e}' for x in seg) + ex)
hold = lambda k: R[k]['dj'] > -3e-3 and R[k]['mn'] > -3e-3
H = {'h': ok, 'k': all(hold(k) for k in ('KF0', 'KF1', 'HK0')), 'H': hold('HF0') and hold('HF1'), 'P': all(R[k]['dj'] < -3e-3 for k in ('P0', 'PF0', 'PF1')),
     's': R['PF1']['sl'] != 0 and abs(R['PF0']['sl'] / R['PF1']['sl'] - 1) <= .05}
for q in 'hkHPs': P(f"H1190{q}: {'TAK' if H[q] else 'NIE'}")
P(f"H1190g (GLOWNA: H i P): {'TAK' if H['H'] and H['P'] else 'NIE'}")
P(f"p-Ps / o-Ps tempo dJ/dt: {R['PF0']['sl'] / R['PF1']['sl']:.4f} (pomiar tau o-Ps / tau p-Ps = 142,04 ns / 125,14 ps = 1135,05)" if R['PF1']['sl'] else 'brak tempa o-Ps')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'ana1190.txt'), 'w').write('\n'.join(OUT) + '\n')
