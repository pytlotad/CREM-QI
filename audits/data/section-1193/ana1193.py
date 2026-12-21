# Audit 1193: rules of prereg1193.txt.  References = archived 1190 runs (KF0 / KF1, PF0 / PF1; SSF 0 = local1159 byte for byte).
# Reading as ana1190 (J = J_tot + Lcm (dtheta-2pi)/2pi; Jref cycles 2-21; slope dJ/dt over t > 1e4); radius = mean (rmin + rmax)/2 over 5e3 < t < 2e4.
# Prediction (circular orbit, fixed L = 1, mu = 1/2): L^2/(mu r^3) = 1/r^2 - 3K'/r^4; slip ~ omega F^2 (LL and mutual term ~ |dF/dt|^2 / omega),
# omega = L/(mu r^2), F = 1/r^2 - 3K'/r^4; K' = SSF G1 MS1/(2C) (-G2 MS2/(2C)).   RUNS=<dir> python3 -B ana1193.py
import os, io, math, tarfile, numpy as np, mpmath as mp
H0 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(H0, 'out', 'runs')); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def parse(txt):
    ls = txt.splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    c = {h: a[:, i] for i, h in enumerate(hd)}; c['ok'] = ls[-1].startswith('# END') and not any('STOP' in l for l in ls); return c
tf = tarfile.open(os.path.join(H0, '..', 'section-1190', 'runs', 'runs1190.tar.xz'))
REF = {k: parse(tf.extractfile(f'runs/{k}.txt').read().decode()) for k in ('KF0', 'KF1', 'PF0', 'PF1')}
RUN = {k: parse(open(os.path.join(RUNS, f'{k}.txt')).read()) for k in ('IF0', 'IF1', 'SF0', 'SF1', 'AF0', 'AF1')}
def rad(c): u = (c['t'] > 5e3) & (c['t'] < 2e4); return float(np.mean(0.5 * (c['rmin'][u] + c['rmax'][u])))
def slope(c):
    J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); u = c['t'] > 1e4; return float(np.polyfit(c['t'][u], J[u], 1)[0])
G1, G2, C, MU, L = 2.0023318412, 2.00231930436, 137.0, 0.5, 1.0
MS = {'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}
def Kp(ch, ssf): m1, m2 = MS[ch]; return ssf * (G1 * m1 / (2 * C)) * (-G2 * m2 / (2 * C))
def pred(K):
    r = mp.findroot(lambda r: L**2 / (MU * r**3) - 1 / r**2 + 3 * K / r**4, L**2 / MU); r0 = L**2 / MU
    s = lambda r, K: (L / (MU * r**2)) * (1 / r**2 - 3 * K / r**4)**2
    return float(r / r0 - 1), float(s(r, K) / s(r0, 0) - 1)
P('== R1: kontrola implementacji, SSF 1000, przelaczniki bazowe (trzyma): promien wzgledem 1190 (SSF 0) ==')
R = {}; ok = all(c['ok'] for c in RUN.values())
for ch, nm in (('F0', 'p-Ps'), ('F1', 'o-Ps')):
    K = Kp(ch, 1000); dp, sp = pred(K); dm = rad(RUN['I' + ch]) / rad(REF['K' + ch]) - 1; R['I' + ch] = (dm, dp)
    P(f"  I{ch} ({nm}): K' = {K:+.4e}; dr/r zmierzone {dm:+.4e}, przewidziane {dp:+.4e} (stosunek {dm / dp:.3f})")
P('== R2: spadek (SRET 1 + XRET 0, U0 1,2946e-8): tempo dJ/dt wzgledem 1190 (SSF 0) ==')
for pre, ssf in (('S', 1), ('A', 1000)):
    for ch, nm in (('F0', 'p-Ps'), ('F1', 'o-Ps')):
        K = Kp(ch, ssf); dp, sp = pred(K); s1, s0 = slope(RUN[pre + ch]), slope(REF['P' + ch]); dm = s1 / s0 - 1; R[pre + ch] = (dm, sp, s1)
        P(f"  {pre}{ch} ({nm}, SSF {ssf}): dJ/dt {s1:+.5e} (1190: {s0:+.5e}); zmiana {dm:+.4e}, przewidziana {sp:+.4e} (stosunek {dm / sp:.3f})")
    po = R[pre + 'F0'][2] / R[pre + 'F1'][2]; R[pre + 'po'] = po
    P(f"  {pre}: tempo p-Ps / o-Ps = {po:.6f} (pomiar: tau o-Ps / tau p-Ps = 1135,05; czas zycia ~ 1 / tempo)")
H = {'h': ok,
     'i': all(abs(R['I' + c][0] / R['I' + c][1] - 1) <= .2 for c in ('F0', 'F1')) and R['IF0'][0] > 0 > R['IF1'][0],
     'a': all(abs(R['A' + c][0] / R['A' + c][1] - 1) <= .25 for c in ('F0', 'F1')),
     's': all(abs(R['S' + c][0]) <= 1e-3 for c in ('F0', 'F1')) and abs(R['Spo'] - 1) <= 1e-3,
     'w': abs(R['AF1'][2]) > abs(R['AF0'][2])}
for q, t in (('h', '6/6 END bez STOP'), ('i', 'promien SSF 1000 w 20 % przewidywania, znaki p + / o -'), ('a', 'tempo SSF 1000 w 25 % przewidywania'),
             ('s', 'SSF 1: zmiana tempa <= 1e-3 w kazdym kanale i p/o w 1e-3'), ('w', 'SSF 1000: o-Ps spada szybciej niz p-Ps (odwrotnie niz w przyrodzie)')):
    P(f'H1193{q} ({t}): {"TAK" if H[q] else "NIE"}')
P(f'H1193g (GLOWNA: i i s): {"TAK" if H["i"] and H["s"] else "NIE"}')
open(os.path.join(H0, 'out', 'ana1193.txt'), 'w').write('\n'.join(OUT) + '\n')
