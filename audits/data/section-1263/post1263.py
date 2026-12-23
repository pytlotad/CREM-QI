# Audit 1263, post hoc (not a verdict): the same J correction on the LW track (1244 C1 / C2, 1245 C1k8 / C2k2), L_can - L_kin taken from the label torus (1262).
import os, math, tarfile
DD = os.path.dirname(os.path.abspath(__file__)); s = open(os.path.join(DD, 'ana1263.py')).read()
s = s[:s.index("KD = {1:")]; exec(s)
D = DD
for sec, nms in ((1244, ('C1.txt', 'C2.txt')), (1245, ('C1k8.txt', 'C2k2.txt'))):
    with tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(os.path.join(tmp, str(sec)), members=[m for m in tf.getmembers() if os.path.basename(m.name) in nms], filter='data')
def fnd(sec, nm): return [os.path.join(a, nm) for a, _, f in os.walk(os.path.join(tmp, str(sec))) if nm in f][0]
DL = {1: 6.660362e-06, 2: 1.665057e-06}; KD = {1: -0.744132, 2: -0.685797}
F = {(1, 'a'): (1244, 'C1.txt'), (1, 'b'): (1245, 'C1k8.txt'), (2, 'a'): (1245, 'C2k2.txt'), (2, 'b'): (1244, 'C2.txt')}; V = {}
for (n, ab), (sec, nm) in F.items():
    c = cols(fnd(sec, nm)); Lk = av(dict(t=c['t'], L=c['L'] - c['Lcm']), 'L', *WL)   # sin^4-weighted like the 1262 torus input
    R = rdn(fnd(sec, nm), n, Lk + DL[n]); V[n, ab] = (av(R, 'D', *WL), av(R, 'Dp', *WL))
for n in (1, 2):
    T = tgt(n); k0 = [((2 * V[n, 'a'][i] - V[n, 'b'][i]) - T) / T * Cv ** 2 for i in (0, 1)]
    P(f'LW {n}S KAPPA -> 0: kappa0 {k0[0]:+.4f} -> {k0[1]:+.4f}; reszta {k0[0] - KD[n]:+.4f} -> {k0[1] - KD[n]:+.4f}')
open(os.path.join(DD, 'out', 'post1263.txt'), 'w').write('\n'.join(OUT) + '\n')
