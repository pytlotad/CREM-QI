# Audit 1118: rules H1118v, s, r (prereg1118.txt).  A17=<unpacked runs of 1117> A11=<unpacked runs of 1111> python3 -B ana1118.py
# Mechanical level D (1097 / 1112 reading, J_orb) of 2P1/2, sin^4 window 2e4 - 5e4; error = std of three 1e4 sub-windows / sqrt 3.
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); A17 = os.environ['A17']; A11 = os.environ['A11']
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('RUNS', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
H = {}; pr = lambda t: print(t, flush=True); W = (2e4, 5e4); SUB = [(2e4, 3e4), (3e4, 4e4), (4e4, 5e4)]; VS = {'A225': 274.53, 'A125': 585.52}; R = {}
for c in ('F0', 'F1'):
    for k, path in (('N', os.path.join(A11, 'N_' + c + '.txt')), ('A225', os.path.join(A17, 'A225_' + c + '.txt')), ('A125', os.path.join(A17, 'A125_' + c + '.txt'))):
        r = rd(path, 1., 1); v = av(r, 'D', *W); sub = [av(r, 'D', *w) for w in SUB]; e = float(np.std(sub, ddof=1) / math.sqrt(3)); R[k, c] = (v, e)
        pr(f"{c} {k}: D(2P1/2) 2e4 - 5e4 {v:.4f} +- {e:.4f} MHz; podokna " + ' '.join(f"{x:.4f}" for x in sub))
    for k in ('A225', 'A125'): d = R[k, c][0] - R['N', c][0]; pr(f"{c} {k} - N: {d:+.4f} MHz = {d * 4.135667696e-3:+.2e} ueV (gdyby V nalezalo do poziomu: -{VS[k]:.1f} MHz); stosunek {d / VS[k]:+.2e}")
    d = R['A125', c][0] - R['A225', c][0]; pr(f"{c} A125 - A225: {d:+.4f} MHz (z V: -{VS['A125'] - VS['A225']:.1f})")
C = ('F0', 'F1')
H['v'] = all(abs(R['A225', c][0] - R['N', c][0]) <= .1 * VS['A225'] for c in C)
H['s'] = all(abs(R['A125', c][0] - R['A225', c][0]) <= .1 * (VS['A125'] - VS['A225']) for c in C)
H['r'] = all(abs(R['A225', c][0] - R['N', c][0]) <= .015 for c in C)
for q in 'vsr': pr(f"H1118{q}: {'TAK' if H[q] else 'NIE'}")
