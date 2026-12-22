# Audit 1258: memory between consecutive photon phases in the 787 data (U1 at photon 1 -> U2 at photon 2) vs the 1257 map at Omega 10.3.
import os, math, tarfile, numpy as np
from scipy.stats import spearmanr
H0 = os.path.dirname(os.path.abspath(__file__)); OUT = []; TP = 2 * math.pi
def P(t): OUT.append(t); print(t, flush=True)
SCALE = 8e5; MP = 1.67262192595e-27; ME = 9.1093837139e-31; OM = 10.302130247610439
TAU = {'H': 1.59572e-9, 'pPs': 1.59572e-9 * 2 * MP / (MP + ME), 'oPs': 1.59572e-9 * 2 * MP / (MP + ME)}   # as ana787
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1258'; os.makedirs(tmp, exist_ok=True)
with tarfile.open(os.path.join(H0, '..', 'section-787', 'runs', 'runs787.tar.xz')) as tf: tf.extractall(tmp, filter='data')
def find(v, nm):
    for a, _, f in os.walk(tmp):
        if nm in f and os.path.basename(a) == v: return os.path.join(a, nm)
def lines(fn):
    out = []
    for l in open(fn):
        if l.startswith('PHASE787 '):
            p = l.split(); tag = p[1]; d = {p[i]: p[i + 1] for i in range(2, len(p) - 1, 2) if p[i] in ('t', 'M', 'U', 'e', 'theta')}; out.append((tag, d))
    return out
def S(order_key, phi):
    o = np.argsort(order_key); x = phi[o]; d = np.abs(np.angle(np.exp(1j * (np.roll(x, -1) - x)))); return float(d.mean())
def sets(v, n):
    R = {}
    for s in ('H', 'pPs', 'oPs'):
        rows = []; skip = 0; ref = 0
        for i in range(n):
            L = lines(find(v, f'{s}_{i}.err')); ph = [k for k, (tag, d) in enumerate(L) if tag == 'photon' and 'U' in d]
            ref += sum(1 for tag, _ in L if tag == 'refused')
            if len(ph) < 2 or any(L[k][0] == 'refused' for k in range(ph[0] + 1, ph[1])): skip += 1; continue
            a, b = L[ph[0]][1], L[ph[1]][1]
            rows.append((float(a['U']), float(a['theta']), float(b['U']), float(b['t']) - float(a['t'])))
        R[s] = (np.array(rows), skip, ref)
    return R
def report(v, R, rule):
    allp, allo = [], []; ok_s = True; ratios = []
    for s, (a, skip, ref) in R.items():
        U1, th, U2, dt = a.T; pp = np.mod(TP * U1 + OM * th, TP); po = TP * U2; allp += list(pp); allo += list(po)
        r = dt / (th * TAU[s] / SCALE); ratios += list(r)
        sv = S(pp, po); su = S(U1, po); rho = spearmanr(U1, U2)[0]; Rc = abs(np.mean(np.exp(1j * (po - pp))))
        if rule: ok_s &= sv <= .8
        P(f'  {v} {s}: N {len(a)} (pominiete {skip}, refused {ref}); Dt/(theta tau) mediana {np.median(r):.4f} [{np.percentile(r, 10):.4f}; {np.percentile(r, 90):.4f}]; '
          f'S {sv:.3f}, S_U {su:.3f} (niezal. 1,571); Spearman(U1, U2) {rho:+.3f}; R {Rc:.3f}')
    sv = S(np.array(allp), np.array(allo)); return sv, ok_s, float(np.median(ratios)), len(allp)
RP = sets('P', 100); RD = sets('D', 30)
okV = all(len(RP[s][0]) >= 80 for s in RP)
sP, okS, mr, N = report('P', RP, True); sD, _, mrD, ND = report('D', RD, False)
P(f'V (>= 80 ukladow w kazdym zestawie P): {"TAK" if okV else "NIE"}')
P(f'H1258c (mediana Dt/(theta tau) w [0,99; 1,01]; P lacznie): {mr:.4f} -> {"TAK" if .99 <= mr <= 1.01 else "NIE"}')
v = 'pamiec' if sP <= .8 else ('brak' if sP >= 1.4 else 'posrednie')
P(f'H1258m (GLOWNA, P lacznie N {N}): S {sP:.3f} -> {v}');  P(f'H1258s (kazdy uklad P S <= 0,8): {"TAK" if okS else "NIE"}')
P(f'raport D lacznie N {ND}: S {sD:.3f}, mediana Dt/(theta tau) {mrD:.4f}')
P('kanaly: wodor (787 bez rozroznienia F), p-Ps i o-Ps osobno')
open(os.path.join(H0, 'out', 'ana1258.txt'), 'w').write('\n'.join(OUT) + '\n')
