# Audit 1356: true muonium (mu+ mu-) in track 1116 (local1325): capture 0.95 -> 1, R = U0 (t_cap - t0) / ln(J_cap / J0) and coherence of the chi field
# (mean cch and dpr per revolution in the last 20 % of cycles), channels o / p.  Rules T1-T3 (prereg1356.txt).  python3 -B ana1356.py -> out/ana1356.txt.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def members(src):
    if os.path.isdir(src):
        for n in sorted(os.listdir(src)):
            if n.endswith('.txt'): yield n, open(os.path.join(src, n)).read().splitlines()
    else:
        with tarfile.open(src) as tf:
            for m in tf.getmembers():
                if m.name.endswith('.txt'): yield os.path.basename(m.name), tf.extractfile(m).read().decode().splitlines()
RPS = {'o': 1.1189, 'p': 1.1190}; RES = {}
src = os.environ.get('RUNS1356', os.path.join(DD, 'out', 'runs'))
for n, ls in members(src):
    m = re.match(r'TM_([op])\.txt$', n)
    if not m: continue
    hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; u0 = -float(re.search(r' KAPPA (\S+)', [l for l in ls if l.startswith('# 871 ')][0]).group(1))
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
    t = c('t'); J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi); k0 = int(0.8 * len(a))
    cap = np.abs(J - 1) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
    R = u0 * (t[ic] - t[0]) / math.log(J[ic] / J[0]) if ic >= 0 else float('nan')
    s = dict(J0=J[0], Jend=J[-1], ic=ic, R=R, cch=float(np.mean(c('cch')[k0:])), dpr=float(np.mean(c('dpr')[k0:])), nT=float(np.mean(c('nT')[k0:])), n=len(a), stop=any(l.startswith('# STOP') for l in ls))
    RES[m.group(1)] = s
    P(f'  {n:9s} U0 {u0:.6e} J0 {s["J0"]:.5f} J koniec {s["Jend"]:.5f} cykle {s["n"]} STOP {s["stop"]}; ' + (f'wychwyt w cyklu {ic}, t U0 {u0 * (t[ic] - t[0]):.5f}, R {R:.4f}' if ic >= 0 else 'bez wychwytu')
      + f'; ostatnie 20 %: cch {s["cch"]:.4f}, dpr/obieg {s["dpr"]:+.5f}, nT {s["nT"]:.2f}')
full = all(k in RES and not RES[k]['stop'] for k in 'op'); nr = '' if full else ' (NIEROZSTRZYGNIETA)'
t1 = full and all(RES[k]['cch'] < 0.8 and -0.55 <= RES[k]['dpr'] <= -0.45 for k in 'op')
t2 = full and all(RES[k]['ic'] >= 0 and abs(RES[k]['R'] - RPS[k]) <= 0.002 for k in 'op')
t3 = full and all(abs(RES[k]['J0'] - 0.95) <= 0.005 for k in 'op')
P(f'T1 (GLOWNA): {"TAK" if t1 else "NIE"}{nr} (o i p: cch < 0,8 i dpr/obieg w [-0,55, -0,45] -- chi niespojne jak w Ps)')
P(f'T2: {"TAK" if t2 else "NIE"}{nr} (o i p: wychwyt i |R - R_Ps| <= 0,002; R_Ps o 1,1189, p 1,1190)')
P(f'T3: {"TAK" if t3 else "NIE"}{nr} (o i p: |J0 - 0,95| <= 0,005)')
P('kanaly: prawdziwe mionium orto (+1/2, +1/2) i para (+1/2, -1/2) -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1356.txt'), 'w').write('\n'.join(OUT) + '\n')
