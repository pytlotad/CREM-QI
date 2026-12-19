# Audit 1159: tests of WAUTO (prereg1159.txt).  Binaries from runs/all.sh in $S; short runs only.  Prints verdicts H1159k, v, e, x.
import os, re, subprocess, sys, filecmp
D = os.path.dirname(os.path.abspath(__file__)); S = os.environ['S']; T = os.path.join(S, 'tmp'); os.makedirs(T, exist_ok=True)
def jl(p, *a): return [x.strip() for x in subprocess.run([sys.executable, '-B', p, *a], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def env(line):
    t = line.split(); e = dict(os.environ); e['LC_ALL'] = 'C'
    for kv in t[1:]: k, v = kv.split('=', 1); e[k] = v
    return t[0], e
def run(b, e, drop=()):
    e = {k: v for k, v in e.items() if k not in drop}
    r = subprocess.run([os.path.join(S, b)], env=e, capture_output=True, text=True); return r.returncode, r.stdout
def strip(o): return '\n'.join(l for l in o.split('\n') if not l.startswith('# 1159'))
def wv(o): m = re.search(r'# 1159 WAUTO 1 MU (\S+) W (\S+) DX (\S+)', o); return m.groups() if m else None
pr = lambda s: print(s, flush=True); ok = {'k': True, 'v': True, 'e': True, 'x': True}
N = [l for l in jl(os.path.join(D, '..', '..', 'section-1157', 'runs', 'jobs1157.py')) if l.startswith('N_F0')][0].replace('TEND=1000000', 'TEND=2000')
L7 = [l for l in jl(os.path.join(D, '..', '..', 'section-1156', 'runs', 'jobs1156.py'), '1', T) if '_F0_' in l or '_pPs_' in l]
L7 = [l.replace('TEND=8000', 'TEND=300').replace('RADOUTS=4000,8000', 'RADOUTS=150,300') for l in L7]
# K: WAUTO unset -> bytewise identical to parent program
n, e = env(N); a = run('local1107', e); b = run('local1159', e); k = a == b and a[0] == 0; ok['k'] &= k; pr(f'K 1107/1159 {n}: rc {a[0]} {b[0]} same {a == b}')
for l in L7:
    n, e = env(l); ro = e['RADOUT']; e['RADOUT'] = ro + '_a'; a = run('local1153', e); e['RADOUT'] = ro + '_b'; b = run('local1159L', e)
    fa = sorted(f for f in os.listdir(T) if f.startswith(os.path.basename(ro) + '_a')); same_d = len(fa) > 0 and all(filecmp.cmp(os.path.join(T, f), os.path.join(T, f.replace('_a', '_b', 1)), shallow=False) for f in fa)
    k = a == b and a[0] == 0 and same_d; ok['k'] &= k; pr(f'K 1153/1159L {n}: rc {a[0]} {b[0]} stdout same {a[1] == b[1]} dumps {len(fa)} same {same_d}')
# V: value of W for pairs (tiny runs)
_, e0 = env(N); e0['TEND'] = '1'
for name, m1, m2 in (('H', '1836.15267343', '1.0'), ('D', '3670.48296788', '1.0'), ('Mu', '206.7682830', '1.0'), ('Ps', '1', '1.0')):
    e = dict(e0); e['M1'] = m1; e['M2'] = m2; e['WAUTO'] = '1'; rc, o = run('local1159', e, ('W', 'DX')); g = wv(o)
    M1, M2 = float(m1), float(m2); mu = M1 * M2 / (M1 + M2); w = 1 / (2 * mu)
    v = g is not None and rc == 0 and abs(float(g[1]) / w - 1) < 1e-12 and abs(float(g[2]) / (w / 5) - 1) < 1e-12; ok['v'] &= v
    pr(f'V {name}: rc {rc} mu {g[0] if g else None} W {g[1] if g else None} (oczek. {w:.12f}) DX {g[2] if g else None} ok {v}')
# E: WAUTO 1 == explicit W, DX (and RADWC) at the printed values
n, e = env(N); e['WAUTO'] = '1'; rc1, o1 = run('local1159', e, ('W', 'DX')); g = wv(o1); e2 = dict(e); del e2['WAUTO']; e2['W'] = g[1]; e2['DX'] = g[2]
rc2, o2 = run('local1159', e2); v = rc1 == 0 and rc2 == 0 and strip(o1) == o2; ok['e'] &= v; pr(f'E 1159 {n}: W {g[1]} same {v}')
for l in L7:
    n, e = env(l); ro = e['RADOUT']; e['WAUTO'] = '1'; e['RADOUT'] = ro + '_c'; rc1, o1 = run('local1159L', e, ('W', 'DX', 'RADWC')); g = wv(o1)
    e2 = dict(e); del e2['WAUTO']; e2['W'] = g[1]; e2['DX'] = g[2]; e2['RADWC'] = g[1]; e2['RADOUT'] = ro + '_d'; rc2, o2 = run('local1159L', e2)
    fc = sorted(f for f in os.listdir(T) if f.startswith(os.path.basename(ro) + '_c')); sd = len(fc) > 0 and all(filecmp.cmp(os.path.join(T, f), os.path.join(T, f.replace('_c', '_d', 1)), shallow=False) for f in fc)
    v = rc1 == 0 and rc2 == 0 and strip(o1) == o2 and sd; ok['e'] &= v; pr(f'E 1159L {n}: W {g[1]} stdout same {strip(o1) == o2} dumps {len(fc)} same {sd}')
# X: WAUTO with explicit W -> refused (rc 9)
n, e = env(N); e['WAUTO'] = '1'; rc, _ = run('local1159', e); v = rc == 9; ok['x'] &= v; pr(f'X 1159 WAUTO + W: rc {rc}')
n, e = env(L7[0]); e['WAUTO'] = '1'; e['RADOUT'] += '_x'; rc, _ = run('local1159L', e, ('W', 'DX')); v = rc == 9; ok['x'] &= v; pr(f'X 1159L WAUTO + RADWC: rc {rc}')
for q in 'kvex': pr(f"H1159{q}: {'TAK' if ok[q] else 'NIE'}")
