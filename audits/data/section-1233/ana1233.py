# Audit 1233: spinless 1S level of track 1116 (Langer orbit (1, 1/2)) vs its Sommerfeld(mu) + BG target at C = 137 (1207, S1_ZP_k4) and C = 274
# (1230, Z274, archive): relative deviation q = (D - T) / T; r = q(274) / q(137).  Reading and target exactly as ana1207 (code executed up to the target).
import os, re, math, tarfile
D0 = os.path.dirname(os.path.abspath(__file__))
p7 = os.path.join(D0, '..', 'section-1207', 'ana1207.py'); s7 = open(p7).read(); __file__ = p7
exec(s7[s7.index('import os'):s7.index('T1, T2 = tgt(1), tgt(2)')])
OUT = []
def P(s): OUT.append(s); print(s, flush=True)
def tgtC(n, Cv):
    a = 1 / mpf(Cv); f = (1 + a ** 2 / (n - mpf(1) / 2 + ms(mpf(1) / 4 - a ** 2)) ** 2) ** mpf(-.5)
    return float(mu * mpf(Cv) ** 2 * (f - 1) + mpf(mu) / (2 * n * n)) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mpf(Cv) ** 2) * HA
assert abs(tgtC(1, 137) - tgt(1)) < 1e-9
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1233'; os.makedirs(tmp, exist_ok=True)
with tarfile.open(os.path.join(D0, '..', 'section-1230', 'runs', 'runs1230.tar.xz')) as tf: tf.extractall(tmp, members=[m for m in tf.getmembers() if m.name.endswith('Z274.txt')], filter='data')
with tarfile.open(os.path.join(D0, '..', 'section-1207', 'runs', 'runs1207.tar.xz')) as tf: tf.extractall(tmp, members=[m for m in tf.getmembers() if os.path.basename(m.name) == 'S1_ZP_k4.txt'], filter='data')
res = {}
for Cv, f in ((137, os.path.join(tmp, 'runs', 'S1_ZP_k4.txt')), (274, os.path.join(tmp, 'runs', 'Z274.txt'))):
    r = rdn(f, 1, .5); u = (r['t'] >= WL[0]) & (r['t'] <= WL[1]); Dv = av(r, 'D', *WL); T = tgtC(1, Cv); q = (Dv - T) / T; res[Cv] = q
    P(f'  C {Cv}: END bez STOP {r["ok"]}, J - 1 {float(r["J"][u].mean() - 1):+.3e}; D {Dv:+.4f} MHz, cel {T:+.4f}, D - T {Dv - T:+.4f} MHz, q {q:+.4e}')
rr = res[274] / res[137]
P(f'  r = q(274) / q(137) = {rr:.4f} (wzgledna stala: 1; 1/C^2: 0,25)')
cls = 'relatywistyczna (1/C^2 wzglednie)' if 0.2 <= rr <= 0.3 else ('stala wzgledna (dynamika / numeryka)' if 0.85 <= rr <= 1.15 else 'inna')
P(f'H1233c (klasyfikacja): {cls}')
P('kanaly: bieg bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(D0, 'out', 'ana1233.txt'), 'w').write('\n'.join(OUT) + '\n')
