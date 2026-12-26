# Audit 1372: split of import #5 (principle III) -- ensemble proportions from Langer-length cells vs single-configuration choice.  Rules D1-D3.
# python3 -B chk1372.py -> out/chk1372.txt.  ENV: NOWRITE.
import os, re, numpy as np
from fractions import Fraction as Fr
DD = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(DD, '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
# D2: cells.  |S| density on [0, 2] = |S|/2 for two unit vectors; singlet cell [0, 1]
anal = Fr(1, 2) * Fr(1, 2)          # int_0^1 x/2 dx = 1/4
rng = np.random.default_rng(1372); N = 1_000_000; ok2 = anal == Fr(1, 4)
for ch in ('p-Ps / o-Ps (e+, e-)', 'wodor F = 0 / F = 1 (e-, p)'):
    c = rng.uniform(-1, 1, N); S = np.sqrt(2 + 2 * c)
    cell = float(np.mean(S < 1)); born = float(np.mean((1 - c) / 4)); step = float(np.mean(c < -.5)); dif = float(np.mean(np.abs((1 - c) / 4 - (c < -.5))))
    sig = np.sqrt(.25 * .75 / N); ok = abs(cell - .25) <= 3 * sig and abs(born - .25) <= 3 * np.std((1 - c) / 4) / np.sqrt(N) and abs(step - .25) <= 3 * sig
    ok2 &= ok
    P(f'D2 {ch}: komorki analitycznie {anal}; MC komorki {cell:.5f}, Born (1 - cos)/4 {born:.5f}, schodek {step:.5f} (sigma {sig:.1e}); '
      f'srednia |Born - schodek| na pare {dif:.4f}; singlet : tryplet = {cell:.4f} : {1 - cell:.4f} -> {"TAK" if ok else "NIE"}')
model = open(os.path.join(ROOT, 'Model.md')).read(); art = open(os.path.join(ROOT, 'Artykul.md')).read()
nums = ['5·10⁻¹⁰', '0,27–0,42', '≤ 0,001', '0,028', '0,833 : 0,167']
d3 = all(n in model for n in nums); P('D3: ' + ', '.join(f'{n}: {n in model}' for n in nums) + f' -> {"TAK" if d3 else "NIE"}')
old = '| wybór stanu przy powstaniu (#5) |' in art
rows = [l for l in art.split('\n') if l.startswith('| proporcje zespołu') or l.startswith('| wybór dla pojedynczej konfiguracji')]
ra = [l for l in rows if l.startswith('| proporcje zespołu')]; rb = [l for l in rows if l.startswith('| wybór dla pojedynczej')]
d1a = len(ra) == 1 and 'wyprowadzone' in ra[0] and all(k in ra[0] for k in ('476', '610', '619', '1370'))
d1b = len(rb) == 1 and '#5' in rb[0] and all(k in rb[0] for k in ('496', '602', '1054'))
z3 = art[art.index('### Zasada III'):art.index('### Zasada IV')]; d1c = '1372' in z3
d1 = (not old) and d1a and d1b and d1c
P(f'D1: stary wiersz obecny {old}; wiersz (a) {d1a}; wiersz (b) {d1b}; zdanie przy zasadzie III {d1c}')
P(f'D1 (GLOWNA): {"TAK" if d1 else "NIE"}'); P(f'D2: {"TAK" if ok2 else "NIE"}'); P(f'D3: {"TAK" if d3 else "NIE"}')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'chk1372.txt'), 'w').write('\n'.join(OUT) + '\n')
