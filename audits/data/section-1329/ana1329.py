# Audit 1329: rules R1-R4 (R5 = validation of the author).  python3 -B ana1329.py -> out/ana1329.txt
import os, re, collections
H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, 'out'); RU = os.path.join(O, 'runs')
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rd(*p): return open(os.path.join(*p)).read()
reg = dict((l.split()[3], l.split()[4]) for l in rd(O, 'regression1329.txt').splitlines() if l.startswith('old vs new'))
P('== regresja: ' + ', '.join(f'{k} {v}' for k, v in reg.items()))
r1 = all(reg[t] == 'SAME' for t in ('1', '2', 'L2', '6'))
def sig(t): s = [l for l in t.splitlines() if 'sigma_capture' in l]; return s[0][:120] if s else '(brak)'
for t in ('5Ps', '5H'):
    o, n = (rd(RU, v, t, 'out.txt') for v in ('old', 'new')); eo, en = (rd(RU, v, t, 'err.txt') for v in ('old', 'new'))
    P(f'  {t}: out {"=" if o == n else "ROZNE"}, err {"=" if eo == en else "ROZNE"}; old {sig(o)}'); P(f'        new {sig(n)}')
    for l in en.splitlines():
        if 'EVENT_BUDGET1329' in l: P('        new ' + l)
    if o != n:
        dl = [l for l in set(o.splitlines()) ^ set(n.splitlines())][:12]
        for l in dl: P('        diff: ' + l[:160])
r2 = reg['5Ps'] == 'SAME' and reg['5H'] == 'SAME'
X1, X2 = (os.path.join(RU, 'ex', t) for t in ('X1', 'X2'))
def split(d): t = rd(d, 'out.txt').splitlines(); return [l for l in t if not l.startswith('CAPDUMP')], collections.Counter(l for l in t if l.startswith('CAPDUMP'))
s1, c1 = split(X1); s2, c2 = split(X2)
r3a = s1 == s2 and c1 == c2 and rd(X1, 'err.txt') == rd(X2, 'err.txt') and rd(X1, 'rc.txt') == rd(X2, 'rc.txt')
sx = sig('\n'.join(s1)); r3 = r3a and 'sigma_capture = 111.396 +/- 54.0272' in sx
P(f'== R3 (GLOWNA): X1 = X2 {r3a}; {sx}')
for l in rd(X1, 'err.txt').splitlines():
    if 'EVENT_BUDGET1329' in l: P('   X1 ' + l)
leg = os.path.join(RU, 'ex', 'LEG'); r4 = rd(leg, 'out.txt') == rd(RU, 'old', '5Ps', 'out.txt') and rd(leg, 'err.txt') == rd(RU, 'old', '5Ps', 'err.txt')
P(f'== R4: LEG (CREM_INTERACTION_STEP_BUDGET=0) = old 5Ps: {r4}')
ph = os.path.join(RU, 'ex', 'P5H'); st = [l for l in rd(ph, 'err.txt').splitlines() if l.startswith('STEP1327')]
ss = sorted(int(re.search(r'steps=(\d+)', l).group(1)) for l in st); g1 = sum(' gate=1 ' in l for l in st)
P(f'== P5H (wodor, N 2000 jawnie): przebiegi {len(st)}, gate=1 {g1}, kroki mediana {ss[len(ss) // 2] if ss else 0}, max {ss[-1] if ss else 0}')
P(f'   P5H out = new 5H: {rd(ph, "out.txt") == rd(RU, "new", "5H", "out.txt")}')
P(f'R1: {"TAK" if r1 else "NIE"}'); P(f'R2: {"TAK" if r2 else "NIE"}'); P(f'R3 (GLOWNA): {"TAK" if r3 else "NIE"}'); P(f'R4: {"TAK" if r4 else "NIE"}')
P('R5: walidacja autora (runs/val.sh)')
open(os.path.join(O, 'ana1329.txt'), 'w').write('\n'.join(OUT) + '\n')
