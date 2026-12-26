# Audit 1359: checks of the reorganised section 3.1 of the prototype draft (PL / EN).  C2: each reference 1351-1358 present in PL and EN.
# C3: each number of the new pairs table equals a number in its source output (rounded to the printed digits).  Word counts of section 3.1
# (git HEAD before the edit vs working tree).  python3 -B chk1359.py -> out/chk1359.txt.  ENV: NOWRITE.
import os, re, subprocess
DD = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(DD, '..', '..', '..')); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rd(p): return open(os.path.join(ROOT, p), encoding='utf-8').read()
def sec(t, a, b): return t[t.index(a):t.index(b)]
ok2 = True
for f in ('Artykul-prototyp.md', 'Artykul-prototyp-en.md'):
    t = rd(f); refs = set(int(x) for g in re.findall(r'\[([0-9, ]+)\]', t) for x in re.findall(r'\d+', g))
    miss = [n for n in range(1351, 1359) if n not in refs]; ok2 &= not miss; P(f'C2 {f}: brak odwolan {miss}')
SRC = {k: rd(f'audits/data/section-{k}/out/ana{k}.txt') for k in (1351, 1355, 1356, 1357, 1358)}
NUMS = {k: [float(x) for x in re.findall(r'[-+]?\d+\.\d+', v)] for k, v in SRC.items()}
TAB = [(-0.000013, 6, 1358), (1.1196, 4, 1351), (1.1196, 4, 1355), (-0.5000, 4, 1358), (-0.4956, 4, 1358), (1.1189, 4, 1351), (1.1190, 4, 1351),
       (1.1190, 4, 1356), (-0.00003, 5, 1358), (1.0795, 4, 1357), (1.0790, 4, 1357), (0.472, 3, 1358), (0.469, 3, 1358), (1.1734, 4, 1357), (1.0911, 4, 1357),
       (0.84, 2, 1357), (0.85, 2, 1357)]
ok3 = True
for v, d, k in TAB:
    hit = any(round(x, d) == round(v, d) for x in NUMS[k]); ok3 &= hit; P(f'C3 {v:+.{d}f} w ana{k}.txt: {"TAK" if hit else "NIE"}')
for f, a, b in (('Artykul-prototyp.md', '### 3.1.', '### 3.2.'), ('Artykul-prototyp-en.md', '### 3.1.', '### 3.2.')):
    old = subprocess.run(['git', '-C', ROOT, 'show', f'HEAD:{f}'], capture_output=True, text=True, check=True).stdout
    P(f'slowa 3.1 {f}: przed {len(sec(old, a, b).split())}, po {len(sec(rd(f), a, b).split())}')
P(f'C2: {"TAK" if ok2 else "NIE"}'); P(f'C3: {"TAK" if ok3 else "NIE"}')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'chk1359.txt'), 'w').write('\n'.join(OUT) + '\n')
