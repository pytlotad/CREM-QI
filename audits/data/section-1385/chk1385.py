# Audit 1385: 1s stability recipe for two-body pairs (Model.md section 6.5).  Checks: R1 every number of the recipe stands literally in Model.md
# of the prereg commit (git show <rev>:Model.md, REV env, default HEAD); R2 every cited audit [N] has its own row "(N;" or paragraph "**Audyt N"
# there; R3 the pair table covers H, anti-H, Mu (F = 0 / F = 1), Ps (p / o) and true muonium (para / orto).  python3 -B chk1385.py -> out/chk1385.txt.
import os, re, subprocess
DD = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(DD, '..', '..', '..')); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
rev = os.environ.get('REV', 'HEAD'); M = subprocess.run(['git', '-C', ROOT, 'show', f'{rev}:Model.md'], capture_output=True, text=True, check=True).stdout
rc = open(os.path.join(DD, 'przepis1385.md'), encoding='utf-8').read()
NUMS = ['(2/3)α³μ(1 + e²/2)/(nL⁵)', '5,70·10⁻⁶ Ha', '1,139·10⁻⁵ Ha', '0,50027', 'R = U₀t', '1,000073', '0,999906', '0,500007',
        '0,81 a 0,84', '0,82–0,83', '250,3 ps / 283,0 ns', '125,161446 ps', '142,045709 ns', '125,142(27) ps', '142,037(26) ns',
        '1,3–2,5·10⁻³', '1,1–2,2·10⁻⁶', 'R 1,1196', 'R 1,1190', '0,6053 ps', '0,6870 ns']
miss_r = [n for n in NUMS if n not in rc]; miss_m = [n for n in NUMS if n not in M]
P(f'R1 liczby: {len(NUMS)}; brak w przepisie {miss_r}; brak w Model.md ({rev}) {miss_m}')
r1 = not miss_r and not miss_m
cit = sorted({int(x) for g in re.findall(r'\[([0-9, ]+)\]', rc) for x in g.split(',')})
miss_a = [n for n in cit if f'({n};' not in M and f'**Audyt {n} ' not in M]
P(f'R2 przywolane audyty {cit}; bez wiersza ani akapitu w Model.md: {miss_a}'); r2 = not miss_a
rows = [l for l in rc.splitlines() if l.startswith('| ') and not l.startswith('| para') and not l.startswith('|---')]
need = [('wodór e⁻p', 'F = 0 / F = 1'), ('antywodór', 'F = 0 / F = 1'), ('muonium', 'F = 0 / F = 1'), ('Ps, p-Ps / o-Ps', 'p-Ps / o-Ps'), ('prawdziwe mionium', 'para / orto')]
got = [(a, any(a in r and b in r for r in rows)) for a, b in need]
P('R3 pary w tabeli (z kanalami): ' + ', '.join(f'{a}: {g}' for a, g in got)); r3 = all(g for _, g in got) and len(rows) == len(need)
P(f'R1 (GLOWNA): {"TAK" if r1 else "NIE"}'); P(f'R2: {"TAK" if r2 else "NIE"}'); P(f'R3: {"TAK" if r3 else "NIE"}')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'chk1385.txt'), 'w').write('\n'.join(OUT) + '\n')
