# Audit 1389: balance "threshold is not stability" per channel (H F = 0 / F = 1, p-Ps / o-Ps).  Checks on bilans1389.md: R1 every quoted number
# or phrase stands literally in Model.md of the prereg commit (REV, default HEAD); R2 every cited audit [N] has a row "(N;" or a paragraph
# "**Audyt N"; R3 the table has the four channels and, for each, the four columns filled with a source; R4 the logic: some channel holds in mode Z
# (or above U*) and still decays (Ps), and some channel breaks below U* in a loss mode yet has no decay channel (H).  -> out/chk1389.txt.
import os, re, subprocess
DD = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(DD, '..', '..', '..')); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
rev = os.environ.get('REV', 'HEAD'); M = subprocess.run(['git', '-C', ROOT, 'show', f'{rev}:Model.md'], capture_output=True, text=True, check=True).stdout
B = open(os.path.join(DD, 'bilans1389.md'), encoding='utf-8').read()
NUMS = ['U₀ 2·10⁻⁷ Ha H / 4·10⁻⁶ Ha Ps', 'J −0,0136', 'J −1,2·10⁻⁴', 'wodór F = 0 / F = 1 trzyma', 'wodór 1S trzyma w F = 0 / F = 1',
        '0,8·U* pęka', 'ΔJ −1,349·10⁻²', 'pęknięcie między 0,8 a 1,25·U*_sr', 'stosunek temp p/o 1,0001', 'p/o 1,0002', '125,161446 ps',
        '142,045709 ns', '0,8·f U* pęka', '1,25·f U* trzyma', '10/10 biegów z zatrzaskiem', 'U₀ 1·10⁻⁶']
alias = {'U₀ 2·10⁻⁷ Ha H / 4·10⁻⁶ Ha Ps': ['U₀ 2·10⁻⁷ Ha', 'U₀ 4·10⁻⁶ Ha'], 'U₀ 1·10⁻⁶': ['1·10⁻⁶ Ha']}
miss_m = [n for n in NUMS if n not in M]
miss_b = [n for n in NUMS if not (n in B or all(x in B for x in alias.get(n, [n])))]
P(f'R1 cytaty: {len(NUMS)}; brak w Model.md ({rev}) {miss_m}; brak w bilansie {miss_b}'); r1 = not miss_m and not miss_b
cit = sorted({int(x) for g in re.findall(r'\[([0-9, ]+)\]', B) for x in g.split(',')})
miss_a = [n for n in cit if f'({n};' not in M and f'**Audyt {n} ' not in M]
P(f'R2 przywolane audyty {cit}; bez wiersza ani akapitu: {miss_a}'); r2 = not miss_a
rows = [l for l in B.splitlines() if l.startswith('| ') and not l.startswith('| kanał') and not l.startswith('|---')]
chans = ['wodór F = 0', 'wodór F = 1', 'p-Ps', 'o-Ps']
ok3 = len(rows) == 4 and all(any(r.startswith('| ' + c + ' |') for r in rows) for c in chans)
cells = [[c.strip() for c in r.strip('|').split('|')] for r in rows]
ok3 = ok3 and all(len(c) == 5 and all(c[i] for i in range(5)) and all('[' in c[i] for i in (1, 2, 3)) for c in cells)
P(f'R3 kanaly {[c[0] for c in cells]}, kolumny ze zrodlem w kazdej komorce 2-4: {ok3}'); r3 = ok3
ps = [c for c in cells if c[0] in ('p-Ps', 'o-Ps')]; hh = [c for c in cells if c[0].startswith('wodór')]
r4 = all('wychwyt' in c[2] or 'jak p-Ps' in c[2] for c in ps) and all('τ' in c[3] for c in ps) and all('nietrwały' in c[4] for c in ps) \
     and any('pęka' in c[1] for c in hh) and all('brak' in c[3] for c in hh)
P(f'R4 logika: Ps trzyma w trybie Z i ma kanal rozpadu (nietrwaly); wodor peka pod progiem w trybie strat i nie ma kanalu: {r4}')
for k, v in (('R1 (GLOWNA)', r1), ('R2', r2), ('R3', r3), ('R4', r4)): P(f'{k}: {"TAK" if v else "NIE"}')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'chk1389.txt'), 'w').write('\n'.join(OUT) + '\n')
