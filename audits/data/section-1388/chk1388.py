# Audit 1388: U*/|E_n| = (4/3) alpha^3 n (1 + e^2/2)/L^5 (not alpha) -- check against the numbers of 1185 / 1254 (mpmath-free, double), count the
# occurrences of the old text in Model.md of a given revision (REV, default HEAD), and (POST=1) the new state of the working tree.
import os, subprocess, math
DD = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(DD, '..', '..', '..')); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
a = 7.2973525693e-3
def ratio(n, L, pw):
    e2 = 1 - (L / n) ** 2
    return (4 / 3) * a ** pw * n * (1 + e2 / 2) / L ** 5
ps, h = 5.70e-6 / 0.25, 1.139e-5 / (0.5 * 0.999455679)   # 1185: U* Ps 1S, H 1S; |E_1| = mu/2 Ha
for pw in (1, 3):
    P(f'alfa^{pw}: 1S (n 1, L 1/2) {ratio(1, 0.5, pw):.4e}, (n 2, L 1) {ratio(2, 1, pw):.4e}')
P(f'z 1185: Ps U*/|E_1| {ps:.4e}, H {h:.4e}; 1254: (n 2, L 1) 1,426e-6')
r1 = abs(ratio(1, 0.5, 3) / ps - 1) < 5e-3 and abs(ratio(1, 0.5, 3) / h - 1) < 5e-3 and abs(ratio(2, 1, 3) / 1.426e-6 - 1) < 5e-3
r1n = abs(ratio(1, 0.5, 1) / ps - 1) < 0.5
rev = os.environ.get('REV', 'HEAD'); M = subprocess.run(['git', '-C', ROOT, 'show', f'{rev}:Model.md'], capture_output=True, text=True, check=True).stdout
old = M.count('(4/3)α n'); P(f'Model.md ({rev}): "(4/3)α n" {old}, "(4/3)α³ n" {M.count("(4/3)α³ n")}')
P(f'R1 (GLOWNA): {"TAK" if r1 and not r1n else "NIE"} (alfa^3 odtwarza 1185 i 1254 do 0,5 %, alfa nie)')
P(f'R2: {"TAK" if old == 4 else "NIE"} (4 wystapienia starego zapisu przed poprawka)')
if os.environ.get('POST'):
    W = open(os.path.join(ROOT, 'Model.md'), encoding='utf-8').read()
    P(f'po poprawce: "(4/3)α n" {W.count("(4/3)α n")}, "(4/3)α³ n" {W.count("(4/3)α³ n")}, "(4/3)α³·n" {W.count("(4/3)α³·n")}')
    P(f'R3: {"TAK" if W.count("(4/3)α n") == 0 and W.count("(4/3)α³ n") == 4 else "NIE"} (stary zapis 0, nowy 4)')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'chk1388' + ('_po' if os.environ.get('POST') else '') + '.txt'), 'w').write('\n'.join(OUT) + '\n')
