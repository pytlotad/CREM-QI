# Audit 1282: sources of the numbers in the summary row of the principle-I balance (prereg1282.txt) -> out/chk1282.txt
import os
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..'); OUT = []
S = [('section-1273/out/ana1273.txt', 'J_b 1.5422'), ('section-1273/out/ana1273.txt', 'J_b 1.5425'), ('section-1274/out/mod1274.txt', 'J_b 1.5046'),
     ('section-1275/out/mod1275.txt', 'dolna granica basenu n = 1 0.3774'), ('section-1275/out/ana1275.txt', '+0.006) T'), ('section-1275/out/ana1275.txt', '+0.012) T'),
     ('section-1276/out/post1276.txt', '1.41e-43'), ('section-1277/out/bz1277.txt', 'Rm 0.499766'), ('section-1277/out/bz1277.txt', 'RE -0.000010'),
     ('section-1278/out/chk1278.txt', 'R2 (czestosc Comptona wypada'), ('section-1280/out/chk1280.txt', 'kappa - 1 = 9.9e-6'), ('section-1280/out/chk1280.txt', 'kappa - 1 = -5.39e-5')]
ok = True
for f, t in S:
    g = t in open(os.path.join(B, f)).read(); ok &= g; OUT.append(f'{f}: "{t}" -> {"T" if g else "N"}')
OUT.append(f'R1: {"TAK" if ok else "NIE"}'); print('\n'.join(OUT)); open(os.path.join(D, 'out', 'chk1282.txt'), 'w').write('\n'.join(OUT) + '\n')
