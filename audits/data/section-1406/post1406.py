# Audit 1406, post hoc (not a verdict): term growth of the rule-B sum and the frequency ratio of the midpoint torus harmonic to the transition.
import numpy as np
exec(open(__file__.replace('post1406.py', 'p1406.py')).read().split('out = []')[0])
cum = 0
for n2 in range(2, 4001):
    X, Y = XY((1 + n2) / 2.0, 1.0, n2 - 1); S = (X + Y) ** 2 / 8; dE = 0.5 - 0.5 / n2 ** 2; c = 2 / 3 * S / dE; cum += c
    if n2 in (2, 3, 4, 5, 6, 8, 10, 12, 14, 15, 20, 30, 50, 100, 300, 1000, 4000):
        print(n2, 'wyraz %.5f' % c, 'suma %.4f' % cum, 'tau*omega_m/dE %.4f' % ((n2 - 1) / ((1 + n2) / 2) ** 3 / dE))
