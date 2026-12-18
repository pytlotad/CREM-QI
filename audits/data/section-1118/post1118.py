# Audit 1118 POST HOC: L of the relative orbit (x = L - Lcm - 1) and D per 1e4 window in 1117 runs (SRET 0) and 1111 N; D change predicted from x
# with the fine-structure slope -21 600 MHz per unit L (1104).  Same env as ana1118.py.
import os, math, numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ana1118.py')).read().split("H = {}; pr")[0])
for k, path in (('N', os.path.join(A11, 'N_F0.txt')), ('A225', os.path.join(A17, 'A225_F0.txt')), ('A125', os.path.join(A17, 'A125_F0.txt')), ('B080', os.path.join(A17, 'B080_F0.txt'))):
    r = rd(path, 1., 1); out = []
    for a in range(0, 50000, 10000): w = (a, a + 1e4); out.append(f"{a // 1000}-{a // 1000 + 10}: x {av(r, 'x', *w):+.3e}, D {av(r, 'D', *w):.2f}")
    print(f"{k} F0: " + ';  '.join(out))
