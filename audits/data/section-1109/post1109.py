# Audit 1109 POST HOC: damping of the swings of x = L - Lcm - 1 and J - 2 about the target; S2 (1107) and D (1108): the same with BETA 8e-4.
# O7=<unpacked runs1107> O8=<unpacked runs1108> python3 -B post1109.py > out/post1109.txt
import os, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(D, 'ana1109.py')).read(); exec(src[:src.index('R = {')])
F = [(k, os.path.join(RUNS, k + '.txt')) for k in ('Z_F0', 'Z_F1', 'B_F0', 'B_F1', 'Y_F0', 'Y_F1')] + [('S2_F0 (8e-4)', os.path.join(os.environ['O7'], 'S2_F0.txt')), ('S2_F1 (8e-4)', os.path.join(os.environ['O7'], 'S2_F1.txt')), ('D_F0 (8e-4)', os.path.join(os.environ['O8'], 'D_F0.txt')), ('D_F1 (8e-4)', os.path.join(os.environ['O8'], 'D_F1.txt'))]
pr('rozrzut (odch. std) w oknach 50 000 j.a., x 1e-6: x (gora), J (dol)')
for k, p in F:
    c, _ = rd(p); t = c['t']; x = c['L'] - c['Lcm'] - 1
    for nm, y in (('x', x), ('J', c['J_tot'])): pr(f'  {k:13s} {nm}: ' + ' '.join(f'{1e6 * y[(t >= a) & (t < a + 5e4)].std():8.1f}' for a in np.arange(0, t[-1] - 4e4, 5e4)))
    w = [(a + 25e3, x[(t >= a) & (t < a + 5e4)].std()) for a in np.arange(25e4, 5e5 - 1, 5e4)]; a, v = np.array(w).T; pr(f'  {k:13s} gasniecie x w t 250 000 - 500 000: wykladniczo, czas {-1 / np.polyfit(a, np.log(v), 1)[0]:.3g} j.a.;  potegowo, wykladnik {np.polyfit(np.log(a), np.log(v), 1)[0]:+.2f}')
pr('wzor bez dopasowania: A ~ (e^{BETA t / T} - 1)^{-1/2}, dla BETA 0 A ~ t^{-1/2};  T = 16 pi / mu (jedno przejscie na obieg);  rozrzut J, okno 450 - 500 tys. / okno a')
TT = 16 * np.pi / (1836.15267343 / 1837.15267343); g = lambda b, t: t ** -.5 if b == 0 else np.expm1(b * t / TT) ** -.5
for (k, p), b in zip(F, [0, 0, 2e-4, 2e-4, 0, 0] + [8e-4] * 4):
    c, _ = rd(p); t = c['t']; sd = lambda a: c['J_tot'][(t >= a) & (t < a + 5e4)].std(); pr(f'  {k:13s} ' + '  '.join(f'a {a / 1e3:.0f} tys.: bieg {sd(45e4) / sd(a):.3f} wzor {g(b, 475e3) / g(b, a + 25e3):.3f}' for a in (10e4, 15e4, 25e4)) + (f'  | 950 - 1000 / 450 - 500 tys.: bieg {sd(95e4) / sd(45e4):.4f} wzor {g(b, 975e3) / g(b, 475e3):.4f}' if t[-1] > 9e5 else ''))
