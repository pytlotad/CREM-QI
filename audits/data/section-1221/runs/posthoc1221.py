# Audit 1221 post hoc (not a rule): action N = J_r + sqrt(L^2 + 2 beta) of every plateau vs nearest mode level n_r + 1/2 + sqrt(m^2 + 2 beta).
import math, re, os
D = os.path.dirname(os.path.abspath(__file__)) + '/..'; out = []
lv = sorted((nr + .5 + math.sqrt(m * m + .4), nr, m) for nr in range(6) for m in range(7))
for l in open(D + '/out/ana1221.txt'):
    if 'plateau tak' in l:
        J = float(re.search(r'J_r ([\d.]+)', l).group(1)); L = float(re.search(r'L ([\d.]+)', l).group(1)); N = J + math.sqrt(L * L + .4)
        b = min(lv, key=lambda x: abs(x[0] - N)); out.append(f'{l.split(":")[0].strip()}: J_r {J:.3f} L {L:.3f} N {N:.4f}; najblizszy poziom modu {b[0]:.4f} ({b[1]},{b[2]}) dN {N - b[0]:+.4f}')
print('\n'.join(out)); open(D + '/out/posthoc1221.txt', 'w').write('\n'.join(out) + '\n')
