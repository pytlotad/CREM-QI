# Audit 1167, POST HOC (not preregistered): subtract the analytic recoil level term of Barker-Glover, -mu^2 / (2 M_tot) (f - 1)^2 c^2 ~ -mu^2 alpha^2 / (8 n^4 M_tot) Ha
# (n-dependent, j-independent: cancels in the 2P line) from the per-level residuals of ana1167 (reads out/ana1167.txt).
import os, re
from mpmath import mpf, sqrt as ms
D = os.path.dirname(os.path.abspath(__file__)); t = open(os.path.join(D, 'out', 'ana1167.txt')).read(); OUT = []
def P(s): OUT.append(s); print(s, flush=True)
HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137)
f = lambda Jr, L: (1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5)
Nr = {}
for pair, M1 in (('H', 1836.15267343), ('Mu', 206.768282702)):
    MT = M1 + 1; mu = M1 / MT
    bg = {'P': float(-mpf(mu) ** 2 / (2 * MT) * (f(0, 2) - 1) ** 2 * 137 ** 2) * HA, 'N': float(-mpf(mu) ** 2 / (2 * MT) * (f(1, 1) - 1) ** 2 * 137 ** 2) * HA}
    P(f"{pair}: czlon odrzutu poziomu (Barker-Glover) P {bg['P']:+.4f} N {bg['N']:+.4f} MHz (P - N {bg['P'] - bg['N']:+.1e})")
    for c in ('F0', 'F1'):
        m = re.search(rf"^{pair} {c}: r_P (\S+)  r_N (\S+)", t, re.M); rp, rn = float(m.group(1)), float(m.group(2))
        Nr[pair, c] = (rp - bg['P'], rn - bg['N'])
        P(f"  {c}: r_P - BG {rp - bg['P']:+.4f}   r_N - BG {rn - bg['N']:+.4f} MHz")
    a = [(Nr[pair, 'F0'][i] + Nr[pair, 'F1'][i]) / 2 for i in (0, 1)]; Nr[pair] = a
    P(f"  srednia F: P {a[0]:+.4f}  N {a[1]:+.4f};  roznica F1-F0: P {Nr[pair,'F1'][0] - Nr[pair,'F0'][0]:+.4f}  N {Nr[pair,'F1'][1] - Nr[pair,'F0'][1]:+.4f} MHz")
P(f"Mu/H srednia F: N {Nr['Mu'][1] / Nr['H'][1]:.3f}; roznica F N {(Nr['Mu','F1'][1] - Nr['Mu','F0'][1]) / (Nr['H','F1'][1] - Nr['H','F0'][1]):.3f}")
open(os.path.join(D, 'out', 'posthoc1167.txt'), 'w').write('\n'.join(OUT) + '\n')
