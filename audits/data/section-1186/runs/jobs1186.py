# Audit 1186: Ps (M1 = 1) WITHOUT SPIN on the 2P-type ellipse (n 2, L 1: N0 2, E0 0.8660254038) of track 1116, local1159 WAUTO 1 (unchanged),
# line ZP of 1169 with E0 changed.  K: control as 1169 (SRET 1, U0 2e-7).  B080 / A125 / A225: premise Z1 of 1117 (SRET 0),
# U0 = KAPPA = KAPR = 0.8 / 1.25 / 2.25 x U*(Ps; n 2, L 1) = (2/3) alpha^3 mu (1 + e^2/2)/(n L^5) = 8.90528e-8 Ha (1185).  TEND 100 000.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
l = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1169', 'runs', 'jobs1169.py'), 'ZP', '100000'], capture_output=True, text=True, check=True).stdout.strip()
def sub(s, a, b, n=1): assert s.count(a) == n, (a, s.count(a)); return s.replace(a, b)
l = sub(l, ' E0=0.0000000000 ', ' E0=0.8660254038 '); l = sub(l, ' E0=0.000000000000 ', ' E0=0.866025403784 ')
body = l.split(' ', 1)[1]
US = 8.90528e-8
print('K ' + body)
for tag, f in (('B080', .8), ('A125', 1.25), ('A225', 2.25)):
    u = f * US; s = sub(body, ' SRET=1 ', ' SRET=0 '); s = sub(s, 'KAPPA=-2e-07', f'KAPPA={-u:.6e}'); s = sub(s, 'KAPR=-2e-07', f'KAPR={-u:.6e}')
    print(tag + ' ' + s)
