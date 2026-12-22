# Audit 1254: pair of unequal masses M1 = 3, M2 = 1 (mu 0.75, mu/M = 3/16) WITHOUT SPIN, line B080 of 1186 (Ps, local1159 WAUTO 1 unchanged),
# changed only: M1 1 -> 3, GAM ~ mu (3.781558e-9 x 1.5), KAPPA = KAPR = -U0.  U0 = 0.8 / 1.25 x f U*, f = 1 - 2 mu/M = 0.625,
# U* = U*(Ps; 2, 1) x mu/0.5 = 8.90528e-8 x 1.5 = 1.335792e-7 Ha (same alpha as 1186).  TEND 200 000 (set on the line; overrides earlier TEND).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
ls = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1186', 'runs', 'jobs1186.py')], capture_output=True, text=True, check=True).stdout.splitlines()
def sub(s, a, b, n=1): assert s.count(a) == n, (a, s.count(a)); return s.replace(a, b)
body = [l for l in ls if l.startswith('B080 ')][0].split(' ', 1)[1]
body = sub(body, ' M1=1.000000000 ', ' M1=3.000000000 '); body = sub(body, ' GAM=3.781558e-09 ', ' GAM=5.672337e-09 ')
FU = 0.625 * 1.335792e-7
for tag, f in (('K080', .8), ('K125', 1.25)):
    u = f * FU; s = sub(body, 'KAPPA=-7.124224e-08', f'KAPPA={-u:.6e}'); s = sub(s, 'KAPR=-7.124224e-08', f'KAPR={-u:.6e}')
    print(tag + ' ' + s + ' TEND=200000')
