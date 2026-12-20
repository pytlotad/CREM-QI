# Audit 1187: as 1186 (Ps without spin, n 2 L 1, local1159 WAUTO 1 unchanged), SRET 0, U0 = KAPPA = KAPR = 0.5 / 0.8 / 1.25 x U*_sr,
# U*_sr = U*/2 = 4.45264e-8 Ha (self-reaction only, 1185 R3).  TEND 200 000 (set on the line; overrides earlier TEND).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
ls = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1186', 'runs', 'jobs1186.py')], capture_output=True, text=True, check=True).stdout.splitlines()
def sub(s, a, b, n=1): assert s.count(a) == n, (a, s.count(a)); return s.replace(a, b)
body = [l for l in ls if l.startswith('B080 ')][0].split(' ', 1)[1]
US = 4.45264e-8
for tag, f in (('S050', .5), ('S080', .8), ('S125', 1.25)):
    u = f * US; s = sub(body, 'KAPPA=-7.124224e-08', f'KAPPA={-u:.6e}'); s = sub(s, 'KAPR=-7.124224e-08', f'KAPR={-u:.6e}')
    print(tag + ' ' + s + ' TEND=200000')
