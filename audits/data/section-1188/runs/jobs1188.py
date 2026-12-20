# Audit 1188: as 1186 (Ps without spin, n 2 L 1, local1159 WAUTO 1 unchanged, SRET 0) with XRET 0: the mutual LW field of the pair stays retarded
# (not time-symmetrized), so the pair radiates self-reaction + mutual term = full pair dipole power.  U0 = 0.8 / 1.25 / 2.25 x U* = 8.90528e-8 Ha.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
ls = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1186', 'runs', 'jobs1186.py')], capture_output=True, text=True, check=True).stdout.splitlines()
def sub(s, a, b, n=1): assert s.count(a) == n, (a, s.count(a)); return s.replace(a, b)
for l in ls:
    tag, body = l.split(' ', 1)
    if tag in ('B080', 'A125', 'A225'): print('X' + tag[1:] + ' ' + sub(body, ' XRET=1 ', ' XRET=0 '))
