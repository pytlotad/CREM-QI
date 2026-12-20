# Audit 1165: one 2P1/2 (N) line of 1164 (pair mu) or 1157 (pair H, control) with start N0, E0 and TEND appended (last value wins in env).
# usage: jobs1165.py NAME PAIR(mu|H) F(F0|F1) N0 TEND [E0]   (E0 default sqrt(1 - 1/N0^2), i.e. L = 1)
import os, subprocess, sys, math
D = os.path.dirname(os.path.abspath(__file__))
name, pair, F, n0, tend = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5]
e0 = float(sys.argv[6]) if len(sys.argv) > 6 else math.sqrt(1 - 1 / (n0 * n0))
src = os.path.join(D, '..', '..', 'section-1164' if pair == 'mu' else 'section-1157', 'runs', 'jobs1164.py' if pair == 'mu' else 'jobs1157.py')
L = [l for l in subprocess.run([sys.executable, '-B', src], capture_output=True, text=True, check=True).stdout.splitlines() if l.split()[0] in ('MN_' + F, 'N_' + F)]
assert len(L) == 1; l = L[0]
print(name + ' ' + l.split(' ', 1)[1] + ' N0=%.10f E0=%.12f TEND=%s' % (n0, e0, tend))
