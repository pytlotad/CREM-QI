# Audit 1168: track-1116 2P lines for a FICTITIOUS pair M1 = 50 m_e, G1 = g_mu (1164 muonium lines with M1 and GAM replaced; WAUTO 1 gives W, DX from masses).
# usage: jobs1168.py NAME(XP_F0|XP_F1|XN_F0|XN_F1) TEND [N0 [E0]]   (N0, E0 appended, last value wins in env; E0 default sqrt(1 - 1/N0^2) for N)
import os, subprocess, sys, math
D = os.path.dirname(os.path.abspath(__file__))
name, tend = sys.argv[1], sys.argv[2]
M1 = 50.0; GAM = 7.559e-9 * (M1 / (M1 + 1)) / (1836.15267343 / 1837.15267343)
L = [l for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1164', 'runs', 'jobs1164.py')], capture_output=True, text=True, check=True).stdout.splitlines() if l.split()[0] == 'M' + name[1:]]
assert len(L) == 1; l = L[0]
for a, b in ((' M1=206.768282702 ', ' M1=%.9f ' % M1), (' GAM=7.526715e-09 ', ' GAM=%.6e ' % GAM)):
    assert l.count(a) == 1, a; l = l.replace(a, b)
l = name + ' ' + l.split(' ', 1)[1] + ' TEND=%s' % tend
if len(sys.argv) > 3:
    n0 = float(sys.argv[3]); e0 = float(sys.argv[4]) if len(sys.argv) > 4 else math.sqrt(1 - 1 / (n0 * n0)); l += ' N0=%.10f E0=%.12f' % (n0, e0)
print(l)
