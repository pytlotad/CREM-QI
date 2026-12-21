# Audit 1230: Ps 1S Langer orbit (1, 1/2) of track 1116 at C = 274 (everything else as 1217): Z274 = S1_ZP_k4 of 1207 with C=274;
# B274 = B1_k4 of 1217 (G1 = g_e, DARW 1 DSEL 1) with C=274.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = {l.split()[0]: l for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1207', 'runs', 'jobs1207.py')], capture_output=True, text=True, check=True).stdout.splitlines()}
l = L['S1_ZP_k4']; assert l.count(' C=137 ') == 1
z = l.replace(' C=137 ', ' C=274 ')
b = z
for a, c in ((' G1=2.00233184123 ', ' G1=2.00231930436 '), (' AEPSI=0 ', ' AEPSI=0 DARW=1 DSEL=1 ')):
    assert b.count(a) == 1, a; b = b.replace(a, c)
print('Z274' + z[z.index(' '):]); print('B274' + b[b.index(' '):])
