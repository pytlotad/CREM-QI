# Audit 1267: the 1214 spin runs (UP_k2, DN_k2, UP_k4, AP_k2; local1214) and their spinless references (P_ZP_k2, P_ZP_k4 of 1205; local1159) at C = 274.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
def lines(sec): return {l.split()[0]: l for l in subprocess.run([sys.executable, '-B', os.path.join(B, f'section-{sec}', 'runs', f'jobs{sec}.py')], capture_output=True, text=True, check=True).stdout.splitlines() if l.strip()}
L5, L14 = lines(1205), lines(1214)
for name, l, prog in [(k, L5[k], 'local1159') for k in ('P_ZP_k2', 'P_ZP_k4')] + [(k, L14[k], 'local1214') for k in ('UP_k2', 'DN_k2', 'UP_k4', 'AP_k2')]:
    assert l.count(' C=137 ') == 1; l = l.replace(' C=137 ', ' C=274 '); print(prog + ' ' + name + '_274' + l[l.index(' '):])
