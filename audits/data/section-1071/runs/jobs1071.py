# Audit 1071: job list (no trailing spaces).  Program ../section-1065/local1065.cpp unchanged.  1070 elliptic lines with TEND=1440000, names *_T4:
# H3 k 0.125 F=0, F=1; H3 k 0.25 F=0 (control).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L70 = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1070', 'runs', 'jobs1070.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
out = []
for x in L70:
    nm = x.split()[0]
    if nm.startswith('H3_') and (nm.endswith('_k0125') or nm == 'H3_P_F_H_F0_n3_L4_q10_k025'):
        assert ' TEND=360000 ' in x; out.append(x.replace(nm, nm + '_T4', 1).replace(' TEND=360000 ', ' TEND=1440000 '))
print('\n'.join(out))
