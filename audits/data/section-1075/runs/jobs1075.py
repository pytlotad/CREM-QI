# Audit 1075: job list (no trailing spaces).  Program ../section-1065/local1065.cpp (SPHI unset).  1073 lines with DX=0.2000, names *_dx02.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L73 = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1073', 'runs', 'jobs1073.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
out = []
for x in L73:
    nm = x.split()[0]; assert ' DX=0.4000 ' in x
    out.append(x.replace(nm, nm + '_dx02', 1).replace(' DX=0.4000 ', ' DX=0.2000 '))
print('\n'.join(out))
