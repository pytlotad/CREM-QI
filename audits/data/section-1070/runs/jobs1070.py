# Audit 1070: job list (no trailing spaces).  Program ../section-1065/local1065.cpp unchanged.  1069 k 0.5 lines with KAPPA = k x KAPPA(k 1):
# H3 (3D3/2, elliptic) k 0.125 / 0.25, H5 (3D5/2, circular) k 0.25; F=0, F=1.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); K1 = -2.001089234e-07
L69 = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1069', 'runs', 'jobs1069.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
out = []
for x in L69:
    nm = x.split()[0]
    if not nm.endswith('_k05'): continue
    ks = (('k0125', 0.125), ('k025', 0.25)) if nm.startswith('H3_') else (('k025', 0.25),)
    for tag, k in ks:
        assert ' KAPPA=-1.000544617e-07 ' in x
        out.append(x.replace(nm, nm[:-3] + tag, 1).replace(' KAPPA=-1.000544617e-07 ', f' KAPPA={k * K1:.10e} '))
print('\n'.join(out))
