# Audit 1084: job list.  1076 lines F_n3_L6 / F_n2_L4 (pure MODE 1, TEND 3e4) + EAVG=1 with N0 = n + d; P3_* with E0 0.15 (pericentre cycles).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
X = {l.split()[0]: l.rstrip() for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1076', 'runs', 'jobs1076.py')], capture_output=True, text=True, check=True).stdout.split('\n') if l.strip()}
DS = ('-1e-3', '-2.5e-4', '-5e-5', '-2e-5', '+2e-5', '+5e-5', '+2.5e-4', '+1e-3')
def mk(nm, base, n0, e0):
    t = [f'N0={n0:.10f}' if a.startswith('N0=') else f'E0={e0}' if a.startswith('E0=') else a for a in X[base].split()[1:]]; return ' '.join([nm] + t + ['EAVG=1'])
out = [mk(f'C3_d{d}', 'F_n3_L6', 3 + float(d), '0.0') for d in DS] + [mk(f'C2_d{d}', 'F_n2_L4', 2 + float(d), '0.0') for d in DS]
out += [mk(f'P3_d{d}', 'F_n3_L6', 3 + float(d), '0.15') for d in ('-1.24e-4', '+0', '+1.24e-4')]
print('\n'.join(out))
