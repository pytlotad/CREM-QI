# Audit 1203: step convergence of the Ps (2, 1/2) S level (923 series P_P_P_{pPs,oPs}_n2_L1_q10_k20 / k40 / k80, local923 unchanged, default H 0.005).
# Lines of 923 + H=0.0025 (prefix H2_) and H=0.00125 (prefix H4_).  Reference H: archive runs923_2.tar.xz.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = {l.split()[0]: l.split(' ', 1)[1] for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.splitlines()}
for pre, h in (('H2_', '0.0025'), ('H4_', '0.00125')):
    for ch in ('pPs', 'oPs'):
        for k in ('k20', 'k40', 'k80'): nm = f'P_P_P_{ch}_n2_L1_q10_{k}'; print(pre + nm + ' ' + L[nm] + ' H=' + h)
