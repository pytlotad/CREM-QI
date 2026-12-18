# Audit 1142: repeat of the g = 1 test of 1098 at k 1.0 (new runs): 2P lines G5 k10 of ../../section-1096/runs/jobs1096.py with G2 = 1 and AEPSI 2, F0 / F1 (4 runs),
# and Z = the same atom without spin (MS1 = MS2 = 0, AEPSI 0) at L = 3/2, k 1.0 (1 run).  Built exactly like ../../section-1098/runs/jobs1098.py.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); out = []
x = [l.strip() for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1096', 'runs', 'jobs1096.py')], capture_output=True, text=True, check=True).stdout.splitlines() if l.startswith('G5_') and l.split()[0].endswith('k10')]
assert len(x) == 4
out += [l.replace('G5_', 'g1a2_', 1) + ' G2=1.0' for l in x]
z = [l for l in x if l.startswith('G5_A_P_F_H_F0')][0].split()[1:]; z = [t for t in z if t.split('=')[0] not in ('MS1', 'MS2', 'AEPSI', 'E0')]; out.append(' '.join(['Z_n2_L3_q10_k10'] + z + ['MS1=0', 'MS2=0', 'E0=0.6614378278']))
print('\n'.join(out))
