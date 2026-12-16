# Audit 1098: 2P lines G5 k 0.5 of ../../section-1096/runs/jobs1096.py (XROT 2, RCOR 0, JDIG 1, GAM 5e-4) with the electron at g = 1 (G2 = 1): AEPSI 2 and 1, F0 / F1 (8 runs),
# and Z = the same atom without spin (MS1 = MS2 = 0, AEPSI 0) started at L = 3/2, E0 = sqrt(1 - (3/4)^2) (1 run).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); out = []
x = [l.strip() for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1096', 'runs', 'jobs1096.py')], capture_output=True, text=True, check=True).stdout.splitlines() if l.startswith('G5_') and l.split()[0].endswith('k05')]
assert len(x) == 4
for q in (2, 1): out += [l.replace('G5_', f'g1a{q}_', 1).replace('AEPSI=2', f'AEPSI={q}') + ' G2=1.0' for l in x]
z = [l for l in x if l.startswith('G5_A_P_F_H_F0')][0].split()[1:]; z = [t for t in z if t.split('=')[0] not in ('MS1', 'MS2', 'AEPSI', 'E0')]; out.append(' '.join(['Z_n2_L3_q10_k05'] + z + ['MS1=0', 'MS2=0', 'E0=0.6614378278']))
print('\n'.join(out))
