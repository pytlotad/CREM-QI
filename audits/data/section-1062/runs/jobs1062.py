# Audit 1062: 889 static n = 1 locks (jobs889.py unchanged) for H_F0, H_F1, P_pPs, P_oPs + DUDT=1.
import subprocess, os
D = os.path.dirname(os.path.abspath(__file__))
L = subprocess.run(['python3', os.path.join(D, '../../section-889/runs/jobs889.py')], capture_output=True, text=True, check=True).stdout.split('\n')
print('\n'.join(l.rstrip() + ' DUDT=1' for l in L if l.split(' ')[0] in ('H_F0_n1', 'H_F1_n1', 'P_pPs_n1', 'P_oPs_n1')))
