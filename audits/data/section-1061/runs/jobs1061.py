# Audit 1061: job list = 888 A4 x 4 channels (jobs888.py unchanged) + DUDT=1.
import subprocess, os
D = os.path.dirname(os.path.abspath(__file__))
L = subprocess.run(['python3', os.path.join(D, '../../section-888/runs/jobs888.py')], capture_output=True, text=True, check=True).stdout.split('\n')
print('\n'.join(l.rstrip() + ' DUDT=1' for l in L if l.startswith('A4_')))
