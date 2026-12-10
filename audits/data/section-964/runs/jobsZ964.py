# Audit 964 DOPISEK: spin-free P reference Z = P lines with MS1 = MS2 = 0 (k 0.5 / 1 / 2), same switches.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
for x in subprocess.run([sys.executable, os.path.join(D, 'jobs964.py')], capture_output=True, text=True, check=True).stdout.split('\n'):
    if x.startswith('P_'): print('Z' + ' '.join('MS1=0' if a.startswith('MS1=') else 'MS2=0' if a.startswith('MS2=') else a for a in x.split())[1:])
