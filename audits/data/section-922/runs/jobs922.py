# Audit 922 (chi without its cycle-mean radial impulse): job list (no trailing spaces).  Program local922.cpp.
# K: CHIR 0 controls = 921 P lines of (1, 1/2) q 10 k 1 (FEM 1), names K_<921 name>; P: 920 P lines + FEM=1 CHIR=1 (90).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
job = lambda sec: [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, sec, 'runs', f"jobs{sec[-3:]}.py")], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
J920, J921 = job('section-920'), job('section-921')
L = ['K_' + x + ' CHIR=0' for x in J921 if x.split()[0].startswith('P_') and x.split()[0].endswith('_n1_L1_q10_k10')]
L += [x + ' FEM=1 CHIR=1' for x in J920 if x.startswith('P_')]
print('\n'.join(L))
