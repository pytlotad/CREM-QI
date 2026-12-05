# Audit 920 (psi clock with the precession correction): job list (no trailing spaces).  Program local920.cpp.
# K: PCOR 0 controls = 919 lines of (1, 1/2) q 10 k 1 (PHD 1), names K_<918 name>; P: 918 P lines + PHD=1 PCOR=1; C: 918 C lines (H 0,0025) + PHD=1 PCOR=1.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
job = lambda sec: [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, sec, 'runs', f"jobs{sec[-3:]}.py")], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
J918, J919 = job('section-918'), job('section-919')
L = ['K_' + x[2:] for x in J919 if x.split()[0].endswith('_n1_L1_q10_k10')]
L += [x + ' PHD=1 PCOR=1' for x in J918 if x.startswith('P_')]
L += [x + ' PHD=1 PCOR=1' for x in J918 if x.startswith('C_')]
print('\n'.join(L))
