# Audit 918 (918a: start with the Sommerfeld angular momentum): job list (no trailing spaces).  Program local918.cpp, EEV 1, D3 0.
# K: PSTART 0 controls = 916 lines (1S, q 10, k 1); A: free orbits at J_tot = n, PSTART 1, start from runs/calib918.txt (TEND 3e4);
# P: 916 lock lines of (1, 1/2) and (2, 1/2) + PSTART=1 (H 0,005); C: 917 C lines (1S, H 0,0025) + PSTART=1.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
job = lambda sec: [x for x in subprocess.run([sys.executable, os.path.join(A, sec, 'runs', f"jobs{sec[-3:]}.py")], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
J916, J917 = job('section-916'), job('section-917')
CAL = {(l.split()[0], int(l.split()[1])): (l.split()[3], l.split()[4]) for l in open(os.path.join(D, 'calib918.txt')) if l.strip()}
L = ['K_' + x for x in J916 if x.split()[0].endswith('_n1_L1_q10_k10')]
for x in [x for x in J917 if x.startswith('A_')]:
    nm = x.split()[0]; sp, n = nm.split('_')[2], int(nm.split('_')[4][1:]); N0, E0 = CAL[(sp, n)]; t = x.split()
    t = [f"N0={N0}" if a.startswith('N0=') else f"E0={E0}" if a.startswith('E0=') else a for a in t]; L.append(' '.join(t) + ' PSTART=1')
L += ['P_' + x + ' PSTART=1' for x in J916 if '_n1_L1_' in x.split()[0] or '_n2_L1_' in x.split()[0]]
L += [x + ' PSTART=1' for x in J917 if x.startswith('C_')]
print('\n'.join(' '.join(x.split()) for x in L))
