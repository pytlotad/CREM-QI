# Audit 1059: job list (no trailing spaces).  Program ../section-1058/local1058.cpp unchanged.  1058 H3 / H1 lines and 947 B_P_Q_H_Z lines
# moved to n = 3, L = 5/2: N0=3.00, E0=0.5527707984, TEND=120000, names n2_L3 -> n3_L5; H3 -> H5 (j 5/2), H1 -> H3 (j 3/2), Z_ (no spin).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
run = lambda sec: [x for x in subprocess.run([sys.executable, os.path.join(A, sec, 'runs', f"jobs{sec.split('-')[1]}.py")], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def mv(x, pre):
    t = x.split(); nm = t[0].split('_', 1)[1].replace('_n2_L3_', '_n3_L5_')
    t = [{'N0': 'N0=3.00', 'E0': 'E0=0.5527707984', 'TEND': 'TEND=120000'}.get(a.split('=')[0], a) for a in t[1:]]
    return ' '.join([pre + nm] + t)
L = []
for x in run('section-1058'):
    if x.startswith('H3_'): L.append(mv(x, 'H5_'))
    elif x.startswith('H1_'): L.append(mv(x, 'H3_'))
for x in run('section-947'):
    if x.startswith('B_P_Q_H_Z_n2_L3_q10_'): L.append(mv(x, 'Z_'))
print('\n'.join(L))
