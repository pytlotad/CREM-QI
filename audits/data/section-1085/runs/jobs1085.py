# Audit 1085: job list.  Points of 1080 (A_n3_L6, A_n2_L4), 1083 (Pc, Pcp), 1084 (C3_*, C2_*) with CMD=1; program ../local1085.cpp.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..', '..')
def run(p): return [l.rstrip() for l in subprocess.run([sys.executable, p], capture_output=True, text=True, check=True).stdout.split('\n') if l.strip()]
x = [l for l in run(os.path.join(R, 'section-1084', 'runs', 'jobs1084.py')) if l.startswith('C')]
x += [l for l in run(os.path.join(R, 'section-1083', 'runs', 'jobs1083.py')) if l.split()[0] in ('Pc', 'Pcp')]
x += [l.replace('F_', 'A_', 1) + ' EAVG=1' for l in run(os.path.join(R, 'section-1076', 'runs', 'jobs1076.py')) if l.split()[0] in ('F_n3_L6', 'F_n2_L4')]
assert len(x) == 20; print('\n'.join(l + ' CMD=1' for l in x))
