# Audit 1082: job list.  1069 H5 lines (circular n 3, L 3) with TEND=30000 EAVG=1 and switches; program ../../section-1080/local1080.cpp.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
x = [l.rstrip() for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1069', 'runs', 'jobs1069.py')], capture_output=True, text=True, check=True).stdout.split('\n') if l.startswith('H5_')]
assert len(x) == 6
def mk(l, tag, rep, drop=()):
    t = l.split(); nm = tag + t[0][2:]; a = [rep.get(y.split('=')[0], y) for y in t[1:] if y.split('=')[0] not in drop]
    a = [y.replace('TEND=360000', 'TEND=30000') for y in a] + ['EAVG=1']; return ' '.join([nm] + a)
out = []
for l in x: out.append(mk(l, 'B', {}))
for l in x: out.append(mk(l, 'Q', {'KAPR': 'KAPR=0'}))
for l in x:
    if '_k10' in l: out.append(mk(l, 'K', {'KAPPA': 'KAPPA=0'})); out.append(mk(l, 'KQ', {'KAPPA': 'KAPPA=0', 'KAPR': 'KAPR=0'}))
for l in x:
    if '_F0_' in l: out.append(mk(l, 'S', {'MS1': 'MS1=0', 'MS2': 'MS2=0'}, drop=('SPHI',)))
print('\n'.join(out))
