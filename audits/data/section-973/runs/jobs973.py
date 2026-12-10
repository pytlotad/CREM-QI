# Audit 973: job list (argv[1] phase 1 / 2, argv[2] output dir).  Program ../section-972/local972.cpp unchanged.  C scan 100 / 137 / 200.
# Phase 1: 968 S lines (1s dump) with RADORB 1, TEND 8000, C.  Phase 2: 972 B lines (short setting) with OMACT 1, C, RADIN of that C, TEND 14000.
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); ph, O = sys.argv[1], sys.argv[2]
def jl(script, *a): return [x.strip() for x in subprocess.run([sys.executable, script, *a], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def sub(x, kv):
    for k, v in kv.items(): x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
CS = (100, 137, 200); CH = {'F0': 'P_F_H_F0', 'oPs': 'P_P_P_oPs'}; L = []
if ph == '1':
    J = {x.split()[0]: x for x in jl(os.path.join(D, '..', '..', 'section-968', 'runs', 'jobs968.py'), '1', O)}
    for c in CS:
        for ch, pre in CH.items():
            x = sub(J[f'S_{pre}_n1_L1_q10_k10'], {'TEND': 8000, 'C': c, 'RADOUT': f'{O}/S_{ch}_C{c}.rad'}) + ' RADORB=1'
            L.append(f'S{c}' + x[1:])
else:
    J = {x.split()[0]: x for x in jl(os.path.join(D, '..', '..', 'section-972', 'runs', 'jobs972.py'), O)}
    for c in CS:
        for ch, pre in CH.items():
            x = sub(J[f'B_{pre}_n2_L3_q10_k10'], {'TEND': 14000, 'C': c, 'RADIN': f'{O}/S_{ch}_C{c}.rad'}) + ' OMACT=1'
            L.append(f'V{c}' + x[1:])
print('\n'.join(L))
