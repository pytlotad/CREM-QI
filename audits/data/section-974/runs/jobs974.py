# Audit 974: job list (argv[1] phase, argv[2] output dir).  Program local974.cpp.  Phase 1: 970 phase-1 lines (1s, RADORB 1) for F0 / o-Ps, TEND 30000,
# RADOUTS 6000, 8000, ..., 30000 (13 dumps O/S_<ch>.k).  Phase 2: 970 P lines, RADINS = 13 dumps, 8 angles, RADS0S 0.01, RADPM 1, RDW 1500,
# TSEED 1000 (TEND 2600) and 30000 (TEND 31600).
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); ph, O = sys.argv[1], sys.argv[2]
def jl(*a): return [x.strip() for x in subprocess.run([sys.executable, *a], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def sub(x, kv):
    for k, v in kv.items(): x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
CH = {'F0': 'P_F_H_F0', 'oPs': 'P_P_P_oPs'}; TS = list(range(6000, 30001, 2000)); L = []
J = {x.split()[0]: x for x in jl(os.path.join(D, '..', '..', 'section-970', 'runs', 'jobs970.py'), ph, O)}
for ch, pre in CH.items():
    if ph == '1':
        L.append(sub(J[f'S_{pre}_n1_L1_q10_k10'], {'TEND': 30000, 'RADOUT': f'{O}/S_{ch}'}) + ' RADOUTS=' + ','.join(map(str, TS)))
    else:
        files = ','.join(f'{O}/S_{ch}.{k}' for k in range(len(TS)))
        for ts, te in ((1000, 2600), (30000, 31600)):
            x = sub(J[f'P_{pre}_n2_L3_q10_k10'], {'RADS0S': '0.01', 'RDW': 1500, 'TSEED': ts, 'TEND': te, 'RADIN': f'{O}/S_{ch}.0'}) + f' RADINS={files}'
            L.append(f'T{ts}' + x[1:])
print('\n'.join(L))
