# Audit 975: job list (argv[1] phase, argv[2] output dir).  Program local975.cpp, RADW 1 everywhere.  Phase 1: 970 phase-1 lines (1s, RADORB 1)
# for F0 / F1 / pPs / oPs, TEND 30000, RADOUTS 6000, 10000, ..., 30000 (7 dumps O/S_<ch>.k).  Phase 2: 970 P lines (4 channels) and L line (2s, F0),
# RADINS = 7 dumps of the channel, 8 angles, RADS0S 0.01, RADPM 1, RDW 1500, TSEED 1000, TEND 2600.
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); ph, O = sys.argv[1], sys.argv[2]
def jl(*a): return [x.strip() for x in subprocess.run([sys.executable, *a], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def sub(x, kv):
    for k, v in kv.items(): x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
CH = {'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}; TS = list(range(6000, 30001, 4000)); L = []
J = {x.split()[0]: x for x in jl(os.path.join(D, '..', '..', 'section-970', 'runs', 'jobs970.py'), ph, O)}
for ch, pre in CH.items():
    if ph == '1':
        L.append(sub(J[f'S_{pre}_n1_L1_q10_k10'], {'TEND': 30000, 'RADOUT': f'{O}/S_{ch}'}) + ' RADOUTS=' + ','.join(map(str, TS)) + ' RADW=1')
    else:
        files = ','.join(f'{O}/S_{ch}.{k}' for k in range(len(TS)))
        for nm in [f'P_{pre}_n2_L3_q10_k10'] + ([f'L_{pre}_n2_L1_q10_k40'] if ch == 'F0' else []):
            L.append(sub(J[nm], {'RADS0S': '0.01', 'RDW': 1500, 'TSEED': 1000, 'TEND': 2600, 'RADIN': f'{O}/S_{ch}.0'}) + f' RADINS={files} RADW=1')
print('\n'.join(L))
