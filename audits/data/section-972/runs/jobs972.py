# Audit 972: job list (argv[1] output dir with the 970 orbital 1s dumps).  Program local972.cpp.  971 D lines (hydrogen F0, o-Ps) in the short setting
# TSEED 1000 ADW 200 TDRAG 1200 FACC 3e5 RDW 100, TEND 9000 / 14000; arms B (as 971), L (LL 0 SRET 0 SAVG 0), S (SAVG 0), E (P2REL 1), O (OMACT 1).
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]
J = {x.split()[0]: x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-971', 'runs', 'jobs971.py'), O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
def sub(x, kv):
    for k, v in kv.items(): x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
ARMS = {'B': {}, 'L': {'LL': 0, 'SRET': 0, 'SAVG': 0}, 'S': {'SAVG': 0}, 'E': {'P2REL': 1}, 'O': {'OMACT': 1}}
L = []
for ch, nm, tend in (('F0', 'D_P_F_H_F0_n2_L3_q10_k10', 9000), ('oPs', 'D_P_P_P_oPs_n2_L3_q10_k10', 14000)):
    base = sub(J[nm], {'TSEED': 1000, 'ADW': 200, 'TDRAG': 1200, 'FACC': '3e5', 'RDW': 100, 'TEND': tend})
    for a, kv in ARMS.items():
        x = sub(base, {k: v for k, v in kv.items() if k in ('LL', 'SRET', 'SAVG')}) + ''.join(f' {k}={v}' for k, v in kv.items() if k in ('P2REL', 'OMACT'))
        L.append(a + x[1:])
print('\n'.join(L))
