# Audit 980: job list (argv[1] output dir with the 978 dumps q100s2_S_<ch>.0/.1).  Program ../section-979/local979.cpp unchanged.  971 D lines (4 channels)
# in the 972 / 973 short setting (TSEED 1000, ADW 200, TDRAG 1200, FACC 3e5, RDW 100, TEND 9000 / 14000) + OMACT 1, RADW 1, RADWC = W, RADSUB 2, RADINS = 2 dumps.
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]
J = {x.split()[0]: x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-971', 'runs', 'jobs971.py'), O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
def sub(x, kv):
    for k, v in kv.items(): x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
L = []
for ch, nm, tend in (('F0', 'D_P_F_H_F0_n2_L3_q10_k10', 9000), ('F1', 'D_P_F_H_F1_n2_L3_q10_k10', 9000), ('pPs', 'D_P_P_P_pPs_n2_L3_q10_k10', 14000), ('oPs', 'D_P_P_P_oPs_n2_L3_q10_k10', 14000)):
    x = J[nm]; W = float(re.search(r' W=(\S+)', x).group(1))
    x = sub(x, {'TSEED': 1000, 'ADW': 200, 'TDRAG': 1200, 'FACC': '3e5', 'RDW': 100, 'TEND': tend, 'RADIN': f'{O}/q100s2_S_{ch}.0'})
    L.append('V' + x[1:] + f' OMACT=1 RADW=1 RADWC={W:.4f} RADSUB=2 RADINS={O}/q100s2_S_{ch}.0,{O}/q100s2_S_{ch}.1')
print('\n'.join(L))
