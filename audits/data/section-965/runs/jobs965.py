# Audit 965: job list.  Program local965.cpp.  964 P lines (o-Ps (+1/2, +1/2) (2, 3/2), all switches, SOQ 1 SSD 1) + D3 1 SOF 2 TILT.
# V: TILT 60 / 120 / 180 x k 0.5 / 1 / 2;  W: 964 Q lines (SSD 0) TILT 60 / 120 / 180, k 1;  K: TILT 0, k 1.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
J = {x.split()[0]: x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-964', 'runs', 'jobs964.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
L = []
for tl in (60, 120, 180):
    for kt in ('k05', 'k10', 'k20'):
        t = J[f'P_P_P_P_oPs_n2_L3_q10_{kt}']; L.append(f"V{tl:03d}" + t[1:] + f" D3=1 SOF=2 TILT={tl}")
for tl in (60, 120, 180):
    t = J['Q_P_P_P_oPs_n2_L3_q10_k10']; L.append(f"W{tl:03d}" + t[1:] + f" D3=1 SOF=2 TILT={tl}")
L.append('K' + J['P_P_P_P_oPs_n2_L3_q10_k10'][1:] + ' D3=1 SOF=2 TILT=0')
order = [l for l in L if l.startswith('V180') or l.startswith('V120')] + [l for l in L if l not in [x for x in L if x.startswith('V180') or x.startswith('V120')]]
print('\n'.join(order))
