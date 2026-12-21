# Audit 1193: local1193 (local1159 + SSF dipole-dipole spin force), Ps 1S as circular L = 1 (lines of 1190).
# IF0 / IF1: implementation check -- KF0 / KF1 of 1190 (base switches, U0 2e-7, holding) with SSF 1000, TEND 20 000; reference = 1190 KF0 / KF1 (SSF 0).
# SF0 / SF1: PF0 / PF1 of 1190 (SRET 1 + XRET 0, U0 1.2946e-8, falling) with SSF 1 (physical), TEND 100 000; reference = 1190 PF0 / PF1.
# AF0 / AF1: the same with SSF 1000 (amplified), TEND 100 000.   F0 = p-Ps (MS -0.5 / +0.5), F1 = o-Ps (+0.5 / +0.5).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = {l.split()[0]: l.split(' ', 1)[1] for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1190', 'runs', 'jobs1190.py')], capture_output=True, text=True, check=True).stdout.splitlines()}
for t in ('F0', 'F1'): print(f'I{t} ' + L['K' + t] + ' SSF=1000 TEND=20000')
for t in ('F0', 'F1'): print(f'S{t} ' + L['P' + t] + ' SSF=1')
for t in ('F0', 'F1'): print(f'A{t} ' + L['P' + t] + ' SSF=1000')
