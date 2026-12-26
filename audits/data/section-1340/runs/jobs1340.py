# Audit 1340: basin boundary n = 2 / 3 in track 1116 (local1325 unchanged, form-P settings of 1335): circular starts N0 = 2.40, 2.50, 2.55, 2.60,
# 4 channels, TEND 5e4 (as the G runs of 1335); and the n = 1 / 2 boundary for hydrogen F = 0 / F = 1 at U0 1e-6 Ha (starts 1.40 - 1.60).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = {l.split()[0]: l for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1335', 'runs', 'jobs1335.py')], capture_output=True, text=True, check=True).stdout.splitlines()}
for g in (240, 250, 255, 260):
    for ch in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'):
        l = L[f'G150_{ch}']; assert l.count(' N0=1.50 ') == 1; print(f'G{g}_{ch}' + l[len(f'G150_{ch}'):].replace(' N0=1.50 ', f' N0={g / 100:.2f} '))
for g in (140, 150, 155, 160):
    for ch in ('H_F0', 'H_F1'):
        l = L[f'G{g}_{ch}']; a = ' KAPPA=-2e-07 KAPR=-2e-07 '; assert l.count(a) == 1
        print(f'G{g}_{ch}_u10' + l[len(f'G{g}_{ch}'):].replace(a, ' KAPPA=-1e-06 KAPR=-1e-06 '))
