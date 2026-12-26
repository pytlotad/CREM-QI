# Audit 1352: dependence of the capture factor R = U0 t / ln(J_cap / J0) on the start J0 (track 1116, local1325 unchanged, empty field, circular orbits).
# Settings = L95 lines of ../section-1335/runs/jobs1335.py; hydrogen at U0 1e-6 Ha (KAPPA = KAPR = -1e-06, as 1338 u10 / 1340 u10 / 1345 / 1347),
# Ps at 4e-6.  Starts N0 = 0.85, 0.97, 0.98; TEND = 1.5 x map time (map1352.txt) rounded up.  Longest first.
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1335', 'runs', 'jobs1335.py')], capture_output=True, text=True, check=True).stdout
L = {l.split()[0][4:]: ' '.join(l.split()[1:]) for l in src.splitlines() if l.startswith('L95_')}; assert len(L) == 4
TE = {('H', 85): 280000, ('H', 97): 45000, ('H', 98): 30000, ('Ps', 85): 70000, ('Ps', 97): 11000, ('Ps', 98): 7000}
J = []
for ch, line in L.items():
    sp = ch.split('_')[0]
    if sp == 'H':
        a = ' KAPPA=-2e-07 KAPR=-2e-07 '; assert line.count(a) == 1; line = line.replace(a, ' KAPPA=-1e-06 KAPR=-1e-06 ')
    assert line.count('N0=0.95 ') == 1 and line.count('TEND=300000') == 1
    for g in (85, 97, 98):
        J.append((TE[(sp, g)], f'S{g}_{ch} ' + line.replace('N0=0.95 ', f'N0=0.{g} ').replace('TEND=300000', f'TEND={TE[(sp, g)]}')))
for _, l in sorted(J, key=lambda x: -x[0]): print(l)
