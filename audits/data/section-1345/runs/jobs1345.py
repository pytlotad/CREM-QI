# Audit 1345: delay law of capture 0.95 -> 1 vs length N of a coherent J = 1 field (N = 5, 10, 20 passes).  local1325 unchanged (DUMPF / LOADF /
# BOXF of 1325).  Settings = L95 lines of ../section-1335/runs/jobs1335.py; hydrogen at U0 1e-6 Ha (KAPPA = KAPR = -1e-06, as G..._u10 of 1340 and
# 1338), Ps at 4e-6.  Usage: jobs1345.py A|B SCRATCH.  A: N0 1.00, TEND = (N + 0.3) T1 (T1 = 2 pi / mu; 0.3 = deposit delay TAUF), DUMPF.
# B: N0 0.95, LOADF, TEND = 1.5 x map maximum (H 1.5e5 / 2.3e5 / 4e5, Ps 4e4 / 6e4 / 1e5).  Longest jobs first.
import sys, subprocess, os, math
st, S = sys.argv[1], sys.argv[2]
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1335', 'runs', 'jobs1335.py')], capture_output=True, text=True, check=True).stdout
L = {l.split()[0][4:]: ' '.join(l.split()[1:]) for l in src.splitlines() if l.startswith('L95_')}
BOX = {'H_F0': 5, 'H_F1': 5, 'Ps_o': 6, 'Ps_p': 6}; MU = {'H': 1 / (1 + 1 / 1836.15267343), 'Ps': 0.5}
TB = {('H', 20): 400000, ('H', 10): 230000, ('H', 5): 150000, ('Ps', 20): 100000, ('Ps', 10): 60000, ('Ps', 5): 40000}
J = []
for ch, line in L.items():
    sp = ch.split('_')[0]
    if sp == 'H':
        a = ' KAPPA=-2e-07 KAPR=-2e-07 '; assert line.count(a) == 1; line = line.replace(a, ' KAPPA=-1e-06 KAPR=-1e-06 ')
    base = line.replace('N0=0.95 ', 'N0={N0} ').replace('TEND=300000', 'TEND={TE}'); assert 'N0={N0}' in base and 'TEND={TE}' in base
    for N in (20, 10, 5):
        if st == 'A': J.append((0, f'A_{ch}_N{N} ' + base.format(N0='1.00', TE=f'{(N + 0.3) * 2 * math.pi / MU[sp]:.4f}') + f' BOXF={BOX[ch]} DUMPF={S}/{ch}_N{N}.bin'))
        else: J.append((TB[(sp, N)], f'L_{ch}_N{N} ' + base.format(N0='0.95', TE=TB[(sp, N)]) + f' BOXF={BOX[ch]} LOADF={S}/{ch}_N{N}.bin'))
for _, l in sorted(J, key=lambda x: -x[0]): print(l)
