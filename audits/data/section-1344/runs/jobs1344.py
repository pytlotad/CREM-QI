# Audit 1344: capture 0.95 -> 1 in a pre-loaded field (field and phases of a locked J = 1 circular orbit) vs empty field.  local1325 unchanged
# (DUMPF / LOADF / BOXF of audit 1325).  Settings = L95 lines of ../section-1335/runs/jobs1335.py.  Usage: jobs1344.py A|B SCRATCH
# A: dump runs, circular N0 1.00, TEND 5e4, DUMPF.  B: L (N0 0.95, LOADF, TEND H 3e5 / Ps 5e4); R_H (N0 0.95, empty field, BOXF 5, TEND 3e5;
# grid control for H); K_Ps_o (L95 with BOXF 6, TEND 2e4; must equal the archive bytewise).  BOXF: H 5 (BOX of the J = 1 orbit; L95 auto 4),
# Ps 6 (= auto BOX of both).
import sys, subprocess, os
st, S = sys.argv[1], sys.argv[2]
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1335', 'runs', 'jobs1335.py')], capture_output=True, text=True, check=True).stdout
L = {l.split()[0][4:]: ' '.join(l.split()[1:]) for l in src.splitlines() if l.startswith('L95_')}
BOX = {'H_F0': 5, 'H_F1': 5, 'Ps_o': 6, 'Ps_p': 6}
for ch, line in L.items():
    base = line.replace('N0=0.95 ', 'N0={N0} ').replace('TEND=300000', 'TEND={TE}'); assert 'N0={N0}' in base and 'TEND={TE}' in base
    if st == 'A': print(f'A_{ch} ' + base.format(N0='1.00', TE=50000) + f' BOXF={BOX[ch]} DUMPF={S}/{ch}.bin')
    else:
        print(f'L_{ch} ' + base.format(N0='0.95', TE=300000 if ch[0] == 'H' else 50000) + f' BOXF={BOX[ch]} LOADF={S}/{ch}.bin')
        if ch[0] == 'H': print(f'R_{ch} ' + base.format(N0='0.95', TE=300000) + f' BOXF={BOX[ch]}')
        if ch == 'Ps_o': print(f'K_{ch} ' + base.format(N0='0.95', TE=20000) + f' BOXF={BOX[ch]}')
