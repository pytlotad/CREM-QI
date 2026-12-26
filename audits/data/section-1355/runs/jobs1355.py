# Audit 1355: muonium (mu+ e-) capture 0.95 -> 1 in track 1116, local1325 unchanged, empty field, circular orbit.  Settings = L95 hydrogen lines of
# ../section-1335/runs/jobs1335.py with M1 206.768282702, G1 2.00233184123, GAM 7.526715e-09 (rule GAM ~ mu, as 1164), U0 1e-6 Ha (KAPPA = KAPR = -1e-06),
# TEND 80000.  S runs: SPHI 1, AEPSI 2 (as hydrogen); C runs (control): SPHI 0, AEPSI 0 (spin continuous in psi, as Ps).  Channels F = 0 / F = 1 (MS1 muon).
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1335', 'runs', 'jobs1335.py')], capture_output=True, text=True, check=True).stdout
L = {l.split()[0][4:]: ' '.join(l.split()[1:]) for l in src.splitlines() if l.startswith('L95_H_')}; assert len(L) == 2
for ch, line in L.items():
    for a, b in ((' KAPPA=-2e-07 KAPR=-2e-07 ', ' KAPPA=-1e-06 KAPR=-1e-06 '), (' GAM=7.559e-9 ', ' GAM=7.526715e-09 '), ('TEND=300000', 'TEND=80000')):
        assert line.count(a) == 1, a; line = line.replace(a, b)
    assert 'M1=' not in line and 'G1=' not in line; line = 'M1=206.768282702 G1=2.00233184123 ' + line
    print(f'S_Mu_{ch[2:]} ' + line)
    c = line
    for a, b in ((' SPHI=1 ', ' SPHI=0 '), (' AEPSI=2 ', ' AEPSI=0 ')): assert c.count(a) == 1, a; c = c.replace(a, b)
    print(f'C_Mu_{ch[2:]} ' + c)
