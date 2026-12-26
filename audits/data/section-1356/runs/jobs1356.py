# Audit 1356: true muonium (mu+ mu-) capture 0.95 -> 1 in track 1116, local1325 unchanged, empty field, circular orbit.  Settings = L95 Ps lines of
# ../section-1335/runs/jobs1335.py (SPHI 0, AEPSI 0, SOQ 1, SSD 1: spin continuous in psi) with M1 = M2 = 206.768282702, G1 = G2 = 2.00233184123 and the
# scale-dependent inputs scaled with mu (mu_Ps = 0.5 -> mu = 103.384141351): U0 / mu = 8e-6 (KAPPA = KAPR = -8.270746e-04), GAM / mu = 7.563116e-9
# (GAM 7.818955e-07), RCUT 0.05 x 0.5 / mu = 0.000483633; BOXF 2 (default BOX = 4 would need a 2 GB grid; the STOP test r > BOX - 1 needs BOX > 1);
# TEND 100 a.u. (map / Ps estimate t U0 0.052 -> t ~ 63).  Channels o (MS1 +0.5, MS2 +0.5), p (MS1 +0.5, MS2 -0.5).
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1335', 'runs', 'jobs1335.py')], capture_output=True, text=True, check=True).stdout
for ch in ('Ps_o', 'Ps_p'):
    l = [x for x in src.splitlines() if x.startswith(f'L95_{ch} ')]; assert len(l) == 1; line = l[0].split(' ', 1)[1]
    for a, b in (('M1=1.000000000 G1=2.00231930436 ', 'M1=206.768282702 G1=2.00233184123 M2=206.768282702 G2=2.00233184123 '), ('RCUT=0.05 ', 'RCUT=0.000483633 '),
                 ('GAM=3.781558e-09 ', 'GAM=7.818955e-07 '), ('KAPPA=-4e-06 KAPR=-4e-06 ', 'KAPPA=-8.270746e-04 KAPR=-8.270746e-04 '), ('TEND=300000', 'TEND=100 BOXF=2')):
        assert line.count(a) == 1, a; line = line.replace(a, b)
    print(f'TM_{ch[3]} ' + line)
