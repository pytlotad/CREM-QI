# Audit 890: job list (name then env assignments; no trailing spaces).  Program ../section-888/local888.cpp unchanged.
# A: MODE 0 static elliptic locks (n = 1 e 0,6; n = 2 e 0,8660254); B: MODE 1 static locks (circular n = 1, 2; elliptic n = 2).
PS = 'M1=1 G1=2.00231930436'
L = []
def job(name, sp, ms1, ms2, n, e, mode):
    w = 2.0 if sp == 'H' else 4.0
    s = (f"{name} {PS if sp == 'P' else ''} MODE={mode} CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W={w} DX={w / 5:.4f} TEND=60000 RR=0 GBAL=0"
         f" RCUT={0.3 if sp == 'H' else 0.6} MS1={ms1} MS2={ms2}")
    L.append(' '.join(s.split()))
CH = {'H': {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}, 'P': {'Z': (0, 0), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}}
for sp in ('H', 'P'):   # MODE 1 first (slower)
    for k, (a, b) in CH[sp].items():
        for tag, n, e in (('c1', 1, 0), ('c2', 2, 0), ('e2', 2, 0.8660254)): job(f"B_{sp}_{k}_{tag}", sp, a, b, n, e, 1)
for sp in ('H', 'P'):
    for k, (a, b) in CH[sp].items():
        for tag, n, e in (('e1', 1, 0.6), ('e2', 2, 0.8660254)): job(f"A_{sp}_{k}_{tag}", sp, a, b, n, e, 0)
print('\n'.join(L))
