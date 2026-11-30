# Audit 893: job list (name then env assignments; no trailing spaces).  Program ../local893.cpp (= local888 + DIAG print).
# MODE 1 at KAPPA 0 (no guidance, no lock): circular and elliptic orbits, hydrogen and Ps, 3 channels each; KH half step.
PS = 'M1=1 G1=2.00231930436'
CH = {'H': {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}, 'P': {'Z': (0, 0), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}}
ORB = {'c': (1, 0.0), 'e3': (1, 0.3), 'e6': (1, 0.6), 'e2': (2, 0.8660254)}
L = []
def job(name, sp, ms, n, e, h=None):
    w = 2.0 if sp == 'H' else 4.0; tend = {('H', 1): 300, ('H', 2): 1500, ('P', 1): 600, ('P', 2): 3000}[(sp, n)]
    s = (f"{name} {PS if sp == 'P' else ''} MODE=1 CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W={w} DX={w / 5:.4f} TEND={tend} RR=0 GBAL=0 KAPPA=0 DIAG=1"
         f" RCUT={0.3 if sp == 'H' else 0.6} MS1={ms[0]} MS2={ms[1]}" + (f" H={h}" if h else ''))
    L.append(' '.join(s.split()))
for sp in ('P', 'H'):
    for o in ('e2', 'e6', 'e3', 'c'):
        for ch, ms in CH[sp].items(): job(f"{sp}_{ch}_{o}", sp, ms, *ORB[o])
for sp in ('H', 'P'): job(f"KH_{sp}_Z_e6", sp, (0, 0), *ORB['e6'], h=0.0025)
print('\n'.join(L))
