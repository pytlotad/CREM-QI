# Audit 917 (decomposition of the 1S lock remainder): job list (no trailing spaces).  Program ../section-915/local915.cpp, EEV 1, D3 0.
# A: free orbits at J_tot = n (start from runs/calib917.txt), TEND 3e4; B: lock 1S q 1 / 3, k 0,5 / 1 / 2, TEND 6e4; C: lock 1S H 0,0025, q 10 / 30 / 100.
import os, math
D = os.path.dirname(os.path.abspath(__file__)); PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}; MS = {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}
ARM = {'Z': 'Q', 'F0': 'F', 'F1': 'F', 'pPs': 'P', 'oPs': 'P'}; CHS = (('H', ('Z', 'F0', 'F1')), ('P', ('pPs', 'oPs')))
CAL = {(l.split()[0], int(l.split()[1])): (l.split()[3], l.split()[4]) for l in open(os.path.join(D, 'calib917.txt')) if l.strip()}
def base(sp, ch, N0, E0, tend):
    w = 2.0 if sp == 'H' else 4.0; ms = MS[ch]
    return (f"{PS if sp == 'P' else ''} MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137 N0={N0} E0={E0} W={w} DX={w / 5:.4f}"
            f" TEND={tend} RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]}")
L = []
for var, qs, h in (('C', (10, 30, 100), ' H=0.0025'), ('B', (1, 3), '')):
    for sp, chs in CHS:
        for ch in chs:
            for q in qs:
                for k, kt in ((0.5, 'k05'), (1, 'k10'), (2, 'k20')):
                    k1 = -0.2 * 1e-6 / MU[sp]
                    L.append(f"{var}_{ARM[ch]}_{sp}_{ch}_n1_L1_q{q}_{kt} " + base(sp, ch, '1.00', f"{math.sqrt(1 - 0.25):.10f}", 60000)
                             + f" KAPPA={k * k1:.9e} RCLK=1 MAS=1 CHIP=1 KAPR={q * k1:.9e}{h} EEV=1")
for sp, chs in CHS:
    for ch in chs:
        for n in (1, 2):
            N0, E0 = CAL[(sp, n)]
            L.append(f"A_{ARM[ch]}_{sp}_{ch}_n{n}_L1 " + base(sp, ch, N0, E0, 30000) + f" KAPPA=0 RCLK=1 MAS=1 CHIP=1 KAPR={0 * -2e-7:.9e} EEV=1")
print('\n'.join(' '.join(x.split()) for x in L))
