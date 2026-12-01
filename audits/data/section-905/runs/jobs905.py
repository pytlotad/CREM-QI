# Audit 905 (|dJ| ~ kappa in L2): job list (name then env assignments; no trailing spaces).  Program ../section-904/local904.cpp unchanged,
# MODE 0, D3 1, SOF 1, e 0.6, n 1, TEND 3e4, KAPPA = k x (-0.2e-6 / mu), k 1 / 0.5 / 0.25.  Six series as 904 (S_H, S_P, T_HF0, T_Po, F_HF0, Z_H).
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
SER = (('S_H_S1_n1_t30', 'H', (0, 0.5), 30), ('S_P_S1_n1_t30', 'P', (0, 0.5), 30), ('T_H_F0_n1_t0', 'H', (-0.5, 0.5), 0),
       ('T_P_oPs_n1_t0', 'P', (0.5, 0.5), 0), ('F_H_F0_n1_t60', 'H', (-0.5, 0.5), 60), ('Z_H_Z_n1', 'H', (0, 0), 0))
L = []
for nm, sp, ms, tl in SER:
    for k, kt in ((1, 'k10'), (0.5, 'k05'), (0.25, 'k025')):
        w = 2.0 if sp == 'H' else 4.0
        s = (f"{nm}_{kt} {PS if sp == 'P' else ''} MODE=0 CLOCK=3 OMEGA=0 C=137 N0=1.00 E0=0.6 W={w} DX={w / 5:.4f} TEND=30000"
             f" RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]} KAPPA={-0.2e-6 * k / MU[sp]:.9e} D3=1 SOF=1 TILT={tl}")
        L.append(' '.join(s.split()))
print('\n'.join(L))
