# Audit 891: job list (name then env assignments; no trailing spaces).  Program ../section-888/local888.cpp unchanged.
# Static elliptic locks MODE 0: kappa 0 (K0, KH half step), kappa x 0.5 / x 2 (K05, K20), eccentricity 0.3 / 0.8 (E3, E8).
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
CH = {'F0': ('H', -0.5, 0.5), 'F1': ('H', 0.5, 0.5), 'pPs': ('P', -0.5, 0.5), 'oPs': ('P', 0.5, 0.5)}
L = []
def job(name, ch, n, e, tend, extra=''):
    sp, a, b = CH[ch]; w = 2.0 if sp == 'H' else 4.0
    s = (f"{name} {PS if sp == 'P' else ''} MODE=0 CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W={w} DX={w / 5:.4f} TEND={tend} RR=0 GBAL=0"
         f" RCUT={0.3 if sp == 'H' else 0.6} MS1={a} MS2={b} {extra}")
    L.append(' '.join(s.split()))
for ch, (sp, a, b) in CH.items():
    job(f"K05_{ch}", ch, 1, 0.6, 60000, f"KAPPA={-0.2 * 0.5e-6 / MU[sp]:.9e}")
    job(f"K20_{ch}", ch, 1, 0.6, 60000, f"KAPPA={-0.2 * 2e-6 / MU[sp]:.9e}")
    job(f"E3_{ch}", ch, 1, 0.3, 60000); job(f"E8_{ch}", ch, 1, 0.8, 60000)
for ch in CH:
    job(f"K0_{ch}_e1", ch, 1, 0.6, 10000, 'KAPPA=0'); job(f"K0_{ch}_e2", ch, 2, 0.8660254, 10000, 'KAPPA=0')
    job(f"KH_{ch}", ch, 1, 0.6, 10000, 'KAPPA=0 H=0.0025')
print('\n'.join(L))
