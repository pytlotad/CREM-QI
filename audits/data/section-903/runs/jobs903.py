# Audit 903 (Gamma scan and chi ramp): job list (name then env assignments; no trailing spaces).  Program ../local903.cpp (= local902 + KRAMP),
# MODE 0, CHIP 1, RCLK 1, MAS 1, WDG 1, e 0.8, n 1, 2, TEND 3e4.
# G: KAPPA = -0.2e-6 / mu, KAPR = 3000 KAPPA, GAM 5e-4 / 1e-3 / 2e-3 (Z).  M: KAPPA = -0.2 GAM^2 / mu, KAPR = 3000 KAPPA, GAM 5e-4 / 2e-3 (Z).
# R: GAM 1e-3, couplings as G: KRAMP 2000 / 8000 (Z), KRAMP 8000 and 0 (F0, F1, pPs, oPs).
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
MS = {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}
L = []
def job(name, sp, ch, n, gam, kap, kramp=0):
    w = 2.0 if sp == 'H' else 4.0; ms = MS[ch]
    s = (f"{name} {PS if sp == 'P' else ''} MODE=0 CLOCK=3 OMEGA=0 C=137 GAM={gam:g} N0={n:.2f} E0=0.8 W={w} DX={w / 5:.4f} TEND=30000"
         f" RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]} KAPPA={kap:.9e} KAPR={3000 * kap:.9e} RCLK=1 MAS=1 CHIP=1 WDG=1"
         f" {f'KRAMP={kramp}' if kramp else ''}")
    L.append(' '.join(s.split()))
GT = {5e-4: 'g05', 1e-3: 'g10', 2e-3: 'g20'}
for sp in ('H', 'P'):
    for n in (1, 2):
        for g, gt in GT.items(): job(f"G_{sp}_Z_n{n}_{gt}", sp, 'Z', n, g, -0.2e-6 / MU[sp])
        for g in (5e-4, 2e-3): job(f"M_{sp}_Z_n{n}_{GT[g]}", sp, 'Z', n, g, -0.2 * g * g / MU[sp])
        for kr in (2000, 8000): job(f"R_{sp}_Z_n{n}_r{kr}", sp, 'Z', n, 1e-3, -0.2e-6 / MU[sp], kr)
        for ch in (('F0', 'F1') if sp == 'H' else ('pPs', 'oPs')):
            for kr in (0, 8000): job(f"R_{sp}_{ch}_n{n}_r{kr}", sp, ch, n, 1e-3, -0.2e-6 / MU[sp], kr)
print('\n'.join(L))
