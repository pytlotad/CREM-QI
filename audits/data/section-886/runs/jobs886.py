# Audit 886: job list (name then env assignments; no trailing spaces).  local886.cpp: CLOCK 3, OMEGA 0, MODE 0, C 137.
# All arms = 884 R1 f 3000 / 6000 (RR 4, GBAL 1, GRET 1, jump delta 0.05) + KAPPA x 0.5 / x 2 (K05, K20) or EDEB 1e-4 / 1e-3 (E1, E3).
PS = 'M1=1 G1=2.00231930436'
PQM = {'H': 5.6797e-9, 'P': 1.4215e-9}
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
L = []
def job(name, sp, ch, extra):
    w = 2.0 if sp == 'H' else 4.0; f = 3000 if sp == 'H' else 6000
    s = (f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 N0=2.02 E0=0 W={w} DX={w / 5:.4f} TEND=120000 RR=4 PFIX={f * PQM[sp]:.6e}"
         f" TDRAG=30000 GBAL=1 TJ=30000 NJ=1.865010 RCUT={0.3 if sp == 'H' else 0.6} GRET=1 {CH[ch]} {extra}")
    L.append(' '.join(s.split()))
SPS = (('H', ('F0', 'F1')), ('P', ('pPs', 'oPs')))
for arm, ex in (('K05', lambda sp: f"KAPPA={-0.2 * 0.5e-6 / MU[sp]:.9e}"), ('K20', lambda sp: f"KAPPA={-0.2 * 2e-6 / MU[sp]:.9e}"),
                ('E1', lambda sp: 'EDEB=1e-4'), ('E3', lambda sp: 'EDEB=1e-3')):
    for sp, chs in SPS:
        for ch in chs: job(f"{arm}_{sp}_{ch}", sp, ch, ex(sp))
print('\n'.join(L))
