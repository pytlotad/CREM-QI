# Audit 887: job list (name then env assignments; no trailing spaces).  local887.cpp: CLOCK 3, OMEGA 0, MODE 0, C 137.
# All arms as 886: GRET 3 (signed return to radiation) EDEB 0 / 1e-5 / 1e-4 / 1e-3 (X0, X5, X4, X3); GRET 4 (signed, to the particle) EDEB 1e-3 (Y3).
PS = 'M1=1 G1=2.00231930436'
PQM = {'H': 5.6797e-9, 'P': 1.4215e-9}
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
L = []
def job(name, sp, ch, extra):
    w = 2.0 if sp == 'H' else 4.0; f = 3000 if sp == 'H' else 6000
    s = (f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 N0=2.02 E0=0 W={w} DX={w / 5:.4f} TEND=120000 RR=4 PFIX={f * PQM[sp]:.6e}"
         f" TDRAG=30000 GBAL=1 TJ=30000 NJ=1.865010 RCUT={0.3 if sp == 'H' else 0.6} {CH[ch]} {extra}")
    L.append(' '.join(s.split()))
SPS = (('H', ('F0', 'F1')), ('P', ('pPs', 'oPs')))
for arm, ex in (('X0', 'GRET=3'), ('X5', 'GRET=3 EDEB=1e-5'), ('X4', 'GRET=3 EDEB=1e-4'), ('X3', 'GRET=3 EDEB=1e-3'), ('Y3', 'GRET=4 EDEB=1e-3')):
    for sp, chs in SPS:
        for ch in chs: job(f"{arm}_{sp}_{ch}", sp, ch, ex)
print('\n'.join(L))
