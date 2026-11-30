# Audit 888: job list (name then env assignments; no trailing spaces).  local888.cpp: CLOCK 3, OMEGA 0, MODE 0, C 137.
# All arms as 887 X4 (GRET 3, f 3000 / 6000) + PSUM 1: R4 (E1L default, EDEB 1e-4); A4 / A5 / A0 (E1L = 885 S0 n = 1 lock energy, EDEB 1e-4 / 1e-5 / 0).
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
E1L = {'F0': -0.4997149468, 'F1': -0.4997148658, 'pPs': -0.2500008187, 'oPs': -0.2499908142}   # 885 S0, mean of last 20 % (disclosed in prereg)
for arm, ex in (('R4', lambda ch: 'EDEB=1e-4'), ('A4', lambda ch: f'EDEB=1e-4 E1L={E1L[ch]}'), ('A5', lambda ch: f'EDEB=1e-5 E1L={E1L[ch]}'), ('A0', lambda ch: f'E1L={E1L[ch]}')):
    for sp, chs in SPS:
        for ch in chs: job(f"{arm}_{sp}_{ch}", sp, ch, 'GRET=3 PSUM=1 ' + ex(ch))
print('\n'.join(L))
