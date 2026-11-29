# Audit 885: job list (name then env assignments; no trailing spaces).  local885.cpp: CLOCK 3, OMEGA 0, MODE 0, C 137.
PS = 'M1=1 G1=2.00231930436'
PQM = {'H': 5.6797e-9, 'P': 1.4215e-9}   # hbar omega_21 A (hydrogen exact QM; Ps scaled ~ mu), a.u.
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
L = []
def job(name, sp, ch, extra):
    w = 2.0 if sp == 'H' else 4.0
    s = f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 E0=0 W={w} DX={w / 5:.4f} RCUT={0.3 if sp == 'H' else 0.6} {CH[ch]} {extra}"
    L.append(' '.join(s.split()))
SPS = (('H', ('F0', 'F1')), ('P', ('pPs', 'oPs')))
drag = lambda sp, f, tend, g: f"N0=2.02 TEND={tend} RR=4 PFIX={f * PQM[sp]:.6e} TDRAG=30000 GBAL=1 TJ=30000 NJ=1.865010 GRET={g}"
for sp, chs in SPS:   # long R runs first
    for ch in chs: job(f"R_{sp}_{ch}_f{1000 if sp == 'H' else 2000}", sp, ch, drag(sp, 1000 if sp == 'H' else 2000, 500000, 2))
for sp, chs in SPS:
    for ch in chs:
        for f, te in (((1000, 200000), (3000, 120000)) if sp == 'H' else ((2000, 200000), (6000, 120000))):
            job(f"D_{sp}_{ch}_f{f}", sp, ch, drag(sp, f, te, 1) + ' GCYC=1')
ST = 'N0=1.00 TEND=100000 RR=0 TDRAG=20000'
SV = {'S0': 'GBAL=0', 'S1': 'GBAL=1', 'S2': 'GBAL=1 EF0=1', 'S3': 'GBAL=1 EF0=1 GRET=1', 'S4': 'GBAL=1 GRET=1 GCYC=1'}
for sp, chs in SPS:
    for ch in chs:
        for k, v in SV.items(): job(f"{k}_{sp}_{ch}", sp, ch, f"{ST} {v}")
        for g, gn in (('5e-4', 'g05'), ('2e-3', 'g20')): job(f"G_{sp}_{ch}_{gn}", sp, ch, f"{ST} GBAL=1 GAM={g}")
print('\n'.join(L))
