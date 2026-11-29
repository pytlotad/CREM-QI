# Audit 884: job list (name then env assignments; no trailing spaces).  local884.cpp: CLOCK 3, OMEGA 0, MODE 0, C 137.
# F, L: RR 5 PFIX 0 GBAL 0 (a_1, a_2 only); R1 / R2: RR 4 (882 law) GBAL 1 GRET 1 / 2, jump delta 0.05.
PS = 'M1=1 G1=2.00231930436'
PQM = {'H': 5.6797e-9, 'P': 1.4215e-9}   # hbar omega_21 A (hydrogen exact QM; Ps scaled ~ mu), a.u.
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
L = []
def job(name, sp, ch, rr, f, nj=None, tend=180000, gbal=0, dxr=5, extra=''):
    w = 2.0 if sp == 'H' else 4.0
    jmp = f"TJ=30000 NJ={nj}" if nj else ''
    s = (f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 N0=2.02 E0=0 W={w} DX={w / dxr:.4f} TEND={tend} RR={rr} PFIX={f * PQM[sp]:.6e}"
         f" TDRAG=30000 GBAL={gbal} {jmp} RCUT={0.3 if sp == 'H' else 0.6} {CH[ch]} {extra}")
    L.append(' '.join(s.split()))
SPS = (('H', ('F0', 'F1')), ('P', ('pPs', 'oPs')))
FH = {'H': (300, 1000, 3000), 'P': (600, 2000, 6000)}
TE = {0: 500000, 1: 200000, 2: 120000}
for sp, chs in SPS:   # long R1 runs first
    for ch in chs: job(f"R1_{sp}_{ch}_f{FH[sp][0]}", sp, ch, 4, FH[sp][0], nj='1.865010', tend=TE[0], gbal=1, extra='GRET=1')
for i in (1, 2):
    for g in (1, 2):
        for sp, chs in SPS:
            for ch in chs: job(f"R{g}_{sp}_{ch}_f{FH[sp][i]}", sp, ch, 4, FH[sp][i], nj='1.865010', tend=TE[i], gbal=1, extra=f'GRET={g}')
for sp, chs in SPS:
    for ch in chs:
        for d, nj in (('d01', '1.970659'), ('d05', '1.865010'), ('d20', '1.581139')): job(f"L_{sp}_{ch}_{d}", sp, ch, 5, 0, nj=nj, tend=100000)
        job(f"F_{sp}_{ch}_g05", sp, ch, 5, 0, tend=60000, extra='GAM=5e-4')
        job(f"F_{sp}_{ch}_g20", sp, ch, 5, 0, tend=30000, extra='GAM=2e-3')
        job(f"F_{sp}_{ch}_dx8", sp, ch, 5, 0, tend=30000, dxr=8)
print('\n'.join(L))
