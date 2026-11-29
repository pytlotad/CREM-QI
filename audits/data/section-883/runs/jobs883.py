# Audit 883: job list (name then env assignments; no trailing spaces).  local883.cpp: CLOCK 3, OMEGA 0, MODE 0, C 137, GBAL 1; RR 5 / 4.
PS = 'M1=1 G1=2.00231930436'
PQM = {'H': 5.6797e-9, 'P': 1.4215e-9}   # hbar omega_21 A (hydrogen exact QM; Ps scaled ~ mu), a.u.
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
L = []
def job(name, sp, ch, rr, f, jump=True, tdrag=30000, tend=180000, extra=''):
    w = 2.0 if sp == 'H' else 4.0
    jmp = f"TJ={tdrag} NJ=1.865010" if jump else ''
    s = (f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 N0=2.02 E0=0 W={w} DX={w / 5:.4f} TEND={tend} RR={rr} PFIX={f * PQM[sp]:.6e}"
         f" TDRAG={tdrag} GBAL=1 {jmp} RCUT={0.3 if sp == 'H' else 0.6} {CH[ch]} {extra}")
    L.append(' '.join(s.split()))
SPS = (('H', ('F0', 'F1')), ('P', ('pPs', 'oPs')))
for sp, chs in SPS:   # long S runs first
    for ch in chs: job(f"S_{sp}_{ch}_f{300 if sp == 'H' else 600}", sp, ch, 4, 300 if sp == 'H' else 600, tend=500000)
for sp, chs in SPS:
    for ch in chs:
        for f in ((3000, 10000) if sp == 'H' else (6000, 20000)): job(f"J_{sp}_{ch}_f{f}", sp, ch, 5, f)
        job(f"Z_{sp}_{ch}_f{10000 if sp == 'H' else 20000}", sp, ch, 5, 10000 if sp == 'H' else 20000, jump=False)
job('K', 'H', 'F0', 5, 10000, tdrag=1000, tend=20000, extra='KAPPA=0')
print('\n'.join(L))
