# Audit 882: job list (name then env assignments; no trailing spaces).  local882.cpp: CLOCK 3, OMEGA 0, MODE 0, C 137; GBAL, RR 3 / 4.
PS = 'M1=1 G1=2.00231930436'
PQM = {'H': 5.6797e-9, 'P': 1.4215e-9}   # hbar omega_21 A (hydrogen exact QM; Ps scaled ~ mu), a.u.
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
NJ = {0.05: 1.865010, 0.01: 1.970659}   # 2 / sqrt(1 + 3 delta)
L = []
def job(name, sp, ch, rr, f, gbal=1, delta=None, tdrag=30000, tend=180000, extra=''):
    w = 2.0 if sp == 'H' else 4.0
    jmp = f"TJ={tdrag} NJ={NJ[delta]:.6f}" if delta else ''
    s = (f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 N0=2.02 E0=0 W={w} DX={w / 5:.4f} TEND={tend} RR={rr} PFIX={f * PQM[sp]:.6e}"
         f" TDRAG={tdrag} GBAL={gbal} {jmp} RCUT={0.3 if sp == 'H' else 0.6} {CH[ch]} {extra}")
    L.append(' '.join(s.split()))
SPS = (('H', ('F0', 'F1')), ('P', ('pPs', 'oPs')))
FJ = {'H': (1000, 3000, 10000), 'P': (2000, 6000, 20000)}
for sp, chs in SPS:
    for ch in chs:
        for f in FJ[sp]: job(f"J_{sp}_{ch}_f{f}", sp, ch, 4, f, delta=0.05)
        job(f"D_{sp}_{ch}_f{FJ[sp][1]}", sp, ch, 4, FJ[sp][1], delta=0.01)
        for f in (1, 10, 100): job(f"A_{sp}_{ch}_f{f}", sp, ch, 3, f)
job('K', 'H', 'F0', 4, 10000, gbal=0, delta=0.05, tdrag=1000, tend=20000, extra='KAPPA=0')
print('\n'.join(L))
