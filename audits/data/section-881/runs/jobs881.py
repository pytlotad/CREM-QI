# Audit 881: job list (name then env assignments; no trailing spaces).  local881.cpp: CLOCK 3, OMEGA 0, MODE 0, C 137, RR 3.
PS = 'M1=1 G1=2.00231930436'
PQM = {'H': 5.6797e-9, 'P': 1.4215e-9}   # hbar omega_21 A (hydrogen exact QM; Ps scaled ~ mu), a.u.
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
L = []
def job(name, sp, ch, f, tdrag=30000, tend=180000, extra=''):
    w = 2.0 if sp == 'H' else 4.0
    s = f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 N0=2.02 E0=0 W={w} DX={w / 5:.4f} TEND={tend} RR=3 PFIX={f * PQM[sp]:.6e} TDRAG={tdrag} RCUT={0.3 if sp == 'H' else 0.6} {CH[ch]} {extra}"
    L.append(' '.join(s.split()))
for f in (1, 10, 100, 300, 1000, 3000, 10000):
    for sp, chs in (('H', ('F0', 'F1')), ('P', ('pPs', 'oPs'))):
        for ch in chs: job(f"S_{sp}_{ch}_f{f}", sp, ch, f)
job('K', 'H', 'F0', 1000, tdrag=1000, tend=20000, extra='KAPPA=0')
L.sort(key=lambda s: -float(s.split('PFIX=')[1].split()[0]) * (0 if s.startswith('K') else 1))   # strongest drag first
print('\n'.join(L))
