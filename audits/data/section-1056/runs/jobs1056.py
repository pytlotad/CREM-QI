# Audit 1056: job list (as 880, n = 3 only; local878.cpp unchanged: CLOCK 3, OMEGA 0, MODE 0, C 137).  Control C = 880 O_P2_pPs.
PS = 'M1=1 G1=2.00231930436'
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
L = []
def job(name, sp, N0, ch, tend):
    w = 2.0 if sp == 'H' else 4.0
    s = f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 N0={N0:.2f} E0=0 W={w} DX={w / 5:.4f} TEND={tend} {CH[ch]}"
    L.append(' '.join(s.split()))
for arm, N0 in (('O', 3.02), ('U', 2.98)):
    for ch in ('F0', 'F1'): job(f"{arm}_H3_{ch}", 'H', N0, ch, 150000)
    for ch in ('pPs', 'oPs'): job(f"{arm}_P3_{ch}", 'P', N0, ch, 150000)
job('C_O_P2_pPs', 'P', 2.02, 'pPs', 100000)
print('\n'.join(L))
