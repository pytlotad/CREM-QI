# Audit 880: job list (name then env assignments; no trailing spaces).  local878.cpp unchanged: CLOCK 3, OMEGA 0, MODE 0, C 137.
MH = 1836.15267343; PS = 'M1=1 G1=2.00231930436'
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
L = []
def job(name, sp, n, e, N0, ch, tend=None, extra=''):
    w = 2.0 if sp == 'H' else 4.0; tend = tend or (150000 if n == 1 else 100000)
    s = f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 N0={N0:.2f} E0={e} W={w} DX={w / 5:.4f} TEND={tend} {CH[ch]} {extra}"
    L.append(' '.join(s.split()))
for arm, e, dn in (('O', 0, 0.02), ('U', 0, -0.02), ('E', 0.85, 0.02), ('R', 0.95, 0.02)):
    for n in (1, 2):
        for ch in ('F0', 'F1'): job(f"{arm}_H{n}_{ch}", 'H', n, e, n + dn, ch)
        for ch in ('pPs', 'oPs'): job(f"{arm}_P{n}_{ch}", 'P', n, e, n + dn, ch)
job('K', 'H', 1, 0.85, 1.02, 'F0', tend=40000, extra='KAPPA=0')
# longest first: hydrogen n = 1 eccentric, then n = 1, then n = 2
key = lambda s: (('N0=1' in s or 'N0=0' in s) and 'M1=1' not in s, 'N0=1' in s or 'N0=0' in s, float(s.split('E0=')[1].split()[0]))
L.sort(key=key, reverse=True)
print('\n'.join(L))
