# Audit 1273: basin of n in the local-field prototype (local878.cpp unchanged, as 880: CLOCK 3 S3, OMEGA 0, MODE 0, C 137, w 2 H / 4 Ps).
# G (grid, short): circular starts N0 in {1.40, 1.45, 1.50, 1.55, 1.60}, TEND 3e4 -- sign of the J_phi drift.  L (long): N0 1.40 and 1.60, TEND 3e5.
MH = 1836.15267343; PS = 'M1=1 G1=2.00231930436'
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
L = []
def job(name, sp, N0, ch, tend):
    w = 2.0 if sp == 'H' else 4.0
    L.append(' '.join(f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 N0={N0:.2f} E0=0 W={w} DX={w / 5:.4f} TEND={tend} {CH[ch]}".split()))
for N0 in (1.40, 1.60):
    for ch in ('F0', 'F1'): job(f"L{int(round(N0 * 100))}_H_{ch}", 'H', N0, ch, 300000)
    for ch in ('pPs', 'oPs'): job(f"L{int(round(N0 * 100))}_P_{ch}", 'P', N0, ch, 300000)
for N0 in (1.40, 1.45, 1.50, 1.55, 1.60):
    for ch in ('F0', 'F1'): job(f"G{int(round(N0 * 100))}_H_{ch}", 'H', N0, ch, 30000)
    for ch in ('pPs', 'oPs'): job(f"G{int(round(N0 * 100))}_P_{ch}", 'P', N0, ch, 30000)
print('\n'.join(L))
