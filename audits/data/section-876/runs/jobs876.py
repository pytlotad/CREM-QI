# Audit 876: job list (one line per run: name then env assignments; no trailing spaces).
PS = 'M1=1 G1=2.00231930436'; C = 137.035999084
COM = f"MODE=1 WDELAY=1 LL=1 RCUT=0.1 C={C} E0=0 TEND=40000 DIP=1 DIPT0=20000 DIPP=10000 DIPW=8"
SPIN = {'H': (('F0', 'MS1=-0.5 MS2=0.5'), ('F1', 'MS1=0.5 MS2=0.5')), 'P': (('pPs', 'MS1=-0.5 MS2=0.5'), ('oPs', 'MS1=0.5 MS2=0.5'))}
L = []
for sp in ('H', 'P'):
    for n in (1, 2):
        for g, dn in (('L', 0.02), ('U', 0.25)):
            for ch, ms in SPIN[sp]:
                L.append(f"{g}_{sp}{n}_{ch} {COM} {PS + ' ' if sp == 'P' else ''}N0={n + dn:.2f} {ms}")
        L.append(f"K_{sp}{n} {COM} {PS + ' ' if sp == 'P' else ''}N0={n + 0.25:.2f} KAPPA=0")
print('\n'.join(l.strip() for l in L))
