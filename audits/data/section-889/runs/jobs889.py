# Audit 889: job list (name then env assignments; no trailing spaces).  Program ../section-888/local888.cpp unchanged.
# Static n = 1 / n = 2 locks (RR 0, GBAL 0), spin channels isolated; C 137 and 274.
PS = 'M1=1 G1=2.00231930436'
L = []
def job(name, sp, ms1, ms2, n, c=137):
    w = 2.0 if sp == 'H' else 4.0
    s = (f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C={c} N0={n:.2f} E0=0 W={w} DX={w / 5:.4f} TEND=60000 RR=0 GBAL=0"
         f" RCUT={0.3 if sp == 'H' else 0.6} MS1={ms1} MS2={ms2}")
    L.append(' '.join(s.split()))
HC = {'Z': (0, 0), 'E': (0, 0.5), 'Pp': (0.5, 0), 'Pm': (-0.5, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}
PC = {'Z': (0, 0), 'E': (0, 0.5), 'Pp': (0.5, 0), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}
for n in (1, 2):
    for k, (a, b) in HC.items(): job(f"H_{k}_n{n}", 'H', a, b, n)
    for k, (a, b) in PC.items(): job(f"P_{k}_n{n}", 'P', a, b, n)
    for k in ('E', 'Pp'): job(f"H_{k}_n{n}_C274", 'H', *HC[k], n, 274)
    job(f"P_oPs_n{n}_C274", 'P', *PC['oPs'], n, 274)
print('\n'.join(L))
