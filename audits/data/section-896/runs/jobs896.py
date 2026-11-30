# Audit 896: job list (name then env assignments; no trailing spaces).  Program ../../section-895/local895.cpp unchanged, XRET 0, EFIX 1, CANON 1, DIAG 1.
# Hydrogen MODE 1 with self-reaction LL 0 / 1.  B: locks at kappa k x (-0.2e-6 / mu), k 1 / 4 / 16, TEND 6e4.  K: kappa 0 (dissipation rate).
MU = 1836.15267343 / 1837.15267343
CH = {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}
ORB = {'e2': (2, 0.8660254), 'e6': (1, 0.6), 'c': (1, 0.0)}
L = []
def job(name, ms, n, e, kap, tend, ll):
    s = (f"{name} MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=0 LL={ll} CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W=2.0 DX=0.4000 TEND={tend}"
         f" RR=0 GBAL=0 RCUT=0.3 MS1={ms[0]} MS2={ms[1]} KAPPA={kap}")
    L.append(' '.join(s.split()))
for o, (n, e) in ORB.items():
    for k in (16, 4, 1):
        for ll in (1, 0):
            for ch, ms in CH.items(): job(f"B_{o}_{ch}_k{k}_L{ll}", ms, n, e, f"{-0.2e-6 * k / MU:.9e}", 60000, ll)
for o, (n, e) in ORB.items():
    for ll in (1, 0):
        for ch, ms in CH.items(): job(f"K_{o}_{ch}_L{ll}", ms, n, e, 0, 1200 if n == 1 else 6000, ll)
print('\n'.join(L))
