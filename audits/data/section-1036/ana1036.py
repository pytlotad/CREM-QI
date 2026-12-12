# Audit 1036: spin dependence of the free-electron cyclotron rate.  Convention: C = [(omega(mu || B) - omega(mu anti B))/omega]
# / [hbar omega_c/(m c^2)].  (i) Salesi-Recami eq. (18), (ii) Dirac levels (g = 2), (iii) model's exact Tulczyjew form (993).
from mpmath import mp, mpf, sqrt, polyroots, nstr
mp.dps = 50
print("(i) Salesi-Recami (18): omega^3 - 4(m^2 - 3 e s H) omega + 4 m e H = 0, hbar = c = m = 1, omega_H = eH")
for sgn in (+1, -1):
    for x in (mpf('1e-12'), mpf('1e-9'), mpf('1e-6'), mpf('1e-3')):
        eH = sgn * x
        w = {}
        for s in (mpf(1)/2, -mpf(1)/2):
            r = polyroots([1, 0, -4*(1 - 3*s*eH), 4*eH], maxsteps=200, extraprec=200)
            small = min(r, key=lambda z: abs(z - eH))
            w[s] = small.real
            big = sorted([z.real for z in r if z is not small])
        spar = mpf(1)/2 if sgn > 0 else -mpf(1)/2    # moment (e/m) s parallel to H
        C = (abs(w[spar]) - abs(w[-spar])) / (x * x)
        print(f"  e {'+' if sgn>0 else '-'}  x {nstr(x,3):>6}  C_SR {nstr(C,12):>16}  "
              f"druk (20): omega_1/omega_H - 1 przy s=+1/2: {nstr(-3*x*sgn*mpf(1)/2,6)}; z (18): {nstr(w[mpf(1)/2]/eH-1,6)}"
              f"  (21) lewa strona (omega_-1/2 - omega_+1/2)/omega_H / x: {nstr((w[-mpf(1)/2]-w[mpf(1)/2])/eH/x*sgn,10)}")
print("(ii) Dirac (g = 2), m c^2 = 1, x = hbar omega_c/(m c^2): E^2 = 1 + 2x(n+1/2) -/+ x (mu || B: -x)")
for x in (mpf('1e-12'), mpf('1e-9'), mpf('1e-6'), mpf('1e-3')):
    for n in (0, 1000):
        E = lambda nn, par: sqrt(1 + 2*x*(nn + mpf(1)/2) + (-x if par else x))
        fpar, fanti = E(n+1, True) - E(n, True), E(n+1, False) - E(n, False)
        C = (fpar - fanti) / ((fpar + fanti)/2) / x
        g2 = 1 + 2*x*(n + 1)   # gamma^2 at the transition midpoint, spin-averaged
        print(f"  x {nstr(x,3):>6} n {n:>4}  C_D {nstr(C,12):>16}   1/gamma^2 {nstr(1/g2,12)}")
print("(iii) Tulczyjew (993, exact): p = v [gamma m - gamma^2 q (s.B)/(m c^2)], omega = |q| B / K; mu || B <-> q (s.B) > 0")
for x in (mpf('1e-9'),):
    for beta in (mpf('0.001'), mpf('0.01'), mpf('0.1'), mpf('0.5')):
        g = 1/sqrt(1 - beta**2)
        K = lambda par: g - g**2 * (x/2 if par else -x/2)
        C = (1/K(True) - 1/K(False)) * g / x
        print(f"  x {nstr(x,3)} v/c {nstr(beta,3):>5}  gamma {nstr(g,10)}  C_T {nstr(C,12):>16}   Dirac (1/gamma^2) {nstr(1/g**2,10)}")
print("(iv) liczby (CODATA 2018: e/m = 1.75882001076e11 C/kg, hbar = 1.054571817e-34 J s, m c^2 = 0.51099895000 MeV, h = 6.62607015e-34)")
em, hbar, mc2eV, h, cl = mpf('1.75882001076e11'), mpf('1.054571817e-34'), mpf('0.51099895000e6'), mpf('6.62607015e-34'), mpf('299792458')
eV = mpf('1.602176634e-19')
for name, B in (("Hanneke (tab. I)", mpf('5.36')), ("Salesi-Recami", mpf('3.4e-4'))):
    wc = em*B; nu = wc/(2*mp.pi); xx = hbar*wc/eV/mc2eV
    print(f"  {name}: B {nstr(B,4)} T  omega_c {nstr(wc,6)} rad/s  nu_c {nstr(nu,6)} Hz  lambda {nstr(cl/nu*1e9,6)} nm  "
          f"E {nstr(h*nu/eV,6)} eV  x {nstr(xx,6)}")
    for C in (1, 3):
        dw = C*xx*wc; dnu = dw/(2*mp.pi)
        print(f"     C = {C}: Delta omega {nstr(dw,6)} rad/s  Delta nu {nstr(dnu,6)} Hz  ({nstr(h*dnu/eV*1e6,6)} ueV)  "
              f"Delta nu/nu {nstr(C*xx,6)}")
    if name.startswith("Salesi"):
        for C in (1, 3):
            dw = C*xx*wc
            print(f"     C = {C}: 2 pi/Delta omega {nstr(2*mp.pi/dw,6)} s; przesuniecie po 40 min przy r = 0,5 m: {nstr(dw*2400*mpf('0.5')*1e3,6)} mm")
        print(f"     druk pracy 1,34e-6: 2 pi/1,34e-6 = {nstr(2*mp.pi/mpf('1.34e-6'),6)} s; 40 min, r = 0,5 m: {nstr(mpf('1.34e-6')*2400*mpf('0.5')*1e3,6)} mm")
