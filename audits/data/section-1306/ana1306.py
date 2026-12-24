# Audyt 1306: anihilacja w locie e+ e- z wydruku silnika INFLIGHT1306 (regula kontaktu silnika na przelocie, 1305).
# R2: przeliczenie X i P z K, L, w; R3: kwadratura pasma s (b < 1/k, jednorodnie w b^2) wobec wartosci Langera L = hbar/2 (1305);
# R4: estymator Horvitza-Thompsona z probki b ~ Rayleigh(sigma_b) wobec kwadratury; raport: <w> silnika wobec 1/4 (singlet Borna),
# przekroje kanalow p-Ps (2 gamma) i o-Ps (3 gamma).
import os, re, math
import mpmath as mp
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
hbar = 1.054571817e-34; me = 9.1093837139e-31; mu = me/2; eV = 1.602176634e-19
kc = 2.307077552e-28            # J m = e^2/(4 pi eps0)
runs = {"A05": (0.5, 300e-12), "A10": (1.0, 220e-12), "A50": (5.0, 100e-12)}
B_PS = 6.8028465
def X_of(K, L):                 # K [J], L [J s]
    p = math.sqrt(2*mu*K)
    if not (0 < L < hbar): return 0.0, float("nan")
    e = math.sqrt(1 + 2*K*L*L/(mu*kc*kc)); chi = 2*math.asin(1/e)
    return mu*(kc*mu*(math.pi + chi)/L + 2*p)/(2*math.pi*hbar*hbar), chi
log = open(os.path.join(D, "runs1306.log")).read() if os.path.exists(os.path.join(D, "runs1306.log")) else ""
R1 = "F BAJTOWO TAK" in log
print("R1 (F stary = nowy bajtowo):", "TAK" if R1 else "NIE")
ok2 = ok3 = ok4 = True
for tag, (Kev, sb) in runs.items():
    lines = open(os.path.join(D, "runs", tag, "inflight.txt")).read().splitlines()
    ev = [dict((k, float(v)) for k, v in re.findall(r"(\w+)=([-+0-9.eEna]+)", l)) for l in lines]
    K = ev[0]["K"]*eV; C = ev[0]["C"]; eps = ev[0]["eps"]
    k = math.sqrt(2*mu*K)/hbar
    worst = 0.0
    for g in ev:
        X, chi = X_of(g["K"]*eV, g["L"]*hbar)
        for a, b_ in ((X, g["X"]), (C*X*g["w"], g["P2g"]), (C*X*(1 - g["w"])*eps, g["P3g"])):
            if b_ != 0 or a != 0: worst = max(worst, abs(a/b_ - 1) if b_ != 0 else 1.0)
    if worst > 1e-9: ok2 = False
    # kwadratura pasma s: sigma_X = int_0^{1/k} 2 pi b X(b) db, L = hbar k b
    f = lambda b: 2*mp.pi*b*X_of(K, hbar*k*float(b))[0]
    quad = float(mp.quad(f, [0, 1e-6/k, 1e-3/k, 0.1/k, 1/k]))
    langer = math.pi/k**2*X_of(K, hbar/2)[0]
    d3 = quad/langer - 1
    if Kev <= 1.0 and abs(d3) > 0.03: ok3 = False
    # Horvitz-Thompson: E[2 pi sigma^2 exp(b^2/2 sigma^2) X]
    hts = [2*math.pi*sb*sb*math.exp(g["b"]**2/(2*sb*sb))*g["X"] for g in ev]
    n = len(hts); m = sum(hts)/n; se = math.sqrt(sum((h - m)**2 for h in hts)/(n - 1)/n)
    if abs(m - quad) > 3*se: ok4 = False
    wmean = sum(g["w"] for g in ev)/n; nband = sum(1 for g in ev if g["X"] > 0)
    eta = math.sqrt(B_PS/Kev)
    print("%s K_CM %.6f eV (eta %.4f), zdarzen %d, w pasmie s %d; 1/k %.2f pm; max odchylenie przeliczenia %.1e" % (tag, K/eV, eta, n, nband, 1e12/k, worst))
    print("   kwadratura pasma sigma_X = int 2 pi b X db %.6e s/m wobec Langera (pi/k^2) X(hbar/2) %.6e: %+.4e" % (quad, langer, d3))
    print("   Horvitz-Thompson %.6e +- %.6e (%.2f SE od kwadratury)" % (m, se, (m - quad)/se if se > 0 else float("nan")))
    sp = C*quad*1e4; so = C*eps*quad*1e4
    print("   przekroje kanalow (kwadratura): p-Ps (singlet, 2g) %.6e cm^2, o-Ps (tryplet, 3g) %.6e cm^2" % (sp, so))
    print("   srednia po spinach: Born (1/4 singlet) 2g %.6e, 3g %.6e cm^2; silnik (<w> = %.4f) 2g %.6e, 3g %.6e cm^2; 2g silnik/Born %.3f"
          % (0.25*sp, 0.75*so, wmean, wmean*sp, (1 - wmean)*so, wmean/0.25))
for k_, v in zip(("R2", "R3", "R4"), (ok2, ok3, ok4)): print(k_, "TAK" if v else "NIE")
