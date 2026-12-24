# Audyt 1304, diagnostyka po fakcie (nie werdykt): granica r -> 0 fali EBK bez logarytmicznej zbieznosci jednolitej postaci Airy'ego.
# Wewnatrz punktu zwrotnego Ai(x) = e^{-T}/(2 sqrt(pi) x^{1/4}) (1 - 5/(72 T) + ...), T = int_r^{r1} sqrt(-Q):  czysty WKB
# u_W = C/(2 sqrt pi) |Q|^{-1/4} e^{-T}; granica u_W/(k r) przy r -> 0 analitycznie: T = (1/2) ln(r1/r) + I_reg + o(1).
import mpmath as mp
mp.mp.dps = 30
B_PS = 6.8028465
def S_qm(eta): return 2*mp.pi*eta/(1 - mp.e**(-2*mp.pi*eta))
def S_wkb(eta):
    k = 1/mp.mpf(eta); E = k*k/2; Lg = mp.mpf(1)/2
    r1 = (-2 + mp.sqrt(4 + 8*E*Lg*Lg))/(4*E)
    Q = lambda r: 2*E + 2/r - Lg*Lg/r**2
    # I_reg = int_0^{r1} (sqrt(-Q) - 1/(2r)) dr  (+ (1/2) ln r1 z czesci osobliwej)
    Ireg = mp.quad(lambda x: mp.sqrt(max(-Q(x), 0)) - 1/(2*x), [0, r1/1000, r1/10, r1])
    # przy r -> 0: |Q|^{-1/4} -> sqrt(2 r), e^{-T} -> e^{-Ireg} sqrt(r/r1)  => u_W/r -> C/(2 sqrt pi) sqrt(2) e^{-Ireg}/sqrt(r1)
    C = mp.sqrt(mp.pi*k)
    lim = C/(2*mp.sqrt(mp.pi))*mp.sqrt(2)*mp.e**(-Ireg)/mp.sqrt(r1)
    return (lim/k)**2
print("K_CM [eV]  eta      S_QM         S_WKB(r->0)   WKB/QM     (pi/e = %.6f)" % (mp.pi/mp.e))
for K in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0, 1e-3, 1e-5):
    eta = mp.sqrt(B_PS/K); sq = S_qm(eta); sw = S_wkb(eta)
    print(" %9.5g  %8.4f  %12.6f  %12.6f  %.6f" % (K, eta, sq, sw, sw/sq))
