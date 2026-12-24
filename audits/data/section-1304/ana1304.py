# Audyt 1304: czynnik Sommerfelda z fali kontinuum EBK modelu (jednolita postac Airy'ego z poprawka Langera, jak p1003) i anihilacja
# w locie pary e+ e- (p-Ps i o-Ps osobno).  Jednostki zredukowane: mu = 1, Z = 1, eta = 1/k (przyciaganie), E = k^2/2.
# Fala s (l = 0, L = 1/2), amplituda 1 w nieskonczonosci: u = C (zeta/Q)^(1/4) Ai(-zeta), C = sqrt(pi k);  S_EBK = lim (u/(k r))^2.
# Teoria (nie odniesienie): S = 2 pi eta / (1 - exp(-2 pi eta)); kontrola mpmath coulombf: F_0(-eta, rho)/rho -> C_0.
import mpmath as mp
mp.mp.dps = 30
B_PS = 6.8028465        # eV, energia wiazania Ps 1S w rzedzie wiodacym (Ry/2)
def S_qm(eta): return 2*mp.pi*eta/(1 - mp.e**(-2*mp.pi*eta))
def S_coulombf(eta):
    vals = [mp.coulombf(0, -eta, rho)/rho for rho in (mp.mpf('1e-12'), mp.mpf('1e-14'))]
    return vals[-1]**2, abs(vals[0]/vals[1] - 1)
def S_ebk(eta):
    k = 1/mp.mpf(eta); E = k*k/2; Lg = mp.mpf(1)/2
    r1 = (-2 + mp.sqrt(4 + 8*E*Lg*Lg))/(4*E)                     # wewnetrzny punkt zwrotny Q(r1) = 0
    Q = lambda r: 2*E + 2/r - Lg*Lg/r**2
    def u(r):
        T = mp.quad(lambda x: mp.sqrt(max(-Q(x), 0)), mp.linspace(r, r1, 2) if r > r1/10 else
                    [r] + [r1*mp.mpf(10)**(-j) for j in range(int(mp.floor(-mp.log10(r/r1))), 0, -1)] + [r1])
        zeta = -(mp.mpf(3)/2*T)**(mp.mpf(2)/3)
        return mp.sqrt(mp.pi*k)*(zeta/Q(r))**(mp.mpf(1)/4)*mp.airyai(-zeta)
    out = []
    for j in (8, 10, 12):
        r = r1*mp.mpf(10)**(-j); out.append((u(r)/(k*r))**2)
    return out[-1], abs(out[-2]/out[-1] - 1), r1
# tempa silnika (kontakt modelu) i pomiary
TAU_P, TAU_O = 125.161509e-12, 142.045781e-9            # s, silnik (Model.md)
MEAS_P, MEAS_O = (7.9909e9, 0.0017e9), (7.0404e6, 0.0013e6)   # 1/s: Al-Ramadhan i Gidley PRL 72, 1632 (1994); Vallery i in. PRL 90, 203402 (2003)
a0 = 5.29177210903e-11; aPs = 2*a0; re = 2.8179403262e-15; c = 299792458.0
psi0 = 1/(mp.pi*aPs**3)                                  # |psi_1s(0)|^2 Ps
def main():
    print("Kontrola i czynnik Sommerfelda (teoria, nie odniesienie):")
    print(" K_CM [eV]   eta      S_QM          coulombf/QM-1   S_EBK         EBK/QM-1     zbiez.EBK  r1")
    rows = []
    for K in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0):
        eta = mp.sqrt(B_PS/K); sq = S_qm(eta); sc, dc = S_coulombf(eta); se, de, r1 = S_ebk(eta)
        rows.append((K, eta, sq, sc, se))
        print(" %7.2f  %7.4f  %12.6f  %+.2e       %12.6f  %+.4e  %.1e    %.4f" % (K, eta, sq, sc/sq - 1, se, se/sq - 1, de, r1))
    R1 = all(abs(sc/sq - 1) < 1e-8 for K, eta, sq, sc, se in rows)
    R2 = all(abs(se/sq - 1) <= 0.02 for K, eta, sq, sc, se in rows if eta >= 1)
    R3 = abs(rows[0][4]/rows[0][2] - 1) < abs(rows[-1][4]/rows[-1][2] - 1)
    # anihilacja w locie: sigma v = Gamma_kanalu(1S) / |psi_1s(0)|^2 * S  (kanal spinowy wybrany: p-Ps singlet, o-Ps tryplet)
    print("\nAnihilacja w locie z kontaktu modelu (Gamma silnika / |psi_1s(0)|^2 * S_EBK); sigma = (sigma v)/v_wzgl:")
    gp, go = 1/TAU_P, 1/TAU_O
    svp0 = gp/psi0; svo0 = go/psi0
    print(" sigma v bez Coulomba: p-Ps (singlet) %.6e m^3/s = %.6f x 4 pi r_e^2 c; o-Ps (tryplet) %.6e m^3/s; srednia po spinach %.6f x pi r_e^2 c"
          % (svp0, svp0/(4*mp.pi*re*re*c), svo0, (svp0/4 + 3*svo0/4)/(mp.pi*re*re*c)))
    R4 = abs((svp0/4 + 3*svo0/4)/(mp.pi*re*re*c) - 1) <= 0.01
    me = 9.1093837139e-31; mu = me/2; eV = 1.602176634e-19
    print(" K_CM [eV]  v_wzgl/c    S_EBK      sigma p-Ps [cm^2]  sigma o-Ps [cm^2]  sigma srednia spin [cm^2]  tempo [1/s] przy n_e = 1e8 cm^-3: p / o")
    for K, eta, sq, sc, se in rows:
        v = mp.sqrt(2*K*eV/mu)
        sp = svp0*se/v*1e4; so = svo0*se/v*1e4; sa = (sp/4 + 3*so/4)
        print(" %7.2f  %.4e  %10.5f  %.6e     %.6e     %.6e             %.3e / %.3e" % (K, v/c, se, sp, so, sa, svp0*se*1e14, svo0*se*1e14))
    print("\nPomiar 1S (dla tempa kontaktu): p-Ps 7,9909(17) ns^-1, silnik %.4f ns^-1 (%+.2f sigma); o-Ps 7,0404(13) us^-1, silnik %.4f us^-1 (%+.2f sigma)"
          % (gp/1e9, (gp - MEAS_P[0])/MEAS_P[1], go/1e6, (go - MEAS_O[0])/MEAS_O[1]))
    for k_, v in zip(("R1", "R2", "R3", "R4"), (R1, R2, R3, R4)): print(k_, "TAK" if v else "NIE")
main()
