# Audyt 1305: kontakt pary swobodnej z reguly kontaktu silnika (Quigg-Rosner, import 10 / 593): kontakt stanu s = granica l -> 0
# czlonu odsrodkowego reguly B, z gestoscia 1/(2 pi).  Stan zwiazany: n = mu <V'>/(2 pi hbar^2) na orbicie Langera L = hbar/2.
# Kontinuum (normalizacja na energie, dn/dE = T/(2 pi hbar)):  rho_E(0) = mu/(2 pi hbar^2) (1/(2 pi hbar)) int L^2/(mu r^3) dt, a bilans
# sil radialnych na przelocie daje int L^2/(mu r^3) dt = int V' dt + 2 p (pped radialny -p -> +p).  Fala plaska: rho_E(0) = mu k S/(2 pi^2 hbar^2),
# wiec S_QR = 1 + int V' dt / (2 p), przy L = hbar/2: int V' dt = k_c mu (pi + chi)/L, chi = 2 arcsin(1/e), e^2 = 1 + (L/hbar)^2/eta^2
# => S_QR = 1 + eta (pi + 2 arctan(2 eta)).  Teoria (nie odniesienie): S = 2 pi eta/(1 - e^{-2 pi eta}).
# Jednostki zredukowane: mu = 1, hbar = 1, k_c = 1 (Coulomb), a = 1, eta = 1/k.
import mpmath as mp
mp.mp.dps = 30
B_PS = 6.8028465
def S_qm(eta): return 2*mp.pi*eta/(1 - mp.e**(-2*mp.pi*eta))
def S_qr(eta): return 1 + eta*(mp.pi + 2*mp.atan(2*eta))
def S_V(eta): return eta*(mp.pi + 2*mp.atan(2*eta))            # wariant bez impulsu radialnego (tylko int V' dt)
def intVp_numeric(eta, L=mp.mpf(1)/2):
    # hiperbola Keplera przy przyciaganiu: u = 1/r = (1 + e cos phi)/p_s, p_s = L^2, dt = r^2 dphi / L; int V' dt = int (1/r^2) r^2 dphi/L
    # = (zakres phi)/L; zakres: 1 + e cos phi > 0 -> |phi| < arccos(-1/e).  Liczone kwadratura po t z r(phi), nie wzorem.
    k = 1/mp.mpf(eta); E = k*k/2; e = mp.sqrt(1 + 2*E*L*L); ps = L*L
    ph0 = mp.acos(-1/e)
    r = lambda ph: ps/(1 + e*mp.cos(ph))
    f = lambda ph: (1/r(ph)**2)*(r(ph)**2/L)               # V'(r) dt/dphi
    return mp.quad(f, [-ph0, 0, ph0])
TAU_P, TAU_O = 125.161509e-12, 142.045781e-9
a0 = 5.29177210903e-11; aPs = 2*a0; c = 299792458.0; me = 9.1093837139e-31; mu = me/2; eV = 1.602176634e-19
psi0 = 1/(mp.pi*aPs**3)
EBK1304 = {0.1: 60.379410, 0.5: 27.068306, 1.0: 19.197945, 2.0: 13.655753, 5.0: 8.785473, 10.0: 6.378503, 30.0: 4.018667, 100.0: 2.680202}
def main():
    print(" K_CM [eV]    eta        S teorii      S_QR          QR/S-1        S_V/S-1      EBK1304/S-1   intV'dt num/analit-1")
    rows = []
    for K in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0, 1e-5, 1e7):
        eta = mp.sqrt(B_PS/K); sq = S_qm(eta); sr = S_qr(eta); sv = S_V(eta)
        num = intVp_numeric(eta); ana = (mp.pi + 2*mp.atan(2*eta))/(mp.mpf(1)/2)
        eb = EBK1304.get(K)
        rows.append((K, eta, sq, sr, sv, num/ana - 1))
        print(" %10.4g  %10.5g  %12.6f  %12.6f  %+.4e  %+.4e  %s  %+.1e"
              % (K, eta, sq, sr, sr/sq - 1, sv/sq - 1, ("%+.4e" % (eb/sq - 1)) if eb else "     --    ", num/ana - 1))
    main8 = [x for x in rows if x[0] in EBK1304]
    R1 = all(abs(x[5]) < 1e-10 for x in rows) and abs(rows[-1][3]/rows[-1][2] - 1) < 1e-5
    R2 = all(abs(x[3]/x[2] - 1) <= 0.02 for x in main8)
    R3 = abs(rows[-2][3]/rows[-2][2] - 1) < 1e-4
    R4 = abs(rows[7][4]/rows[7][2] - 1) > 0.2
    worst = max(main8, key=lambda x: abs(x[3]/x[2] - 1))
    print("\nNajwieksze odstepstwo QR w 0,1-100 eV: %+.4e przy %.3g eV (eta %.4f)" % (worst[3]/worst[2] - 1, worst[0], worst[1]))
    gp, go = 1/TAU_P, 1/TAU_O; svp0 = gp/psi0; svo0 = go/psi0
    print("\nPrzekroje anihilacji w locie z S_QR (kontakt silnika: sigma v = Gamma_kanalu(1S)/|psi_1s(0)|^2 x S):")
    print(" K_CM [eV]   S_QR       sigma p-Ps [cm^2]  sigma o-Ps [cm^2]  srednia spin [cm^2]  (z S teorii: p-Ps)")
    for K, eta, sq, sr, sv, d in main8:
        v = mp.sqrt(2*K*eV/mu); sp = svp0*sr/v*1e4; so = svo0*sr/v*1e4
        print(" %7.2f  %10.5f  %.6e     %.6e     %.6e          %.6e" % (K, sr, sp, so, sp/4 + 3*so/4, svp0*sq/v*1e4))
    for k_, v in zip(("R1", "R2", "R3", "R4"), (R1, R2, R3, R4)): print(k_, "TAK" if v else "NIE")
main()
