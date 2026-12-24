# Audyt 1302: zespol orbit silnika zamiast jednej trajektorii -- czy dodatni zespol klasycznych orbit (stanow koherentnych) odtwarza
# polaryzacje kolowa Lyman alfa po splataniu spin-orbita (QM: sama FS daje R = P3/L_perp = 1 przy <L_z> = 7/9)?
# Sama FS: L i S precesuja wokol stalego J = L + S z czestoscia a|J| (dL/dt = a S x L = a J x L), L startuje wzdluz z, wiec
# c(t) = cos(L, z) = cos^2 al + sin^2 al cos(w t), al = kat(L, J).  Srednie z wagami Gamma e^{-Gamma t} analitycznie:
# <cos wt> = G^2/(G^2 + w^2), <cos^2 wt> = 1/2 + 1/2 G^2/(G^2 + 4 w^2).  Foton: natezenie ~ 1 + c^2, czesc kolowa ~ 2c (1053b).
# R = sum p <2c> / sum p <1 + c^2>; nierownosc Jensena: R <= 2<c>/(1 + <c>^2), rownosc tylko gdy c = const.
import numpy as np
FS = 10969.044328; HF12, HF32 = 59.18, 23.67; TAU = 1.596e-3; G = 1.0/TAU
W = lambda f: 2*np.pi*f
LL, SS = 1.5, 1.0
R1301_FS_A = 0.902614      # out/ana1301.txt (ODE, wariant A, tylko FS)
# ---------- QM (teoria, nie odniesienie), jak ana1301.py ----------
def jm(j):
    m = np.arange(j, -j-1, -1); d = len(m)
    jz = np.diag(m).astype(complex); jp = np.zeros((d, d), complex)
    for k in range(1, d): jp[k-1, k] = np.sqrt(j*(j+1) - m[k]*(m[k]+1))
    return (jp + jp.conj().T)/2, (jp - jp.conj().T)/(2j), jz
Lx, Ly, Lz = jm(1); Sx, Sy, Sz = jm(0.5); Ix, Iy, Iz = jm(0.5)
E3, E2 = np.eye(3), np.eye(2)
def kr(a, b, c): return np.kron(np.kron(a, b), c)
L = [kr(x, E2, E2) for x in (Lx, Ly, Lz)]; S = [kr(E3, x, E2) for x in (Sx, Sy, Sz)]; I = [kr(E3, E2, x) for x in (Ix, Iy, Iz)]
J = [L[k] + S[k] for k in range(3)]; JI = sum(J[k]@I[k] for k in range(3)); J2 = sum(x@x for x in J)
P32 = (J2 - 0.75*np.eye(12))/3.0; P12 = np.eye(12) - P32
def qm(fs=True, hfs=True):
    H = np.zeros((12, 12), complex)
    if fs: H += W(FS)*P32
    if hfs: H += W(HF12)*(P12@JI@P12) + W(HF32)/2.0*(P32@JI@P32)
    e, U = np.linalg.eigh(H); rho0 = kr(np.diag([1.0, 0, 0]), E2/2, E2/2)
    r = U.conj().T@rho0@U; om = e[:, None] - e[None, :]; ri = U@(r*G/(G + 1j*om))@U.conj().T
    up = np.array([1, 0.0]); dn = np.array([0, 1.0]); sg = (np.kron(up, dn) - np.kron(dn, up))/np.sqrt(2)
    Ps0 = np.outer(sg, sg); out = {}
    for name, Psp in (("F=0", Ps0), ("F=1", np.eye(4) - Ps0), ("razem", np.eye(4))):
        Ip = np.real(np.trace(np.kron(np.diag([1.0, 0, 0]), Psp)@ri)); Im = np.real(np.trace(np.kron(np.diag([0, 0, 1.0]), Psp)@ri))
        out[name] = (Ip - Im)/(Ip + Im)
    out["Lz"] = np.real(np.trace(L[2]@ri))
    out["pm"] = [np.real(np.trace(kr(np.diag(v), E2, E2)@ri)) for v in ([1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0])]
    return out
# ---------- zespoly klasyczne ----------
def moments(cos2a, w):
    s2 = 1 - cos2a; k1 = G*G/(G*G + w*w); k2 = G*G/(G*G + 4*w*w)
    mc = cos2a + s2*k1; mc2 = cos2a**2 + 2*cos2a*s2*k1 + s2*s2*(0.5 + 0.5*k2)
    return mc, mc2                                  # <c>, <c^2> z waga Gamma e^{-Gamma t}
def ens(items):                                     # items: (p, <c>, <c^2>)
    p = np.array([x[0] for x in items]); mc = np.array([x[1] for x in items]); mc2 = np.array([x[2] for x in items])
    N = np.sum(p*2*mc); D = np.sum(p*(1 + mc2)); m = np.sum(p*mc)/np.sum(p)
    # Jensen (czas i zespol): D/sum p = 1 + <c^2> >= 1 + m^2, N/sum p = 2m
    return N/D, m
def ens_born(variant):                                    # Born: |J| = j + 1/2, P(j) = (2j + 1)/6
    a = W(FS)/LL; items = []; ch = {}
    for j, p in ((0.5, 1/3), (1.5, 2/3)):
        Jl = j + 0.5; ca = (LL*LL + Jl*Jl - SS*SS)/(2*LL*Jl)
        aa = a*(1.5/Jl) if variant == "B" else a
        mc, mc2 = moments(ca*ca, aa*Jl); items.append((p, mc, mc2)); ch[j] = 2*mc/(1 + mc2)
    R, m = ens(items); return R, m, ch
def ens_iso(n=4000):                                     # S izotropowe (|S| = 1), bez wyboru j: cos(L,S) = u jednorodne
    a = W(FS)/LL; u, wq = np.polynomial.legendre.leggauss(n)
    Jm = np.sqrt(LL*LL + SS*SS + 2*LL*SS*u); ca = (LL + SS*u)/Jm
    mc, mc2 = moments(ca*ca, a*Jm)
    return ens(list(zip(wq/2, mc, mc2)))
def static(items):                                  # zespol statyczny orbit o stalym c (stozki 1300): items (p, c)
    return ens([(p, c, c*c) for p, c in items])
jensen = lambda m: 2*m/(1 + m*m)
def main():
    q0 = qm(True, False); qa = qm(True, True)
    print("QM (teoria, nie odniesienie), tylko FS: R %.6f (1S F=0 %.6f, F=1 %.6f); <L_z> %.6f; p_m(+1, 0, -1) %.6f %.6f %.6f"
          % (q0["razem"], q0["F=0"], q0["F=1"], q0["Lz"], *q0["pm"]))
    print("QM (teoria, nie odniesienie), FS + hfs: R %.6f (1S F=0 %.6f, F=1 %.6f); <L_z> %.6f; p_m(+1, 0, -1) %.6f %.6f %.6f"
          % (qa["razem"], qa["F=0"], qa["F=1"], qa["Lz"], *qa["pm"]))
    pp, p0 = q0["pm"][0], q0["pm"][1]
    res = {}
    rA, mA, chA = ens_born("A"); rB, mB, chB = ens_born("B"); r1, m1 = ens_iso()
    res["E1 S izotropowe (dynamika)"] = (r1, m1)
    res["E2 Born |J|, wariant A (dynamika)"] = (rA, mA); res["E2 Born |J|, wariant B (dynamika)"] = (rB, mB)
    res["E3a stozki 1300 z p_m QM (c 2/3 i 0)"] = static([(pp, 1/1.5), (p0, 0.0)])
    res["E3b orbita c=1 (m=+1) + stozek c=0 (m=0) z p_m QM"] = static([(pp, 1.0), (p0, 0.0)])
    res["E3c wszystkie orbity c = <L_z>_QM / l (optimum Jensena)"] = static([(1.0, q0["Lz"])])
    for k, (r, m) in res.items(): print("  %-55s R %.6f  <c> %.6f  Jensen 2<c>/(1+<c>^2) %.6f" % (k, r, m, jensen(m)))
    print("  E2 kanaly j (A / B): j 1/2 %.6f / %.6f; j 3/2 %.6f / %.6f" % (chA[0.5], chB[0.5], chA[1.5], chB[1.5]))
    R1 = abs(rA - R1301_FS_A) <= 1e-4
    R2 = all(r <= jensen(m) + 1e-12 for r, m in res.values())
    Rmax = max(r for r, m in res.values())
    R3 = Rmax < 0.98
    bFS = jensen(q0["Lz"]); bHF = jensen(qa["Lz"])
    R4 = bFS < 0.98
    R5 = bHF < qa["razem"]
    print("E2 A analitycznie %.6f wobec ODE 1301 %.6f (roznica %.2e)" % (rA, R1301_FS_A, rA - R1301_FS_A))
    print("max R zespolow %.6f; granica Jensena przy <L_z>_QM: tylko FS %.6f (QM R %.6f), FS + hfs %.6f (QM R %.6f)"
          % (Rmax, bFS, q0["razem"], bHF, qa["razem"]))
    for k, v in zip(["R1", "R2", "R3", "R4", "R5"], [R1, R2, R3, R4, R5]): print(k, "TAK" if v else "NIE")
main()
