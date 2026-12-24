# Audyt 1301: prognoza depolaryzacji polaryzacji kolowej Lyman alfa wodoru (2P -> 1S) przy orientacji 2p z wzbudzenia jako
# parametrze wejscia: R = P3 / L_perp (foton wzdluz osi orientacji z, stan poczatkowy m_L = +1, spiny e i p nieuporzadkowane).
# QM (teoria, nie odniesienie): macierz gestosci 12 stanow |m_L m_S m_I>, H = struktura subtelna + nadsubtelna w kazdym J, calka z
# Gamma e^{-Gamma t}.  Model: klasyczne wektory L, S, I (dlugosci Langera l + 1/2, s + 1/2, i + 1/2), j i F z reguly Borna (P(j), P(F|j)),
# precesja dL/dt = (aS + AI) x L itd.; foton: intensywnosc wzdluz z ~ 1 + c^2, czesc kolowa ~ 2c, c = cos(L, z) (regula 1053b).
import numpy as np
from scipy.integrate import solve_ivp
FS = 10969.044328          # MHz, 2P3/2 - 2P1/2 silnika (1298)
HF12, HF32 = 59.18, 23.67  # MHz, nadsubtelna 2P1/2 (F1 - F0) i 2P3/2 (F2 - F1) silnika (1298, hfsmix)
TAU = 1.596e-3             # us, tau(2p) (QM / silnik 1,5962 ns; pomiar 1,600(4) ns Bickel-Goodman)
G = 1.0/TAU                # 1/us
W = lambda f: 2*np.pi*f    # MHz -> rad/us
# ---------- QM ----------
def jm(j):
    m = np.arange(j, -j-1, -1); d = len(m)
    jz = np.diag(m).astype(complex); jp = np.zeros((d, d), complex)
    for k in range(1, d): jp[k-1, k] = np.sqrt(j*(j+1) - m[k]*(m[k]+1))
    return (jp + jp.conj().T)/2, (jp - jp.conj().T)/(2j), jz
Lx, Ly, Lz = jm(1); Sx, Sy, Sz = jm(0.5); Ix, Iy, Iz = jm(0.5)
E3, E2 = np.eye(3), np.eye(2)
def kr(a, b, c): return np.kron(np.kron(a, b), c)
L = [kr(x, E2, E2) for x in (Lx, Ly, Lz)]; S = [kr(E3, x, E2) for x in (Sx, Sy, Sz)]; I = [kr(E3, E2, x) for x in (Ix, Iy, Iz)]
LS = sum(L[k]@S[k] for k in range(3)); J = [L[k] + S[k] for k in range(3)]; JI = sum(J[k]@I[k] for k in range(3))
J2 = sum(x@x for x in J)
P32 = (J2 - 0.75*np.eye(12))/(15/4 - 3/4); P12 = np.eye(12) - P32
def qm_R(fs=True, hfs=True):
    H = np.zeros((12, 12), complex)
    if fs: H += W(FS)*P32
    if hfs: H += W(HF12)/1.0*(P12@JI@P12) + W(HF32)/2.0*(P32@JI@P32)   # A_J: F-podzial = A (J = 1/2), 2A (J = 3/2)
    e, U = np.linalg.eigh(H)
    pL = np.diag([1.0, 0, 0]); rho0 = kr(pL, E2/2, E2/2)
    r = U.conj().T@rho0@U; om = e[:, None] - e[None, :]
    ri = U@(r*G/(G + 1j*om))@U.conj().T          # calka Gamma e^{-Gt} rho(t)
    # projektory spinowe 1S: F = 0 (singlet), F = 1 (tryplet)
    up = np.array([1, 0.0]); dn = np.array([0, 1.0])
    sing = (np.kron(up, dn) - np.kron(dn, up))/np.sqrt(2); Ps0 = np.outer(sing, sing); Ps1 = np.eye(4) - Ps0
    out = {}
    for name, Psp in (("F=0", Ps0), ("F=1", Ps1), ("razem", np.eye(4))):
        Ip = np.real(np.trace(np.kron(np.diag([1.0, 0, 0]), Psp)@ri)); Im = np.real(np.trace(np.kron(np.diag([0, 0, 1.0]), Psp)@ri))
        out[name] = ((Ip - Im)/(Ip + Im), Ip + Im)
    out["Lz"] = np.real(np.trace(L[2]@ri))
    return out
# ---------- model klasyczny ----------
LL, SS, II = 1.5, 1.0, 1.0
def cosang(a, b, c): return (a*a + b*b - c*c)/(2*a*b)     # kat miedzy a i b przy |a + b| = c ... uzycie nizej
def perp(u):
    v = np.cross(u, [1.0, 0, 0]) if abs(u[0]) < 0.9 else np.cross(u, [0, 1.0, 0]); return v/np.linalg.norm(v)
def classical(j, f, variant, nphi=32, fs=True, hfs=True):
    Jl, Fl = j + 0.5, f + 0.5
    a = W(FS)/1.5 if fs else 0.0
    A = (W(HF12) if j == 0.5 else W(HF32)/2.0) if hfs else 0.0
    if variant == "B":   # czestosci precesji = roznice poziomow (DeltaE / hbar) zamiast A|F| i a|J|
        a *= 1.5/Jl; A *= (1.0 if j == 0.5 else 2.0)/Fl
    cLS = (Jl*Jl - LL*LL - SS*SS)/(2*LL*SS); cJI = (Fl*Fl - Jl*Jl - II*II)/(2*Jl*II)
    Lv = np.array([0, 0, LL]); Sv = SS*(cLS*np.array([0, 0, 1.0]) + np.sqrt(1 - cLS**2)*np.array([1.0, 0, 0]))
    Jv = Lv + Sv; jh = Jv/np.linalg.norm(Jv); e1 = perp(jh); e2 = np.cross(jh, e1)
    T = 12.0/G; ts = np.linspace(0, T, 24001); w = G*np.exp(-G*ts); N = D = 0.0
    for k in range(nphi):
        ph = 2*np.pi*k/nphi
        Iv = II*(cJI*jh + np.sqrt(max(0.0, 1 - cJI**2))*(np.cos(ph)*e1 + np.sin(ph)*e2))
        def rhs(t, y):
            l, s, i = y[:3], y[3:6], y[6:]
            return np.concatenate([np.cross(a*s + A*i, l), np.cross(a*l + A*i, s), np.cross(A*(l + s), i)])
        sol = solve_ivp(rhs, (0, T), np.concatenate([Lv, Sv, Iv]), t_eval=ts, rtol=1e-10, atol=1e-12, method='DOP853')
        c = sol.y[2]/LL
        N += np.trapezoid(w*2*c, ts); D += np.trapezoid(w*(1 + c*c), ts)
    return N/nphi, D/nphi
def model_R(variant, fs=True, hfs=True):
    chans = [(0.5, 0, 1/3*1/4), (0.5, 1, 1/3*3/4), (1.5, 1, 2/3*3/8), (1.5, 2, 2/3*5/8)]   # Born: P(j) (2j+1)/6, P(F|j) (2F+1)/(2(2j+1))
    res = {}; Nt = Dt = 0.0
    for j, f, p in chans:
        n, d = classical(j, f, variant, fs=fs, hfs=hfs); res[(j, f)] = (n/d, p); Nt += p*n; Dt += p*d
    return Nt/Dt, res
def main():
    print("Gamma = %.3f /us (Gamma/2pi = %.2f MHz); FS %.6f MHz; hfs 2P1/2 %.2f, 2P3/2 %.2f MHz" % (G, G/(2*np.pi), FS, HF12, HF32))
    q0 = qm_R(False, False); qf = qm_R(True, False); qa = qm_R(True, True)
    print("QM (teoria, nie odniesienie): R bez sprzezen %.6f; tylko FS %.6f; FS + hfs %.6f (F=0 %.6f, F=1 %.6f; udzial intensywnosci F=0 %.4f)"
          % (q0["razem"][0], qf["razem"][0], qa["razem"][0], qa["F=0"][0], qa["F=1"][0], qa["F=0"][1]/qa["razem"][1]))
    print("QM <L_z> calkowane: bez %.6f, FS %.6f, FS + hfs %.6f" % (q0["Lz"], qf["Lz"], qa["Lz"]))
    m0, _ = model_R("A", fs=False, hfs=False)
    mfA, rfA = model_R("A", hfs=False); mfB, rfB = model_R("B", hfs=False)
    maA, raA = model_R("A"); maB, raB = model_R("B")
    print("Model: R bez sprzezen %.6f; tylko FS: A %.6f, B %.6f; FS + hfs: A %.6f, B %.6f" % (m0, mfA, mfB, maA, maB))
    for (j, f), (r, p) in raA.items():
        print("  model kanal j %.1f F %d (Born %.4f): R A %.6f, B %.6f; tylko FS A %.6f" % (j, f, p, r, raB[(j, f)][0], rfA[(j, f)][0]))
    R1 = abs(q0["razem"][0] - 1) < 1e-9 and abs(m0 - 1) < 1e-6
    R2 = abs(mfA - qf["razem"][0]) <= 0.1
    R3 = (qf["razem"][0] - qa["razem"][0]) > 0.05
    R4 = abs(maA - qa["razem"][0]) <= 0.1
    for k, v in zip(["R1", "R2", "R3", "R4"], [R1, R2, R3, R4]): print(k, "TAK" if v else "NIE")
    print("R5 (raport): QM F=0 %.6f / F=1 %.6f; model wariant A / B %.6f / %.6f" % (qa["F=0"][0], qa["F=1"][0], maA, maB))
main()
