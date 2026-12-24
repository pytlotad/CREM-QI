# Audyt 1299: kat Hannaya (klasyczny) a faza Berry'ego (kwantowa) z polowka Maslowa.
# Uogolniony oscylator H = (X q^2 + 2 Y q p + Z p^2)/2, petla parametrow X = 1 + a cos s, Y = a sin s, Z = 1, s = 2 pi t / T.
# Klasycznie: kat Hannaya dth = theta(T) - theta(0) - int omega dt (T -> inf), I = H/omega; kwantowo: faza Berry'ego gamma_n (hbar = 1).
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.integrate import quad
A = 0.3
def par(s): return 1.0 + A*np.cos(s), A*np.sin(s), 1.0
def omega(s):
    X, Y, Z = par(s); return np.sqrt(X*Z - Y*Y)
def angle_action(q, p, s):
    X, Y, Z = par(s); w = np.sqrt(X*Z - Y*Y); P = p + Y*q/Z
    I = 0.5*(X*q*q + 2*Y*q*p + Z*p*p)/w
    return np.arctan2(q*np.sqrt(w/Z), P*np.sqrt(Z/w)), I
def from_angle_action(th, I, s):
    X, Y, Z = par(s); w = np.sqrt(X*Z - Y*Y)
    q = np.sqrt(2*I*Z/w)*np.sin(th); P = np.sqrt(2*I*w/Z)*np.cos(th); return q, P - Y*q/Z
def classical(I0, th0, T):
    def f(t, y):
        s = 2*np.pi*t/T; X, Y, Z = par(s); q, p, ph = y
        return [Y*q + Z*p, -(X*q + Y*p), np.sqrt(X*Z - Y*Y)]
    q0, p0 = from_angle_action(th0, I0, 0.0)
    nst = int(40*T) + 1000; ts = np.linspace(0, T, nst)
    sol = solve_ivp(f, (0, T), [q0, p0, 0.0], t_eval=ts, rtol=1e-11, atol=1e-13, method='DOP853')
    th = np.unwrap(np.array([angle_action(sol.y[0][k], sol.y[1][k], 2*np.pi*ts[k]/T)[0] for k in range(nst)]))
    _, I1 = angle_action(sol.y[0][-1], sol.y[1][-1], 2*np.pi)
    return th[-1] - th[0] - sol.y[2][-1], I1
def hannay(I0, T, nph=8):
    d = []; dI = []
    for j in range(nph):
        dth, I1 = classical(I0, 2*np.pi*j/nph, T)
        d.append(dth); dI.append(I1/I0 - 1)
    d = np.array(d); dI = np.array(dI)
    m = np.angle(np.mean(np.exp(1j*d)))
    return m, np.max(np.abs(d - m)), np.max(np.abs(dI))
def berry(nmax=4, N=80, M=2000):
    a = np.diag(np.sqrt(np.arange(1, N)), 1); q = (a + a.T)/np.sqrt(2); p = 1j*(a.T - a)/np.sqrt(2)
    qq = q@q; pp = p@p; qp = q@p + p@q
    vecs = []
    for k in range(M):
        X, Y, Z = par(2*np.pi*k/M)
        Hm = 0.5*(X*qq + Y*qp + Z*pp); Hm = 0.5*(Hm + Hm.conj().T)
        e, v = eigh(Hm); vecs.append(v[:, :nmax])
    vecs.append(vecs[0]); out = []
    for n in range(nmax):
        prod = 1.0 + 0j
        for k in range(M): prod *= np.vdot(vecs[k][:, n], vecs[k+1][:, n])
        out.append(-np.angle(prod))
    X, Y, Z = par(0.0); Hm = 0.5*(X*qq + Y*qp + Z*pp); e = eigh(0.5*(Hm + Hm.conj().T), eigvals_only=True)[:nmax]
    return np.array(out), e
def main():
    print("A = %.2f; omega(0) = %.6f" % (A, omega(0.0)))
    Ts = [100.0, 200.0, 400.0]; I0s = [0.5, 1.0, 1.37, 1.5, 2.0]; res = {}
    for T in Ts:
        for I0 in I0s:
            m, spread, dI = hannay(I0, T); res[(T, I0)] = m
            print("T %6.0f I0 %.2f: dth_H %+.6f (rozrzut faz %.1e), max|I1/I0-1| %.2e" % (T, I0, m, spread, dI))
    H = np.array([res[(Ts[-1], I0)] for I0 in I0s]); Hm = H.mean()
    rich = 2*res[(400.0, 1.0)] - res[(200.0, 1.0)]
    print("dth_H (T 400, srednia po I0) %+.6f; max odchylka po I0 %.1e; Richardson 200/400 %+.6f" % (Hm, np.max(np.abs(H - Hm)), rich))
    g, e = berry()
    print("energie kwantowe (s = 0):", " ".join("%.6f" % x for x in e), "; (n + 1/2) omega:", " ".join("%.6f" % ((n+0.5)*omega(0.0)) for n in range(len(e))))
    for n, gn in enumerate(g):
        print("n %d: gamma_n %+.6f; gamma_n/(n+1/2) %+.6f; -(n+1/2) dth_H %+.6f; roznica %.1e" % (n, gn, gn/(n+0.5), -(n+0.5)*Hm, abs(gn + (n+0.5)*Hm)))
    G = quad(lambda s: A*np.cos(s)/(2*omega(s)), 0, 2*np.pi, epsabs=1e-14)[0]
    print("analitycznie (Gauss, Z = 1): gamma_n = (n+1/2) G, G = int dY/(2 omega) = %+.6f; Hannay = -G = %+.6f" % (G, -G))
    R1 = np.max(np.abs(H - Hm)) <= 1e-3 and np.max(np.abs(H + G)) <= 2e-3
    R2 = all(abs(abs(gn) - (n+0.5)*abs(Hm)) <= 1e-3 and abs(gn - (n+0.5)*G) <= 1e-4 for n, gn in enumerate(g))
    R3 = all(abs(gn + (n+0.5)*Hm) <= 1e-3 for n, gn in enumerate(g))
    R4 = max(abs(classical(I0, 0.3, 400.0)[1]/I0 - 1) for I0 in I0s) <= 1e-3
    R5 = abs(g[0]) > 1e-2
    for k, v in zip(["R1", "R2", "R3", "R4", "R5"], [R1, R2, R3, R4, R5]): print(k, "TAK" if v else "NIE")
main()
