# Audyt 1300: stany m_l < l bez pola -- orbita nachylona (pojedyncza, ustalony wezel) a torus EBK (stozek, wezel dowolny) a QM |l, m>.
import numpy as np
from math import comb
from scipy.integrate import quad
from scipy.special import lpmv
from sympy.physics.quantum.cg import CG
from sympy import S
def Lam(l): return l + 0.5
def ylm2(l, m):          # |Y_lm|^2 (theta) z normalizacja numeryczna, waga sin(theta)
    f = lambda t: lpmv(abs(m), l, np.cos(t))**2*np.sin(t)
    N = quad(f, 0, np.pi, epsabs=1e-13, limit=200)[0]
    return lambda t: lpmv(abs(m), l, np.cos(t))**2*np.sin(t)/N
def qm_cos2(l, m):
    g = ylm2(l, m); return quad(lambda t: np.cos(t)**2*g(t), 0, np.pi, epsabs=1e-13, limit=200)[0]
def cone_weights(c, n=4096):
    # dipol sigma+ wzgledem osi wlasnej n^ (nachylenie cos i = c), srednia po azymucie wezla; skladowe sferyczne w osi z
    i = np.arccos(c); out = np.zeros(3)
    for a in np.linspace(0, 2*np.pi, n, endpoint=False):
        nz = np.array([np.sin(i)*np.cos(a), np.sin(i)*np.sin(a), np.cos(i)])
        e1 = np.cross([0, 0, 1.0], nz) if abs(c) < 1 else np.array([1.0, 0, 0])
        e1 /= np.linalg.norm(e1); e2 = np.cross(nz, e1); d = (e1 + 1j*e2)/np.sqrt(2)
        ap = -(d[0] - 1j*d[1])/np.sqrt(2); a0 = d[2]; am = (d[0] + 1j*d[1])/np.sqrt(2)   # a_q = e_q^* . d
        out += np.abs([ap, a0, am])**2
    return out/out.sum()
def qm_pi_weight(l, m):  # l -> l-1, udzial q = 0 (pi) w sumie po q
    w = [float(CG(S(l-1), S(m-q), S(1), S(q), S(l), S(m)).doit()**2) if abs(m-q) <= l-1 else 0.0 for q in (1, 0, -1)]
    return w[1]/sum(w)
def main():
    print("R1: <cos^2 theta> QM (calka |Y_lm|^2) wobec wzoru 1/2 (L^2 - m^2 - 3/4)/(L^2 - 1), L = l + 1/2; stozek 1/2 (1 - m^2/L^2)")
    r1 = 0.0; dcl = {}
    for l in range(1, 7):
        for m in range(0, l+1):
            L = Lam(l); q = qm_cos2(l, m); f = 0.5*(L*L - m*m - 0.75)/(L*L - 1); c = 0.5*(1 - m*m/(L*L))
            r1 = max(r1, abs(q - f)); dcl[(l, m)] = c - q
            print("  l %d m %d: QM %.10f wzor %.10f stozek %.6f (stozek - QM %+.6f)" % (l, m, q, f, c, c - q))
    mx = [max(abs(dcl[(l, m)]) for m in range(l+1)) for l in range(1, 7)]
    print("  max |QM - wzor| %.1e; max |stozek - QM| po l = 1..6:" % r1, " ".join("%.4f" % x for x in mx))
    R1 = r1 <= 1e-9 and all(mx[k+1] < mx[k] for k in range(5))
    print("R2: pojedyncza orbita (stan koherentny wzdluz n^, nachylenie i) -> p_m = C(2l, l+m) x^(l+m) (1-x)^(l-m), x = cos^2(i/2)")
    R2 = True
    for l in range(1, 5):
        row = []
        for m in range(0, l+1):
            xs = np.linspace(0, 1, 200001); p = comb(2*l, l+m)*xs**(l+m)*(1-xs)**(l-m); k = int(np.argmax(p))
            cbest = 2*xs[k] - 1; row.append("m %d: max p_m %.6f przy cos i %.4f (m/l %.4f, m/L %.4f)" % (m, p[k], cbest, m/l, m/Lam(l)))
            if m < l and not p[k] < 1 - 1e-9: R2 = False
            if m == l and abs(p[k] - 1) > 1e-9: R2 = False
        print("  l %d: " % l + "; ".join(row))
    print("R3: udzial |Y_lm|^2 w obszarze klasycznym torusa sin(theta) >= |m|/L")
    r3 = 1.0
    for l in range(1, 7):
        row = []
        for m in range(0, l+1):
            g = ylm2(l, m); tt = np.arcsin(min(1.0, m/Lam(l)))
            fr = quad(g, tt, np.pi - tt, epsabs=1e-13, limit=200)[0]; r3 = min(r3, fr); row.append("%.4f" % fr)
        print("  l %d (m = 0..l): %s" % (l, " ".join(row)))
    R3 = r3 >= 0.75; print("  min %.4f" % r3)
    print("R4: udzial pi (q = 0) w przejsciu l -> l-1: QM (CG) wobec stozka orbit sigma+ nachylonych o cos i = c")
    R4 = True; worst = []
    for l in range(1, 5):
        wl = 0.0
        for m in range(0, l+1):
            qp = qm_pi_weight(l, m)
            cs = {"m/L": m/Lam(l), "m/l": m/l, "m/sqrt(l(l+1))": m/np.sqrt(l*(l+1))}
            ws = {k: cone_weights(v)[1] for k, v in cs.items()}
            if abs(ws["m/L"] - qp) <= 1e-3: R4 = False
            wl = max(wl, abs(ws["m/L"] - qp))
            print("  l %d m %d: QM %.6f; stozek " % (l, m, qp) + ", ".join("%s %.6f" % (k, v) for k, v in ws.items()))
        worst.append(wl)
    print("  max |stozek(m/L) - QM| po l = 1..4:", " ".join("%.4f" % x for x in worst))
    R4 = R4 and all(worst[k+1] < worst[k] for k in range(3))
    print("R5: stan koherentny wzdluz n^ = |l, l> wzgledem n^: przejscie l -> l-1 tylko q = +1 (CG), orbita plaska sigma+ wzgledem n^")
    R5 = True
    for l in range(1, 7):
        w = [float(CG(S(l-1), S(l-q), S(1), S(q), S(l), S(l)).doit()**2) if abs(l-q) <= l-1 else 0.0 for q in (1, 0, -1)]
        cw = cone_weights(1.0)
        if not (abs(w[0] - 1) < 1e-12 and w[1] == 0 and w[2] == 0 and abs(cw[0] - 1) < 1e-12): R5 = False
    print("  CG q = +1 / 0 / -1 dla m = l: 1 / 0 / 0 (l = 1..6); orbita plaska (c = 1):", " ".join("%.3e" % x for x in cone_weights(1.0)))
    for k, v in zip(["R1", "R2", "R3", "R4", "R5"], [R1, R2, R3, R4, R5]): print(k, "TAK" if v else "NIE")
main()
