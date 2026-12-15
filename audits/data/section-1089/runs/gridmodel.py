# Audit 1089 (offline model, no CREM runs).
# Audit 1089: faithful offline model of the psi lock point on a circular orbit, field as in local1065 (writes every step H at r(t_w) with weight
# |v| H / (sqrt(2 pi) W), Gaussian kernel on the DX grid cut at d^2 <= 9 W^2, arrival after TAUEX = TAUF T0(N0), decay GAM; Catmull-Rom gradient).
# Steady state on an exactly periodic orbit: field = (1 / (1 - q)) * sum over one period of writes, q = exp(-GAM T - 2 pi i J).
# Returns the cycle-mean tangential force (torque / a) as a function of J; lock = zero.
import math, numpy as np
def cr(t):
    t2, t3 = t * t, t * t * t
    w = np.array([(-t3 + 2 * t2 - t) / 2, (3 * t3 - 5 * t2 + 2) / 2, (-3 * t3 + 4 * t2 + t) / 2, (t3 - t2) / 2])
    d = np.array([(-3 * t2 + 4 * t - 1) / 2, (9 * t2 - 10 * t) / 2, (-9 * t2 + 8 * t + 1) / 2, (3 * t2 - 2 * t) / 2]); return w, d
class Ring:
    def __init__(s, n, mu, W, DX, GAM, H=0.005, TAUF=0.3, N0=None, NP=256, TAUEX=None, BOX=None):
        N0 = N0 or n; s.n, s.mu, s.W, s.DX, s.GAM, s.H = n, mu, W, DX, GAM, H
        A0 = N0 * N0 / mu; s.T0 = 2 * math.pi * N0 ** 3 / mu; s.TAUEX = TAUEX or TAUF * s.T0; s.BOX = BOX or math.ceil(A0 + max(3.0, 3 * W + 1)); s.NP = NP
    def torque(s, J):
        a = J * J / s.mu; om = s.mu / J ** 3; T = 2 * math.pi / om; v = a * om; W, DX, BOX, H = s.W, s.DX, s.BOX, s.H
        q = math.exp(-s.GAM * T) * complex(math.cos(-2 * math.pi * J), math.sin(-2 * math.pi * J))
        ages = s.TAUEX + H * np.arange(int(math.ceil(T / H)))            # ages s = t - t_w of the writes of the last period (arrived)
        tot = 0.0; th0 = np.linspace(0, math.pi / 2, s.NP, endpoint=False) + 0.123456 * (math.pi / 2) / s.NP   # 4-fold grid symmetry
        for thp in th0:
            # time-step phase of the writes relative to the particle: writes at t_w = t - age; positions at angle thp - om age
            ang = thp - om * ages; wx, wy = a * np.cos(ang), a * np.sin(ang)
            amp = (v * H / (math.sqrt(2 * math.pi) * W)) * np.exp(-s.GAM * (ages - s.TAUEX)) * np.exp(-1j * J * om * ages) / (1 - q)
            px, py = a * math.cos(thp), a * math.sin(thp); gx, gy = (px + BOX) / DX, (py + BOX) / DX; ix, iy = math.floor(gx), math.floor(gy)
            wxs, dxs = cr(gx - ix); wys, dys = cr(gy - iy); fx = fy = 0j
            near = (wx - px) ** 2 + (wy - py) ** 2 <= (3 * W + 3 * DX) ** 2; WX, WY, AM = wx[near], wy[near], amp[near]
            for aa in range(4):
                cx = -BOX + (ix - 1 + aa) * DX
                for bb in range(4):
                    cy = -BOX + (iy - 1 + bb) * DX; d2 = (cx - WX) ** 2 + (cy - WY) ** 2; m = d2 <= 9 * W * W
                    z = np.sum(AM[m] * np.exp(-d2[m] / (2 * W * W)))
                    fx += dxs[aa] * wys[bb] * z; fy += wxs[aa] * dys[bb] * z
            gxr, gyr = fx.real / DX, fy.real / DX                       # gradient of Re[psi e^{-i phi(t)}] (phi(t) factored out)
            tot += -math.sin(thp) * gxr + math.cos(thp) * gyr            # tangential component
        return tot / s.NP
    def lock(s, d0=-1e-4, d1=1e-4):
        f0, f1 = s.torque(s.n + d0), s.torque(s.n + d1)
        for _ in range(6):
            d2 = d1 - f1 * (d1 - d0) / (f1 - f0); d0, f0 = d1, f1; d1 = d2; f1 = s.torque(s.n + d1)
            if abs(d1 - d0) < 1e-9: break
        return d1
class Orbit:
    """Kepler ellipse (any e), same field model; returns the time-mean power of the psi force (F . v) per unit KAPPA."""
    def __init__(s, n, L, mu, W, DX, GAM, H=0.005, TAUF=0.3, N0=None, E0=0.0, NP=600, ROT=(0.0, 0.37, 0.91, 1.43), TAUEX=None, BOX=None):
        N0 = N0 or n; s.n, s.L, s.mu, s.W, s.DX, s.GAM, s.H, s.NP, s.ROT = n, L, mu, W, DX, GAM, H, NP, ROT
        A0 = N0 * N0 / mu; T0 = 2 * math.pi * N0 ** 3 / mu; s.TAUEX = TAUEX or TAUF * T0; s.BOX = BOX or math.ceil(A0 * (1 + E0) + max(3.0, 3 * W + 1))
    @staticmethod
    def kep(M, e):
        E = M + e * np.sin(M) if e < 0.8 else M + e * np.sign(np.sin(M))
        for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        return E
    def power(s, J):
        a = J * J / s.mu; om = s.mu / J ** 3; T = 2 * math.pi / om; e = math.sqrt(max(0.0, 1 - (s.L / J) ** 2)) if s.L < J else 0.0; b = a * math.sqrt(1 - e * e)
        NT = int(round(T / s.H)); Hp = T / NT; W, DX, BOX = s.W, s.DX, s.BOX
        q = math.exp(-s.GAM * T) * complex(math.cos(-2 * math.pi * J), math.sin(-2 * math.pi * J))
        def st(t):
            M = om * t; E = s.kep(np.mod(M, 2 * math.pi), e); Ed = om / (1 - e * np.cos(E))
            return a * (np.cos(E) - e), b * np.sin(E), -a * np.sin(E) * Ed, b * np.cos(E) * Ed, np.sin(E)
        j = np.arange(NT); ages = s.TAUEX + Hp * j
        Wx, Wy, Wvx, Wvy, SE = st(Hp * j - s.TAUEX)                          # write lattice: t_m = m Hp - TAUEX (periodic)
        Px, Py, Pvx, Pvy, SP = st(Hp * j)                                    # particle lattice: t_p = m Hp
        VW = np.hypot(Wvx, Wvy); tot = 0.0; cnt = 0; stride = max(1, NT // s.NP)
        for rot in s.ROT:
            cr_, sr_ = math.cos(rot), math.sin(rot)
            WXa, WYa = cr_ * Wx - sr_ * Wy, sr_ * Wx + cr_ * Wy
            for mp in range(stride // 2, NT, stride):
                X, Y = cr_ * Px[mp] - sr_ * Py[mp], sr_ * Px[mp] + cr_ * Py[mp]; VX, VY = cr_ * Pvx[mp] - sr_ * Pvy[mp], sr_ * Pvx[mp] + cr_ * Pvy[mp]
                idx = (mp - j) % NT                                          # write of age TAUEX + j Hp sits at lattice index mp - j
                WX, WY = WXa[idx], WYa[idx]
                near = (WX - X) ** 2 + (WY - Y) ** 2 <= (3 * W + 3 * DX) ** 2
                if not near.any(): cnt += 1; continue
                ii = idx[near]; ag = ages[near]
                dph = J * (om * ag + 2 * e * (SP[mp] - SE[ii]))             # phi(t_p) - phi(t_w), phi = J (M + 2 e sin E)
                AM = (VW[ii] * s.H / (math.sqrt(2 * math.pi) * W)) * np.exp(-s.GAM * (ag - s.TAUEX)) * np.exp(-1j * dph) / (1 - q)
                WXn, WYn = WX[near], WY[near]
                gx, gy = (X + BOX) / DX, (Y + BOX) / DX; ix, iy = math.floor(gx), math.floor(gy)
                wxs, dxs = cr(gx - ix); wys, dys = cr(gy - iy); fx = fy = 0j
                for aa in range(4):
                    cx = -BOX + (ix - 1 + aa) * DX
                    for bb in range(4):
                        cy = -BOX + (iy - 1 + bb) * DX; d2 = (cx - WXn) ** 2 + (cy - WYn) ** 2; m = d2 <= 9 * W * W
                        z = np.sum(AM[m] * np.exp(-d2[m] / (2 * W * W)))
                        fx += dxs[aa] * wys[bb] * z; fy += wxs[aa] * dys[bb] * z
                tot += (fx.real / DX) * VX + (fy.real / DX) * VY; cnt += 1
        return tot / cnt
    def lock(s, d0=-1e-4, d1=1e-4):
        f0, f1 = s.power(s.n + d0), s.power(s.n + d1)
        for _ in range(6):
            d2 = d1 - f1 * (d1 - d0) / (f1 - f0); d0, f0 = d1, f1; d1 = d2; f1 = s.power(s.n + d1)
            if abs(d1 - d0) < 1e-9: break
        return d1
