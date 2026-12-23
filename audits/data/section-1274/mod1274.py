# Audit 1274: ring model of the J drift of local878 (CLOCK 3, MODE 0) on a stationary circular orbit of action J -- explains v(N0) of 1273.
# Field as in local878: each step writes w = |v| dt / (sqrt(2 pi) W) x Gaussian(W) x e^{i phi_w}, deposited after TAUEX = TAUF T0(N0), decaying
# e^{-GAM (t - t_dep)}; read f = Re[psi e^{-i phi(t)}]; force on the relative coordinate F = KAPPA grad f; dJ/dt = dL/dt = R e_theta . F.
# Circular orbit (non-relativistic, as MODE 0): R = J^2 / mu, omega = mu / J^3, |v| = 1 / J, phi = J omega t (S3: dphi/dt = sum p.v = mu v^2).
# Integral over the delay s = t - t_w >= TAUEX (continuous kernel, no grid, no 3W cutoff unless CUT = 1).
import os, sys, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
GAM, TAUF = 1e-3, 0.3
SYS = {'H': (1836.15267343 / 1837.15267343, 2.0), 'Ps': (0.5, 4.0)}   # mu, W (as 880 / 1273)
MEAS = {'H': [-2.455e-08, -1.759e-08, -8.961e-09, +1.667e-09, +1.493e-08], 'Ps': [-4.944e-08, -3.544e-08, -1.819e-08, +3.214e-09, +3.001e-08]}   # ana1273 (o-Ps / F0 rows)
NS = [1.40, 1.45, 1.50, 1.55, 1.60]
def v_model(J, sp, N0=None, tauf=TAUF, kmin=0, cut=True, gam=GAM, npp=4000):
    mu, W = SYS[sp]; N0 = J if N0 is None else N0; kap = -0.2 * gam * gam / mu
    R, om, vv = J * J / mu, mu / J ** 3, 1 / J; T = 2 * math.pi / om; tau = tauf * 2 * math.pi * N0 ** 3 / mu
    s0 = max(tau, kmin * T); s1 = s0 + 40 / gam; s = np.linspace(s0, s1, int((s1 - s0) / T * npp) + 1); ds = s[1] - s[0]
    a = -om * s                                                  # angle of the write point relative to the particle (at angle 0)
    y = np.stack([R * np.cos(a), R * np.sin(a)], 1); x = np.array([R, 0.0]); dvec = x - y; d2 = (dvec ** 2).sum(1)
    g = np.exp(-d2 / (2 * W * W)) * (d2 <= 9 * W * W if cut else 1.0)
    amp = vv / (math.sqrt(2 * math.pi) * W) * np.exp(-gam * (s - tau)) * g      # write weight x kernel x decay since deposit
    ph = np.exp(-1j * J * om * s)                                   # e^{i(phi_w - phi(t))}, phi_w - phi = -J omega s
    gy = (-(dvec[:, 1]) / (W * W)) * amp                           # d/dy of the Gaussian at the particle (e_theta = +y at angle 0)
    fy = (gy * ph).real.sum() * ds
    return R * kap * fy
def zero(vs, xs=NS):
    for i in range(len(xs) - 1):
        if vs[i] < 0 <= vs[i + 1] or vs[i] <= 0 < vs[i + 1]: return xs[i] - vs[i] * (xs[i + 1] - xs[i]) / (vs[i + 1] - vs[i])
    return float('nan')
if __name__ == '__main__':
    res = {}
    for sp in ('H', 'Ps'):
        vm = [v_model(J, sp) for J in NS]; res[sp] = vm; m = MEAS[sp]
        dev = [vm[i] / m[i] - 1 for i in range(5)]; Jm, Jb = zero(vm), zero(m)
        P(f"{sp}: model v " + ' '.join(f'{x:+.3e}' for x in vm) + "; bieg " + ' '.join(f'{x:+.3e}' for x in m))
        P(f"{sp}: wzgl. odchylka (bez 1,55) " + ' '.join(f'{dev[i]:+.3f}' for i in (0, 1, 2, 4)) + f"; przy 1,55 model {vm[3]:+.2e} wobec {m[3]:+.2e}; J_b model {Jm:.4f}, bieg {Jb:.4f} (roznica {Jm - Jb:+.4f})")
    ok_a = all(abs(res[sp][i] / MEAS[sp][i] - 1) <= 0.15 for sp in res for i in (0, 1, 2, 4)); ok_b = all(abs(zero(res[sp]) - zero(MEAS[sp])) <= 0.01 for sp in res)
    P(f"H1274m (GLOWNA: model = bieg do 15 % przy 1,40 / 1,45 / 1,50 / 1,60 i J_b do 0,01, H i Ps): {'TAK' if ok_a and ok_b else 'NIE'} (v {'T' if ok_a else 'N'}, J_b {'T' if ok_b else 'N'})")
    rp = [res['Ps'][i] / res['H'][i] for i in (0, 1, 2, 4)]; rb = [MEAS['Ps'][i] / MEAS['H'][i] for i in (0, 1, 2, 4)]
    P(f"H1274p (stosunek Ps / H): model " + ' '.join(f'{x:.4f}' for x in rp) + "; bieg " + ' '.join(f'{x:.4f}' for x in rb) + f" -> {'TAK' if all(abs(x - 2) <= 0.04 for x in rp) else 'NIE'} (model 2,00 +- 0,04)")
    # decomposition of the boundary shift (report): no deposit delay; only past orbits (k >= 1); infinite memory limit; N0 fixed at 1.5 (tau constant)
    P('RAPORT rozklad przesuniecia granicy (J_b przy zmienionym jednym skladniku):')
    for lab, kw in (('bazowy', {}), ('TAUF 0 (bez opoznienia zapisu)', dict(tauf=0.0)), ('tylko poprzednie obiegi (s >= T)', dict(kmin=1)),
                    ('tau stale (N0 = 1,5)', dict(N0=1.5)), ('bez obciecia 3W', dict(cut=False)), ('GAM / 4 (dluzsza pamiec; 1000 pkt / obieg)', dict(gam=GAM / 4, npp=1000))):
        for sp in ('H', 'Ps'):
            vm = [v_model(J, sp, **kw) for J in NS]; P(f"  {lab:34s} {sp:2s}: J_b {zero(vm):.4f}; v(1,40) {vm[0]:+.3e}, v(1,60) {vm[4]:+.3e}")
    P('kanaly: model bez spinu (faza spinu ~1e-5 w 1273 nie zmienia v do 1e-11): wodor F = 0 = F = 1, p-Ps = o-Ps')
    open(os.path.join(D, 'out', 'mod1274.txt'), 'w').write('\n'.join(OUT) + '\n')
