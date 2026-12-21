# Audit 1220: phase mismatch between a gauge-phase source and a whole-orbit mode per radial period, delta(J_r, L), 2D -1/r + beta/r^2 (743-748):
# delta = 2 pi J_r + (L - m) Dphi + (E_n - E) T_r, E = -1/(2 (J_r + Lam)^2), Lam = sqrt(L^2 + 2 beta), T_r = 2 pi (J_r + Lam)^3, Dphi = 2 pi L / Lam;
# mode (n_r, m): E_n = -1/(2 (n_r + 1/2 + nu)^2), nu = sqrt(m^2 + 2 beta) (EBK exact).  Rule H1220d (prereg1220.txt).
import os, mpmath as mp
mp.mp.dps = 30; D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t)
beta = mp.mpf('0.2'); h = mp.mpf('1e-8')
def delta(Jr, L, nr, m):
    Lam = mp.sqrt(L ** 2 + 2 * beta); E = -1 / (2 * (Jr + Lam) ** 2); Tr = 2 * mp.pi * (Jr + Lam) ** 3; nu = mp.sqrt(m ** 2 + 2 * beta); En = -1 / (2 * (nr + mp.mpf(1) / 2 + nu) ** 2)
    return 2 * mp.pi * Jr + (L - m) * 2 * mp.pi * L / Lam + (En - E) * Tr
ok = True
for nr, m in ((0, 1), (0, 2), (1, 1)):
    J0, L0 = nr + mp.mpf(1) / 2, mp.mpf(m); d0 = delta(J0, L0, nr, m)
    dJ = (delta(J0 + h, L0, nr, m) - delta(J0 - h, L0, nr, m)) / (2 * h); dL = (delta(J0, L0 + h, nr, m) - delta(J0, L0 - h, nr, m)) / (2 * h)
    d2 = (delta(J0 + h, L0, nr, m) - 2 * d0 + delta(J0 - h, L0, nr, m)) / h ** 2; wrap = mp.fmod(d0, 2 * mp.pi)
    ok &= abs(dJ) <= 1e-12 and abs(dL) <= 1e-12 and abs(wrap - mp.pi) <= 1e-12
    sc = [(J, mp.fmod(delta(J, L0, nr, m) + mp.pi, 2 * mp.pi) - mp.pi) for J in [J0 - mp.mpf(.5) + mp.mpf(k) / 1000 for k in range(1, 1000)] if J > 0]
    Jm, wm = min(sc, key=lambda x: abs(x[1])); wmax = max(abs(abs(w) - mp.pi) for J, w in sc if abs(J - J0) <= mp.mpf('0.05'))
    P(f'  mod (n_r {nr}, m {m}): EBK J_r {mp.nstr(J0, 3)}, L {m}: delta {mp.nstr(d0, 15)} (mod 2 pi {mp.nstr(wrap, 15)}), d/dJ_r {mp.nstr(dJ, 3)}, d/dL {mp.nstr(dL, 3)}, d2/dJ_r2 {mp.nstr(d2, 6)}; skan J_r w (EBK - 1/2, EBK + 1/2), L = m: najblizej delta = 0 mod 2 pi przy J_r {mp.nstr(Jm, 4)} (dJ {mp.nstr(Jm - J0, 3)}, |delta| {mp.nstr(abs(wm), 3)} rad); w |dJ| <= 0,05 delta odbiega od pi najwyzej o {mp.nstr(wmax, 3)} rad')
P(f"H1220d: {'TAK' if ok else 'NIE'} (pochodne <= 1e-12, delta = pi mod 2 pi w EBK)")
P('kanaly: ruch wzgledny bez spinu -- wodor F = 0 / F = 1 i p-Ps / o-Ps jednakowo z konstrukcji')
open(os.path.join(D, 'out', 'ana1220.txt'), 'w').write('\n'.join(OUT) + '\n')
