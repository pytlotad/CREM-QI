# Audit 918: start calibration (PSTART 1) for free orbits at J_tot = n (pre-registered in prereg918.txt, construction A).  Short runs TEND 3000 (H Z, P pPs);
# N0' from ../section-917/runs/calib917.txt, then secant on J_tot(N0') (mean of the last 20 % of cycles) to |J_tot - n| <= 1e-6, max 4 iterations; E0' = sqrt(1 - L^2 / N0'^2).
# Writes runs/calib918.txt (one line per state: sp n l2 N0' E0' J_last iterations).  Usage: calib918.py <binary>
import os, sys, math, subprocess, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); B = sys.argv[1]
N917 = {(l.split()[0], int(l.split()[1])): float(l.split()[3]) for l in open(os.path.join(D, '..', '..', 'section-917', 'runs', 'calib917.txt')) if l.strip()}   # 918: start from the 917 N0'
def run(sp, n, l2, N0):
    e = math.sqrt(1 - (l2 / 2) ** 2 / N0 ** 2); w = 2.0 if sp == 'H' else 4.0
    kv = dict(MODE='1', EFIX='1', CANON='1', DIAG='1', XRET='1', LL='1', SRET='1', SAVG='1', CLOCK='3', OMEGA='0', C='137', N0=f"{N0:.12f}", E0=f"{e:.12f}",
              W=f"{w}", DX=f"{w / 5:.4f}", TEND='3000', RR='0', GBAL='0', RCUT=f"{0.05 if sp == 'H' else 0.1}", MS1='0' if sp == 'H' else '-0.5',
              MS2='0' if sp == 'H' else '0.5', KAPPA='0', RCLK='1', MAS='1', CHIP='1', KAPR=f"{0 * -2e-7:.9e}", EEV='1', PSTART='1')
    if sp == 'P': kv.update(M1='1', G1='2.00231930436')
    out = subprocess.run([B], env=dict(os.environ, LC_ALL='C', **kv), capture_output=True, text=True, check=True).stdout.splitlines()
    cols = [l for l in out if l.startswith('# k t')][0].split()[1:]; rows = np.array([[float(x) for x in l.split()] for l in out if l.strip() and not l.startswith('#')])
    J = rows[:, cols.index('J_tot')]; return J[int(0.8 * len(J)):].mean(), e
res = []
for sp, n, l2 in (('H', 1, 1), ('H', 2, 1), ('P', 1, 1), ('P', 2, 1)):
    x0 = N917[(sp, n)]; f0 = run(sp, n, l2, x0)[0] - n; print(f"{sp} n{n}: N0 {x0:.12f} J-n {f0:+.3e}", flush=True); x1 = x0 - f0; it = 1
    while True:
        f1, e1 = run(sp, n, l2, x1); f1 -= n; it += 1; print(f"{sp} n{n}: N0 {x1:.12f} J-n {f1:+.3e}", flush=True)
        if abs(f1) <= 1e-6 or it >= 4: break
        x0, f0, x1 = x1, f1, x1 - f1 * (x1 - x0) / (f1 - f0)
    res.append(f"{sp} {n} {l2} {x1:.12f} {e1:.12f} {f1 + n:.9f} {it}")
open(os.path.join(D, 'calib918.txt'), 'w').write('\n'.join(res) + '\n'); print('\n'.join(res))
