# Audit 1376: random initial phase / initial mean anomaly in local1376 (= local1365 + PHI0, MA0; defaults identical).  Settings = the four E lines of
# ../section-1357/runs/jobs1357.py (start N0 0.95, E0 sqrt(3)/2, empty field; Ps o / p at U0 4e-6 Ha, H F = 0 / 1 with SPHI 1, AEPSI 2 at 1e-6 Ha),
# TEND shortened: Ps 20000 (capture near t 1.3e4), H 75000 (capture near t 5.4e4-5.9e4).  Per channel: B = baseline (PHI0 0, MA0 0),
# P1-P3 = PHI0 from the seed at MA0 0 (U(1) covariance), M01.. = MA0 from the seed at PHI0 0 (Ps 16, H 8).  Seed numpy default_rng(1376).
import sys, subprocess, os, math, numpy as np
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1357', 'runs', 'jobs1357.py')], capture_output=True, text=True, check=True).stdout
rng = np.random.default_rng(1376); PHI = rng.uniform(0, 2 * math.pi, 3); MAP = rng.uniform(0, 2 * math.pi, 16); MAH = rng.uniform(0, 2 * math.pi, 8)
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1); ch = name[2:]; H = ch.startswith('H_')
    te = 75000 if H else 20000; old = 'TEND=150000' if H else 'TEND=60000'; assert line.count(old) == 1; line = line.replace(old, f'TEND={te}')
    J.append((te, f'{ch}_B ' + line))
    for i, p in enumerate(PHI): J.append((te, f'{ch}_P{i + 1} ' + line + f' PHI0={p:.17g}'))
    for i, m in enumerate(MAH if H else MAP): J.append((te, f'{ch}_M{i + 1:02d} ' + line + f' MA0={m:.17g}'))
assert len(J) == 2 * (4 + 16) + 2 * (4 + 8)
for _, l in sorted(J, key=lambda x: -x[0]): print(l)
