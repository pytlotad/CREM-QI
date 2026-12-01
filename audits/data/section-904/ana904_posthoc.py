# 904 POST HOC (po wynikach): rozklad |J(t) - J(0)| na zmiane |J| (dlugosci) i kierunku J; porownanie z kanalem bez spinu (moment sily psi).
import glob, os, numpy as np
for p in sorted(glob.glob('out/runs/*.txt')):
    nm = os.path.basename(p)[:-4]
    if nm[0] not in 'SFTZ': continue
    cols = [l.split()[1:] for l in open(p) if l.startswith('# k t')][0]; a = np.loadtxt(p); c = {k: a[:, i] for i, k in enumerate(cols)}
    J = c['Ln'][:, None] * np.c_[c['nx'], c['ny'], c['nz']] + np.c_[c['S1x'], c['S1y'], c['S1z']] + np.c_[c['S2x'], c['S2y'], c['S2z']]
    m = np.linalg.norm(J, axis=1); u = J / m[:, None]; dm = np.max(np.abs(m - m[0])) / m[0]; da = np.max(np.arccos(np.clip(u @ u[0], -1, 1)))
    print(f"{nm:18s} max |d|J|| / |J| {dm:.2e}  max kat J {da:.2e} rad  L_n {c['Ln'][0]:.6f} -> {c['Ln'][-1]:.6f} (min {c['Ln'].min():.6f}, max {c['Ln'].max():.6f})")
