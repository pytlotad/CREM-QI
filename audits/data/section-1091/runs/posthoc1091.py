# Audit 1091 POST HOC: (a) geometric origin of the period: extreme y (grid-line tangency) of the rotating ellipse; (b) is the wave in the chi phase or in
# the chi torque at fixed phase; (c) angle scan of the 1090 kinematic model.  env SCR; program $SCR/kin (kin1090.cpp).
import os, sys, subprocess, numpy as np
S = os.environ['SCR']; sys.argv = ['x']; A = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
def load(sec, r):
    T = open(f'{S}/a{sec}/runs/{r}.txt').read().splitlines(); c = [l for l in T if l.startswith('# k t ')][0][2:].split(); d = np.array([l.split() for l in T if l and l[0] != '#'], float); return {k: d[:, i] for i, k in enumerate(c)}
mu = 1836.15267343 / 1837.15267343; a = 9 / mu
def ext(om, e):   # extreme coordinates of the ellipse (focus at origin, pericentre at angle om): y max, y min, x max, x min
    b = a * np.sqrt(1 - e * e); cx, cy = -a * e * np.cos(om), -a * e * np.sin(om); hy = np.sqrt((a * np.sin(om)) ** 2 + (b * np.cos(om)) ** 2); hx = np.sqrt((a * np.cos(om)) ** 2 + (b * np.sin(om)) ** 2); return cy + hy, cy - hy, cx + hx, cx - hx
def fitgeo(u, x, e, DX, hm=1):
    M = [np.ones_like(u), u, u * u]
    for q in ext(u, e)[:2]: M += [np.cos(2 * np.pi * hm * q / DX), np.sin(2 * np.pi * hm * q / DX)]
    M = np.stack(M, 1); return 1 - np.var(x - M @ np.linalg.lstsq(M, x, rcond=None)[0]) / np.var(x - np.polyval(np.polyfit(u, x, 2), u))
for sec, tag, DX in ((1073, '', .4), (1075, '_dx02', .2)):
    for k in ('k05', 'k10', 'k20'):
        c = load(sec, f'Z_P_Q_H_Z_n3_L3_q10_{k}{tag}'); om = np.cumsum(c['dtheta-2pi']); s = slice(600, None); u = om[s]; L = c['L'][s]; e = np.sqrt(1 - .25)
        det = lambda y: y - np.polyval(np.polyfit(u, y, 2), u); p = c['dtheta-2pi'][s] / 2 / np.pi; w = np.convolve
        sm = lambda y: np.convolve(y, np.ones(21) / 21, 'same')[20:-20]; l = sm(det(L)); out = []
        for nm, y in (('dpr', c['dpr'][s]), ('Jr', c['Jr'][s]), ('J-L-Jr', (c['J_tot'] - c['L'] - c['Jr'])[s]), ('Nch', c['Nch'][s]), ('thch', c['thch'][s]), ('Cb', c['Cb'][s])): v = sm(det(y)); out.append(f"{nm} std {v.std():.1e} r {np.corrcoef(l, v)[0, 1]:+.2f}")
        ctrl = [fitgeo(u, L, e, DX * f) for f in (.7, .85, 1.18, 1.4)]
        print(f"{sec} {k}: styczna y_max/y_min do linii siatki R2 {fitgeo(u, L, e, DX):.3f} (kontrola DX x 0,7/0,85/1,18/1,4: " + '/'.join(f'{z:.2f}' for z in ctrl) + f") | L std {l.std():.1e} | " + ' | '.join(out))
for DX in (.4, .2):
    for L in (1.5,):
        R = []
        for om in np.arange(0, .05, .01):
            R.append([float(x) for x in subprocess.run([S + '/kin'] + [repr(float(x)) for x in (3 - 3.06e-4, L, 1.18e-5, mu, 137., 0., .50116, 2., DX, 1e-3, 50.9215, 24., .005, om + .1)] + ['60'], capture_output=True, text=True, check=True).stdout.split()[:5]])
        R = np.array(R); print(f'kin DX {DX}: N_chi', np.round(R[:, 3], 5), 'N_psi', np.round(R[:, 1], 5), 'p-p', np.ptp(R, axis=0)); sys.stdout.flush()
