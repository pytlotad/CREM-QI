# Audit 1357: capture 0.95 -> 1 onto the Langer 1S torus (start e = sqrt(3)/2, L 0.475) in track 1116 (local1325): capture, R, final L and J_r, and the
# coherence of the chi field (mean cch, dpr per cycle in the last 20 % of cycles).  Ps o / p, hydrogen F = 0 / F = 1 (SPHI 1) as control.
# Rules E1-E3 (prereg1357.txt).  python3 -B ana1357.py -> out/ana1357.txt.  ENV: RUNS1357 (dir or .tar.xz), NOWRITE.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def members(src):
    if os.path.isdir(src):
        for n in sorted(os.listdir(src)):
            if n.endswith('.txt'): yield n, open(os.path.join(src, n)).read().splitlines()
    else:
        with tarfile.open(src) as tf:
            for m in tf.getmembers():
                if m.name.endswith('.txt'): yield os.path.basename(m.name), tf.extractfile(m).read().decode().splitlines()
RES = {}; src = os.environ.get('RUNS1357', os.path.join(DD, 'out', 'runs'))
for n, ls in members(src):
    m = re.match(r'E_(H_F0|H_F1|Ps_o|Ps_p)\.txt$', n)
    if not m: continue
    hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; u0 = -float(re.search(r' KAPPA (\S+)', [l for l in ls if l.startswith('# 871 ')][0]).group(1))
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
    t = c('t'); J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi); k0 = int(0.8 * len(a))
    cap = np.abs(J - 1) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
    R = u0 * (t[ic] - t[0]) / math.log(J[ic] / J[0]) if ic >= 0 else float('nan')
    s = dict(J0=J[0], Jend=float(np.mean(J[k0:])), ic=ic, R=R, tu=u0 * (t[ic] - t[0]) if ic >= 0 else float('nan'), L0=c('L')[0], L=float(np.mean(c('L')[k0:])), Jr=float(np.mean(c('Jr')[k0:])),
             cch=float(np.mean(c('cch')[k0:])), dpr=float(np.mean(c('dpr')[k0:])), nT=float(np.mean(c('nT')[k0:])), rmin=float(np.mean(c('rmin')[k0:])), rmax=float(np.mean(c('rmax')[k0:])),
             n=len(a), stop=any(l.startswith('# STOP') for l in ls))
    RES[m.group(1)] = s
    P(f'  {n:12s} U0 {u0:.0e} J0 {s["J0"]:.5f} L0 {s["L0"]:.5f} cykle {s["n"]} STOP {s["stop"]}; ' + (f'wychwyt w cyklu {ic}, t U0 {s["tu"]:.5f}, R {R:.4f}' if ic >= 0 else 'bez wychwytu')
      + f'; ostatnie 20 %: J {s["Jend"]:.5f} L {s["L"]:.5f} Jr(kolumna) {s["Jr"]:.5f} rmin {s["rmin"]:.4f} rmax {s["rmax"]:.4f} cch {s["cch"]:.4f} dpr/obieg {s["dpr"]:+.5f} nT {s["nT"]:.2f}')
full = all(k in RES and not RES[k]['stop'] for k in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p')); nr = '' if full else ' (NIEROZSTRZYGNIETA)'
e1 = full and all(RES[k]['ic'] >= 0 and RES[k]['cch'] >= 0.8 and abs(RES[k]['dpr']) <= 0.05 for k in ('Ps_o', 'Ps_p'))
e2 = full and all(RES[k]['cch'] < 0.8 for k in ('H_F0', 'H_F1'))
e3 = full and all(abs(RES[k]['L'] - 0.5) <= 0.02 for k in ('Ps_o', 'Ps_p'))
P(f'E1 (GLOWNA): {"TAK" if e1 else "NIE"}{nr} (Ps o i p: wychwyt, cch >= 0,8 i |dpr/obieg| <= 0,05 -- chi spojne na torusie Langera bez fazy spinora)')
P(f'E2: {"TAK" if e2 else "NIE"}{nr} (wodor F = 0 i F = 1 z SPHI na torusie Langera: cch < 0,8)')
P(f'E3: {"TAK" if e3 else "NIE"}{nr} (Ps o i p: |L - 1/2| <= 0,02 w ostatnich 20 % cykli)')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1357.txt'), 'w').write('\n'.join(OUT) + '\n')
