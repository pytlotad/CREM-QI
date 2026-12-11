# Audit 996: exact Tulczyjew hidden momentum in mode O (OX) vs 836 OS at u5e; Delta_Z from 994 ZX - 835 ZS.  Written before the runs;
# reader copied from ana994.py (ana867.py).  Usage: LC_ALL=C python3 ana996.py -> out/ana996.txt.
import os, math, tarfile
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, 'out', 'runs'); BB = os.path.join(D, 'out', 'base')
HEV, C = 4.135667696e-15, 299792458.0
pr = lambda *a: print(*a, flush=True)
units = lambda f: f'{f/1e6:+.4f} MHz = {f*HEV*1e6:+.5f} ueV' + (f' (|lambda| {C/abs(f)*100:.4g} cm)' if f else '')
def gauss(N):
    x, w = np.polynomial.legendre.leggauss(N); u = 0.75 + 0.25*x[::-1]; return 1/u, 0.25*w[::-1]
NODES = dict(zip([f'u5{c}' for c in 'abcde'], zip(*gauss(5))))
def read(path, tag='mechB0', half=False):
    rows = []; has_sum = False
    for ln in open(path):
        if ln.startswith(f'PAIR TORQUE799 {tag} sum'): has_sum = True
        if not ln.startswith(f'PAIR APSE808 {tag} '): continue
        w = ln.split(); tc = float(w[w.index('tc') + 1])
        r = [np.array([float(v) for v in w[w.index(f'r{q}') + 1:w.index(f'r{q}') + 4]]) for q in range(3)]
        rows.append((tc, r))
    if half: rows = rows[:len(rows)//2]
    r0 = rows[0][1]; Lh = np.cross(r0[0], r0[2]); Lh /= np.linalg.norm(Lh)
    e1 = r0[1]/np.linalg.norm(r0[1]); e1 -= Lh*np.dot(Lh, e1); e1 /= np.linalg.norm(e1); e2 = np.cross(Lh, e1)
    T = []; P = []; nbad = 0; prev = None
    for tc, r in rows:
        th = np.unwrap([math.atan2(np.dot(x, e2), np.dot(x, e1)) for x in r]); rho = [np.linalg.norm(x) for x in r]
        x = th - th[1]; Am = np.vstack([np.ones(3), x, x**2]).T; a0, b, cq = np.linalg.solve(Am, rho)
        xs = -b/(2*cq); hh = max(abs(x[0]), abs(x[2]))
        if not (cq < 0 and x[0] - 0.5*hh <= xs <= x[2] + 0.5*hh): nbad += 1
        phi = th[1] + xs
        if prev is not None: phi += 2*math.pi*round((prev - phi)/(2*math.pi))
        prev = phi; T.append(tc); P.append(phi)
    T = np.array(T); P = np.array(P)
    q = np.polyfit(T, P, 2); om0 = q[1]
    Tk = np.diff(T); tm = 0.5*(T[1:] + T[:-1]); slope = np.polyfit(tm, np.log(Tk), 1)[0]
    return dict(om0=om0, slope=slope, n=len(T), nbad=nbad, has_sum=has_sum)
nu_of = lambda Om: sum(w*L**2*Om[k] for k, (L, w) in NODES.items())/(2*math.pi)
import filecmp, shutil, re
import filecmp, shutil
os.makedirs(BB, exist_ok=True)
for sec in ('835', '836', '994'):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as t: t.extractall(os.path.join(BB, sec), filter='data')
P = {'OS': f'{BB}/836/runs/OS', 'ZS': f'{BB}/835/runs/ZS', 'ZX': f'{BB}/994/runs/ZX', 'OX': f'{R}/OX'}
ok = filecmp.cmp(f'{R}/K/K_O.err', f'{P["OS"]}/D_F1_ops_u5e_s2048.err', shallow=False)
nX = sum(1 for f in os.listdir(f'{R}/OX') if any(l.startswith('PAIR ORETEXACT996 on') for l in open(f'{R}/OX/{f}')))
nK = sum(1 for l in open(f'{R}/K/K_O.err') if l.startswith('PAIR ORETEXACT996'))
pr(f'H996b (K_O = 836 OS bajt w bajt; ORETEXACT996 w {nX}/4 OX, w K {nK}): {"TAK" if ok and nX == 4 and nK == 0 else "NIE"}')
for f in sorted(os.listdir(f'{R}/OX')):
    for l in open(f'{R}/OX/{f}'):
        if l.startswith('PAIR ORETEXACT996'): pr(f'  {f}: {l.strip()}')
w = dict(NODES)['u5e']; L, wt = NODES['u5e']
CH = (('o-Ps (PHEN=2)', 'D_F1_ops'), ('p-Ps (PHEN=1)', 'D_F0_pps'), ('wodor F = 0 (PHEN=1)', 'D_F0_H'), ('wodor F = 1 (PHEN=2)', 'D_F1_H'))
okO = okR = True
for lab, stem in CH:
    om = {k: read(f'{p}/{stem}_u5e_s2048.err')['om0']/(2*math.pi) for k, p in P.items()}
    dO, dZ = om['OX'] - om['OS'], om['ZX'] - om['ZS']; R0, R1 = om['OS'] - om['ZS'], om['OX'] - om['ZX']
    if stem == 'D_F0_pps': okO &= abs(dO - dZ) <= 50
    else: okO &= abs(dO - dZ) <= 0.02*abs(dZ)
    okR &= abs(R1 - R0) <= 50
    pr(f'{lab} (u5e, Hz bez wagi):  Delta_O {dO:+.1f}  Delta_Z {dZ:+.1f}  Delta_O / Delta_Z {dO/dZ:.4f};  R: OS - ZS {R0:+.1f} -> OX - ZX {R1:+.1f} (zmiana {R1 - R0:+.1f})')
    pr(f'    wklad wezla do nu (waga L^2 w): Delta_O {wt*L**2*dO/1e6:+.5f} MHz, R_old {wt*L**2*R0/1e6:+.5f}, R_new {wt*L**2*R1/1e6:+.5f} MHz')
pr(f'H996o (GLOWNA: Delta_O = Delta_Z do 2 %, p-Ps do 50 Hz): {"TAK" if okO else "NIE"}')
pr(f'H996r (|zmiana R| <= 50 Hz): {"TAK" if okR else "NIE"}')
shutil.rmtree(BB)
