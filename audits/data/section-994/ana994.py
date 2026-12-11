# Audit 994: exact Tulczyjew hidden momentum switch (ZX) vs 835 ZS in the conservative sum of p814.  Written before the runs; header
# (reader, nu_of) copied from ana867.py.  Usage: LC_ALL=C python3 ana994.py -> out/ana994.txt.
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
SIG = 0.015e6
os.makedirs(BB, exist_ok=True)
with tarfile.open(os.path.join(D, '..', 'section-835', 'runs', 'runs835.tar.xz')) as t: t.extractall(os.path.join(BB, '835'), filter='data')
ZSP = f'{BB}/835/runs/ZS'
ok = filecmp.cmp(f'{R}/K/K_Z.err', f'{ZSP}/D_F0_H_u5e_s2048.err', shallow=False)
nX = sum(1 for f in os.listdir(f'{R}/ZX') if any(l.startswith('PAIR TULEXACT994 on') for l in open(f'{R}/ZX/{f}')))
nK = sum(1 for l in open(f'{R}/K/K_Z.err') if l.startswith('PAIR TULEXACT994'))
pr(f'H994b (K_Z = 835 ZS bajt w bajt; TULEXACT994 w {nX}/20 ZX, w K {nK}): {"TAK" if ok and nX == 20 and nK == 0 else "NIE"}')
ZT_D = (0.8094e6, -0.8326e6); STAT = (-0.8209e6, +0.8209e6)   # 840 / 993 (sonda statyczna)
CH = (('o-Ps (PHEN=2)', 'D_F1_ops'), ('p-Ps (PHEN=1)', 'D_F0_pps'), ('wodor F = 0 (PHEN=1)', 'D_F0_H'), ('wodor F = 1 (PHEN=2)', 'D_F1_H'))
okC = okD = True; dX = {}
for lab, stem in CH:
    om = {k: {n: read(f'{p}/{stem}_{n}_s2048.err')['om0'] for n in NODES} for k, p in (('ZS', ZSP), ('ZX', f'{R}/ZX'))}
    nu = {k: nu_of(v) for k, v in om.items()}; dX[stem] = nu['ZX'] - nu['ZS']
    pr(f'{lab}:  Delta_X (ZX - ZS) {units(dX[stem])}')
    for n in NODES: pr(f'    {n}: {(om["ZX"][n]-om["ZS"][n])/(2*math.pi):+.1f} Hz (bez wagi)')
    if stem in ('D_F0_H', 'D_F1_H'):
        i = 0 if stem == 'D_F0_H' else 1
        okC &= abs(dX[stem] - STAT[i]) <= 0.03*abs(STAT[i])
        dev = ZT_D[i] + dX[stem]; okD &= abs(dev) <= SIG
        pr(f'  Delta_X / statyczne {dX[stem]/STAT[i]:.4f};  odchylka od Diraca (ZT - D) + Delta_X = {units(dev)} = {dev/SIG:+.2f} sigma_2P (bylo {ZT_D[i]/SIG:+.1f})')
pr(f'H994c (GLOWNA: Delta_X = statyczne do 3 %): {"TAK" if okC else "NIE"}')
pr(f'H994d (|odchylka od Diraca| <= 0,015 MHz w F = 0 i F = 1): {"TAK" if okD else "NIE"}')
pr(f'H994p (|Delta_X p-Ps| < |Delta_X o-Ps|): {"TAK" if abs(dX["D_F0_pps"]) < abs(dX["D_F1_ops"]) else "NIE"}')
shutil.rmtree(BB)
