# Audit 993: form ZTX (exact TD hidden momentum) vs the classical limit of the Dirac FW Hamiltonian.  Written before the runs.
import os, math, glob
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, 'out', 'runs')
HEV, C = 4.135667696e-15, 299792458.0
pr = lambda *a: print(*a, flush=True)
units = lambda f: f'{f/1e6:+.4f} MHz = {f*HEV*1e6:+.6f} ueV'
def gauss(N):
    x, w = np.polynomial.legendre.leggauss(N); u = 0.75 + 0.25*x[::-1]; return 1/u, 0.25*w[::-1]
NODES = dict(zip([f'u5{c}' for c in 'abcde'], zip(*gauss(5))))
nu_of = lambda Om: sum(w*L**2*Om[k] for k, (L, w) in NODES.items())/(2*math.pi)
FORMS = ['Z', 'ZT', 'Z0', 'ZT0', 'ZTX0', 'ZTX1', 'ZTX2', 'ZTX4', 'ZTX']
def rd(sk, nd, var):
    o = {}
    for ln in open(f'{R}/{sk}_{nd}_{var}.txt'):
        w = ln.split()
        if ln.startswith('OMX'): o[w[1]] = -float(w[3])
    return o
def nus(var):
    return {(sk, x): nu_of({nd: rd(sk, nd, var)[x] for nd in NODES}) for sk in ('H0', 'H1') for x in FORMS}
okC = all(float(l.split()[-1]) <= 1e-12 for f in glob.glob(f'{R}/*_CL.txt') for l in open(f) if l.startswith('CHECK'))
pr(f"kontrola sumy sondy = allExternalForces (L i T, <= 1e-12): {'TAK' if okC else 'NIE'}")
B, N2, H2, XI, HF = nus('base'), nus('N2'), nus('h2'), nus('XI'), nus('HALF')
ev = lambda n, x: (n['H0', x] + n['H1', x])/2; od = lambda n, x: (n['H1', x] - n['H0', x])/2
pr('nu_X - nu_D (Dirac FW, 1/(gamma+1)) [MHz], wodor czastka probna; F = 0 (PHEN=1), F = 1 (PHEN=2):')
for x in FORMS:
    pr(f'  {x:5s} F = 0 {units(B["H0", x])}   F = 1 {units(B["H1", x])}   parzysta {ev(B, x)/1e6:+.4f}  nieparzysta {od(B, x)/1e6:+.4f}')
pr('odniesienie z 1/2 zamiast 1/(gamma+1) (P840_HALF):')
for x in FORMS:
    pr(f'  {x:5s} F = 0 {HF["H0", x]/1e6:+.4f}  F = 1 {HF["H1", x]/1e6:+.4f}  parzysta {ev(HF, x)/1e6:+.4f}  nieparzysta {od(HF, x)/1e6:+.4f}')
ZT0_840 = {'H0': 0.3513e6, 'H1': -0.3745e6}
k = all(abs(B[sk, 'ZTX0'] - ZT0_840[sk]) <= 0.0005e6 and abs(B[sk, 'ZTX0'] - B[sk, 'ZT0']) <= 0.0005e6 for sk in ZT0_840)
pr(f"H993k (ZTX0 = ZT0 840 do 0,0005 MHz): {'TAK' if k else 'NIE'}  (ZTX0 {B['H0','ZTX0']/1e6:+.4f} / {B['H1','ZTX0']/1e6:+.4f}, 840 +0,3513 / -0,3745)")
m = abs(od(B, 'ZTX')) <= 0.015e6
pr(f"H993m (GLOWNA: |nieparzysta ZTX| <= 0,015 MHz): {'TAK' if m else 'NIE'}  (nieparzysta {od(B, 'ZTX')/1e6:+.4f} MHz = {od(B, 'ZTX')/0.015e6:+.1f} sigma_2P)")
p = abs(ev(B, 'ZTX') - ev(B, 'ZT0')) <= 0.002e6
pr(f"H993p (parzysta ZTX - ZT0 <= 0,002 MHz): {'TAK' if p else 'NIE'}  ({ev(B, 'ZTX')/1e6:+.4f} wobec {ev(B, 'ZT0')/1e6:+.4f})")
xx = all(abs(XI[sk, 'ZTX'] - B[sk, 'ZTX']) <= 0.002e6 for sk in ('H0', 'H1'))
pr(f"H993x (mapa scisla, <= 0,002 MHz): {'TAK' if xx else 'NIE'}  (" + ', '.join(f"{sk} {(XI[sk,'ZTX']-B[sk,'ZTX'])/1e6:+.5f}" for sk in ('H0','H1')) + ' MHz)')
nn = all(abs(V[sk, x] - B[sk, x]) <= 0.001e6 for V in (N2, H2) for sk in ('H0', 'H1') for x in FORMS)
pr(f"H993n (N x 2, h / 2 <= 0,001 MHz): {'TAK' if nn else 'NIE'}")
pr('skladniki (przyrost wobec ZTX0) [MHz]: F = 0 / F = 1 / nieparzysta')
for x, nm in (('ZTX1', 'K1 gamma z dtau'), ('ZTX2', 'K2 Sigma(s)'), ('ZTX4', 'K3 S^{i0}'), ('ZTX', 'razem')):
    d0 = B['H0', x] - B['H0', 'ZTX0']; d1 = B['H1', x] - B['H1', 'ZTX0']
    pr(f'  {nm:18s} {d0/1e6:+.4f} / {d1/1e6:+.4f} / {(d1 - d0)/2e6:+.4f}')
s = sum(od(B, x) - od(B, 'ZTX0') for x in ('ZTX1', 'ZTX2', 'ZTX4')); pr(f'  suma skladnikow nieparzysta {s/1e6:+.4f} (razem {(od(B,"ZTX")-od(B,"ZTX0"))/1e6:+.4f})')
pr('o-Ps / p-Ps: nie dotyczy (brak jednocialowej granicy Diraca, 866b).')
