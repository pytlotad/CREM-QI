# Audit 1355: muonium in track 1116 (local1325).  Capture 0.95 -> 1 and coherence of the chi field (mean cch and dpr per revolution in the last 20 %
# of cycles) for S (SPHI 1, AEPSI 2) and C (SPHI 0, AEPSI 0) runs, F = 0 / F = 1; archive 1164 (MP: circular n 2 L 2, MN: n 2 L 1 e 0.866).
# Rules M1-M4 (prereg1355.txt).  python3 -B ana1355.py -> out/ana1355.txt.  ENV: RUNS1355 (dir or .tar.xz), NOWRITE.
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
def stats(ls, nlev):
    hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; u0 = -float(re.search(r' KAPPA (\S+)', [l for l in ls if l.startswith('# 871 ')][0]).group(1))
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
    t = c('t'); J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi); k0 = int(0.8 * len(a))
    cap = np.abs(J - nlev) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
    R = u0 * (t[ic] - t[0]) / math.log(J[ic] / J[0]) if (ic >= 0 and abs(J[0] - nlev) > .005) else float('nan')
    return dict(J0=J[0], Jend=J[-1], ic=ic, R=R, cch=float(np.mean(c('cch')[k0:])), dpr=float(np.mean(c('dpr')[k0:])), nT=float(np.mean(c('nT')[k0:])), L=float(np.mean(c('L')[k0:])), n=len(a))
RH = 1.1196
src = os.environ.get('RUNS1355', os.path.join(DD, 'out', 'runs')); RES = {}
P(f'== biegi 1355 ({os.path.basename(src)}); wodor u10 R = {RH}')
for n, ls in members(src):
    m = re.match(r'([SC])_Mu_(F[01])\.txt$', n)
    if not m: continue
    s = stats(ls, 1); RES[(m.group(1), m.group(2))] = s
    P(f'  {n:12s} J0 {s["J0"]:.4f} J koniec {s["Jend"]:.5f} cykle {s["n"]}; ' + (f'wychwyt w cyklu {s["ic"]}, R {s["R"]:.4f}' if s['ic'] >= 0 else 'bez wychwytu')
      + f'; ostatnie 20 %: cch {s["cch"]:.4f}, dpr/obieg {s["dpr"]:+.5f}, nT {s["nT"]:.2f}, L {s["L"]:.5f}')
P('== archiwum 1164 (muonium n = 2, SPHI 1, AEPSI 2; tylko odczyt)'); ARC = {}
for n, ls in members(os.path.join(DD, '..', 'section-1164', 'runs', 'runs1164.tar.xz')):
    if not re.match(r'M[NP]_F[01]\.txt$', n): continue
    s = stats(ls, 2); ARC[n] = s
    P(f'  {n:12s} J0 {s["J0"]:.5f} J koniec {s["Jend"]:.5f} cykle {s["n"]}; ostatnie 20 %: cch {s["cch"]:.4f}, dpr/obieg {s["dpr"]:+.5f}, nT {s["nT"]:.2f}, L {s["L"]:.5f}')
def ok(k): return k in RES
full = all(ok((a, b)) for a in 'SC' for b in ('F0', 'F1'))
m1 = full and all(RES[('S', f)]['cch'] >= 0.8 for f in ('F0', 'F1'))
m2 = full and all(RES[('C', f)]['cch'] < 0.8 and -0.55 <= RES[('C', f)]['dpr'] <= -0.45 for f in ('F0', 'F1'))
m3 = full and all(RES[('S', f)]['ic'] >= 0 and abs(RES[('S', f)]['R'] - RH) <= 0.002 for f in ('F0', 'F1'))
m4 = len(ARC) == 4 and all(s['cch'] >= 0.8 for s in ARC.values())
nr = '' if full else ' (NIEROZSTRZYGNIETA: brak biegow)'
P(f'M1 (GLOWNA): {"TAK" if m1 else "NIE"}{nr} (S_Mu F = 0 i F = 1: cch >= 0,8 -- chi spojne jak w wodorze)')
P(f'M2: {"TAK" if m2 else "NIE"}{nr} (C_Mu F = 0 i F = 1: cch < 0,8 i dpr/obieg w [-0,55, -0,45] -- bez spinora chi niespojne jak w Ps)')
P(f'M3: {"TAK" if m3 else "NIE"}{nr} (S_Mu F = 0 i F = 1: wychwyt i |R - {RH}| <= 0,002)')
P(f'M4: {"TAK" if m4 else "NIE"} (archiwum 1164 MP_F0, MP_F1, MN_F0, MN_F1: cch >= 0,8)')
P('kanaly: muonium F = 0, F = 1 -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1355.txt'), 'w').write('\n'.join(OUT) + '\n')
