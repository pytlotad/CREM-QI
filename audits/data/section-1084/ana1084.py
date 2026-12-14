# Audit 1084: rules H1084h, l, n, p (pre-registered in prereg1084.txt).  R(J) scan of circular pure MODE 1 orbits (n 2, n 3) and of the
# near-circular E0 0.15 (pericentre cycles); levc (windows 30-100 %) from ../section-1080/ana1080.py; N0 from the job list.
import os, math, tarfile, subprocess, sys, numpy as np
D1084 = os.path.dirname(os.path.abspath(__file__)); P80 = os.path.join(D1084, '..', 'section-1080', 'ana1080.py')
src = open(P80).read(); src = src[:src.index('OR = ((3')]; __file__ = P80; exec(src); D = D1084; O = os.path.join(D, 'out', 'runs')
JOBS = {l.split()[0]: {a.split('=')[0]: a.split('=')[1] for a in l.split()[1:]} for l in subprocess.run([sys.executable, os.path.join(D, 'runs', 'jobs1084.py')], capture_output=True, text=True, check=True).stdout.split('\n') if l.strip()}
def arc(sec, nm):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as t: return t.extractfile(f'runs/{nm}.txt').read().decode().splitlines()
def info(lines, n, N0):
    r = levc(lines, 'EJa'); h, c, st = load(lines); m = r['ncyc']; a = 3 * m // 10
    r.update(x=c['J_tot'][a:m].mean() - n, dJ0=c['J_tot'][a:m].mean() - N0, rr=(c['rmax'][a:m] / c['rmin'][a:m]).mean(), n=n); return r
S = {3: [], 2: [], 'P': []}; okh = True
for nm, j in JOBS.items():
    n = 3 if nm[1] == '3' else 2; r = info(open(os.path.join(O, nm + '.txt')).read().splitlines(), n, float(j['N0'])); r['nm'] = nm
    circ = nm.startswith('C'); ok = not r['st'] and r['ncyc'] >= 100 and (not circ or abs(r['dJ0']) <= 1e-6); okh &= ok; r['ok'] = ok
    S[n if circ else 'P'].append(r)
for nm, n, N0 in (('A_n3_L6', 3, 3.0), ('A_n2_L4', 2, 2.0)): r = info(arc(1080, nm), n, N0); r['nm'] = '1080 ' + nm; r['ok'] = True; S[n].append(r)
for nm, N0 in (('Pc', 2.9998762), ('Pcp', 3.0001238)): r = info(arc(1083, nm), 3, N0); r['nm'] = '1083 ' + nm; r['ok'] = True; S[3].append(r)
def fit(rs):
    x = np.array([r['x'] for r in rs]); y = np.array([MHZ(r['R']) for r in rs]); w = 1 / np.maximum(np.array([MHZ(r['sR']) for r in rs]), 1e-3)
    A = np.vstack([np.ones_like(x), x]).T; cf, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None); return cf, y - A @ cf
pr('=== per bieg (x = J - n z okien) ===')
for key in (3, 2, 'P'):
    for r in sorted(S[key], key=lambda r: r['x']):
        pr(f"  {str(key):1s} {r['nm']:16s} x {r['x']:+.4e} | J - N0 {r['dJ0']:+.2e} | rmax/rmin {r['rr']:.6f} | R {MHZ(r['R']):+10.3f} +- {MHZ(r['sR']):.3f} MHz ({MZ2E(MHZ(r['R'])):+.5f} ueV) | cykle {r['ncyc']} | st {r['st']} {'T' if r['ok'] else 'N'}")
pr(f"H1084h: {'TAK' if okh else 'NIE'}")
F = {}
for key in (3, 2, 'P'):
    cf, res = fit(S[key]); F[key] = cf
    pr(f"  fit {key}: R(0) {cf[0]:+.3f} MHz | dR/dJ {cf[1]:+.4e} MHz / jedn. J | reszty " + ' '.join(f'{v:+.2f}' for v, r in sorted(zip(res, S[key]), key=lambda z: z[1]['x'])) + f" | max {np.abs(res).max():.3f}")
    if key == 3: okl = abs(cf[1] / 1.326e5 - 1) <= 0.1 and np.abs(res).max() <= 2
pr(f"=== H1084l (GLOWNA L) ===\nH1084l: {'TAK' if okl else 'NIE'}")
q = F[2][1] / F[3][1]; okn = 2.53 <= q <= 4.22; pr(f"=== H1084n: nachylenie n 2 / n 3 = {q:.4f} ===\nH1084n: {'TAK' if okn else 'NIE'}")
qp = abs(F['P'][1]) / abs(F[3][1]); okp = qp <= 0.1; pr(f"=== H1084p (GLOWNA P): |dR/dJ| e 0,15 / kolowa n 3 = {qp:.4f} ===\nH1084p: {'TAK' if okp else 'NIE'}")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('l', okl), ('n', okn), ('p', okp)): pr(f"H1084{k}: {'TAK' if v else 'NIE'}")
