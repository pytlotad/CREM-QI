# Audit 1085: rules H1085h, c, s (pre-registered in prereg1085.txt).  Circular pure MODE 1 points of 1080 / 1083 / 1084 with CMD 1:
# R_s from EJs (gamma - 1 without cancellation), R_i from EJi (centre-of-mass kinetic energy removed), R_a from EJa; levc windows 30-100 %.
import os, math, tarfile, subprocess, sys, numpy as np
D1085 = os.path.dirname(os.path.abspath(__file__)); P80 = os.path.join(D1085, '..', 'section-1080', 'ana1080.py')
src = open(P80).read(); src = src[:src.index('OR = ((3')]; __file__ = P80; exec(src); D = D1085; O = os.path.join(D, 'out', 'runs')
JOBS = {l.split()[0]: {a.split('=')[0]: a.split('=')[1] for a in l.split()[1:]} for l in subprocess.run([sys.executable, os.path.join(D, 'runs', 'jobs1085.py')], capture_output=True, text=True, check=True).stdout.split('\n') if l.strip()}
SRC = {nm: (1084 if nm.startswith('C') else 1083 if nm.startswith('P') else 1080) for nm in JOBS}
def arc(sec, nm):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as t: return t.extractfile(f'runs/{nm}.txt').read().decode().splitlines()
def same(new, old):
    a = [l for l in new if not l.startswith('# 1085') and not l.startswith('# k t')]; a = [l if l.startswith('#') else ' '.join(l.split(' ')[:-6]) for l in a]
    return a == [l for l in old if not l.startswith('# k t')]
okh = okc = True; RS = {3: [], 2: []}
pr('=== per punkt (x = J - n) ===')
for nm, j in JOBS.items():
    lines = open(os.path.join(O, nm + '.txt')).read().splitlines(); n = int(round(float(j['N0']))); idt = same(lines, arc(SRC[nm], nm))
    rs, ri, ra = levc(lines, 'EJs'), levc(lines, 'EJi'), levc(lines, 'EJa'); h, c, st = load(lines); m = ra['ncyc']; a = 3 * m // 10
    x = c['J_tot'][a:m].mean() - n; mu = ra['mu']; dj = MHZ(mu / n ** 3 * np.abs(c['dJc'][a:m]).max())
    ok = not st and idt; okh &= ok; oc = abs(MHZ(ri['R'] - ra['R'])) <= 0.1 and dj <= 0.1; okc &= oc
    RS[n].append((x, MHZ(rs['R']), MHZ(ra['R']), nm))
    pr(f"  n {n} {nm:12s} x {x:+.4e} | R_s {MHZ(rs['R']):+9.3f} +- {MHZ(rs['sR']):.3f} | R_a {MHZ(ra['R']):+9.3f} | R_s - R_a {MHZ(rs['R'] - ra['R']):+8.3f} | R_i - R_a {MHZ(ri['R'] - ra['R']):+.2e}"
       f" | (mu/J^3) max|dJc| {dj:.2e} MHz | |P| {np.hypot(c['Px'], c['Py']).max():.1e} | ident {idt} | st {st} {'T' if ok else 'N'}{'' if oc else ' C:N'}")
pr(f"H1085h: {'TAK' if okh else 'NIE'}\nH1085c: {'TAK' if okc else 'NIE'}")
pr('=== H1085s (GLOWNA S): pasmo R_s <= 2 MHz (n 3: 11, n 2: 9) ===')
oks = True
for n in (3, 2):
    v = sorted(RS[n]); ys = [y for _, y, _, _ in v]; ya = [y for _, _, y, _ in v]; sp = max(ys) - min(ys); oks &= sp <= 2
    pr(f"  n {n}: R_s " + ' '.join(f'{y:+.2f}' for y in ys) + f" | pasmo {sp:.3f} MHz | srednia {np.mean(ys):+.3f} = {np.mean(ys) / MHZ(mu / 137.0 ** 4):.4f} mu/C^4 | (R_a pasmo {max(ya) - min(ya):.2f})")
    i = [k for k, (x, *_ ) in enumerate(v) if abs(x) < 3e-5]; xs = [v[k][0] for k in i]; yy = [v[k][1] for k in i]
    if len(xs) >= 2: pr(f"     lokalne nachylenie R_s przy x 0 ({len(xs)} pkt): {np.polyfit(xs, yy, 1)[0]:+.4e} MHz / jedn. J")
pr(f"H1085s: {'TAK' if oks else 'NIE'}")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('c', okc), ('s', oks)): pr(f"H1085{k}: {'TAK' if v else 'NIE'}")
