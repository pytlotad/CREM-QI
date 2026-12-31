# audit 1414 (prereg1414.txt).  LC_ALL=C python3 -B ana1414.py
import math, os, re, tarfile, glob
D = os.path.dirname(os.path.abspath(__file__))
X = '/tmp/claude-1000/s/069245006898/scratchpad/x1412'
coef = float(re.search(r'G_S/E\^?2[^0-9]*([0-9.]+)', open(D + '/../section-1411/out/p1411.txt').read()).group(1))
H = 6.62607015e-34; EV = 1.602176634e-19; C = 299792458.0
PARTHEY = {1: 2466062345.324, 2: 2466061102.475}   # MHz, 1S-2S hyperfine components as in 1411
print('G_S/E^2 (p1411.txt) %.3f' % coef)
def load(path_out, path_err):
    reach = {}
    for b in open(path_out).read().split('RUNIDX ')[1:]:
        reach[int(b.split()[0])] = [l.split() for l in b.splitlines() if l.startswith('CREM_REACH')]
    runs = {}
    for l in open(path_err):
        if l.startswith('END'):
            f = l.split(); i = int(f[2]); e = dict(stop=int(f[4]), ph=int(f[6]), st=int(f[8]), cal=float(f[12])); r = reach.get(i, [])
            if e['ph'] > 0:
                ok = e['ph'] == 1 and e['st'] == 1 and len(r) == 1 and e['stop'] in (3, 4) and r[0][11] == '1' \
                    and abs(float(r[0][12]) - 2) < 1e-6 and abs(float(r[0][13]) - 0.5) < 1e-6
                runs[i] = ('ph', float(r[0][14]), float(r[0][5])) if ok else ('bad',)
            else:
                runs[i] = ('cens', e['cal']) if (e['stop'] == 0 and math.isfinite(e['cal']) and e['cal'] > 0) else ('bad',)
    return runs
def chunks(prefix):
    runs = {}; wall = 0.0
    for f in sorted(glob.glob('%s/out/runs/%s_*.err' % (D, prefix))) + glob.glob('%s/out/runs/%s.err' % (D, prefix)):
        runs.update(load(f[:-4] + '.out', f))
        wall += float(open(f[:-4] + '.time').read().split()[1])
    return runs, wall
def est(runs):
    nph = sum(1 for v in runs.values() if v[0] == 'ph'); bad = sum(1 for v in runs.values() if v[0] == 'bad')
    T = sum(v[1] for v in runs.values() if v[0] in ('ph', 'cens')); return nph, T, bad
def line(runs, p):
    ens = [v[2] for v in runs.values() if v[0] == 'ph']
    if not ens: return ''
    Ej = sum(ens) / len(ens); f = Ej / H / 1e6; d = f - PARTHEY[p]
    return 'foton S %.3f MHz = %.6f nm = %.6f eV; wobec skladowej Parthey %.3f MHz: %+.3f MHz (%+.4f ueV)' % (
        f, C / (f * 1e6) * 1e9, Ej / EV, PARTHEY[p], d, d * 1e6 * H / EV * 1e6)
# ---- H1414b
G = coef * 50 ** 2; okb = True; tot_n = 0; tot_T = 0.0; tot_bad = 0
B = {}
for p in (1, 2):
    runs, wall = chunks('B_p%d' % p); B[p] = runs; nph, T, bad = est(runs); d = nph / T / G - 1; lim = 3 / math.sqrt(max(nph, 1))
    t = nph >= 200 and abs(d) <= lim and bad == 0 and len(runs) == 256; okb &= t; tot_n += nph; tot_T += T; tot_bad += bad
    print('B_p%d (F = %d, 50 V/cm, przelacznik): biegi %d, fotony S %d, zlych %d; G_hat/G_S - 1 = %+.4f (1 sigma %.4f, granica %.4f) -> %s; sciana %.1f s / bieg'
          % (p, p - 1, len(runs), nph, bad, d, 1 / math.sqrt(max(nph, 1)), lim, 'TAK' if t else 'NIE', wall / max(len(runs), 1)))
    print('   ' + line(runs, p))
d = tot_n / tot_T / G - 1; lim = 3 / math.sqrt(tot_n); t = abs(d) <= lim; okb &= t
print('B lacznie: fotony %d, G_hat/G_S - 1 = %+.4f (1 sigma %.4f, %.2f sigma; granica %.4f) -> %s' % (tot_n, d, 1 / math.sqrt(tot_n), d * math.sqrt(tot_n), lim, 'TAK' if t else 'NIE'))
print('H1414b (GLOWNA): %s' % ('TAK' if okb else 'NIE'))
# ---- pair rules
def pairs(on, off, label):
    ok = 0; nok = 0; rel = []
    for i in sorted(off):
        a = on.get(i); b = off[i]
        if a is None or a[0] == 'bad' or b[0] == 'bad': nok += 1; continue
        if b[0] == 'ph':
            if a[0] != 'ph': nok += 1; continue
            r = a[1] / b[1] - 1; rel.append(r)
            if abs(r) <= 1e-3 and abs(a[2] / b[2] - 1) <= 1e-6: ok += 1
            else: nok += 1
        else:
            t_on = a[1]
            if t_on >= b[1] * (1 - 1e-3): ok += 1
            else: nok += 1
    m = max((abs(x) for x in rel), default=float('nan'))
    print('%s: par %d, zgodnych %d, niezgodnych %d; pary foton-foton %d, max |t_on/t_off - 1| = %.3e' % (label, ok + nok, ok, nok, len(rel), m))
    return nok == 0 and ok > 0, ok + nok
okp = True
for p in (1, 2):
    off, wall = chunks('C_p%d' % p)
    print('C_p%d (F = %d, 50 V/cm, bez przelacznika): biegi %d, fotony %d, cenzura %d; sciana %.1f s / bieg' % (
        p, p - 1, len(off), sum(1 for v in off.values() if v[0] == 'ph'), sum(1 for v in off.values() if v[0] == 'cens'), wall / max(len(off), 1)))
    t, n = pairs(B[p], off, '  pary B/C F = %d' % (p - 1)); okp &= t and n == 16
print('H1414p: %s' % ('TAK' if okp else 'NIE'))
if not os.path.isdir(X):
    os.makedirs(X); tarfile.open(D + '/../section-1412/runs/runs1412.tar.xz').extractall(X)
okA = True
for tag in ('100_p1', '100_p2', '200_p1', '200_p2'):
    on, wall = chunks('A' + tag)
    f = glob.glob('%s/**/E%s.err' % (X, tag), recursive=True)[0]; off = load(f[:-4] + '.out', f)
    print('A%s: biegi %d, fotony %d; sciana %.1f s / bieg (1412: %d fotonow)' % (tag, len(on), sum(1 for v in on.values() if v[0] == 'ph'),
          wall / 64, sum(1 for v in off.values() if v[0] == 'ph')))
    t, n = pairs(on, off, '  pary A/1412 %s' % tag); okA &= t and n == 64
print('H1414a: %s' % ('TAK' if okA else 'NIE'))
