# Audit 1424: verdicts H1424b, z, j, c, f (hydrogen 1S hyperfine in track 1116 with SPHI: SPSH / HFCS of local1424).
O = '/home/teddy/Projekty/CREM-QI/audits/data/section-1424/out/runs/'
HA_MHZ = 6.579683920502e9; HA_UEV = 27.211386245988e6; HC_EV_NM = 1239.84198; NU_MEAS = 1420.405751768
SCALE = (137.0 / 137.035999177) ** 2
def parse(name):
    cols = None; rows = []; hdr = []; end = stop = False
    for l in open(O + name + '.txt'):
        if l.startswith('# k t '): cols = l.split()[1:]; continue
        if l.startswith('#'):
            hdr.append(l.rstrip('\n'))
            if l.startswith('# END'): end = True
            if l.startswith('# STOP'): stop = True
            continue
        p = l.split()
        if cols and len(p) == len(cols): rows.append([float(x) for x in p])
    return {c: i for i, c in enumerate(cols or [])}, rows, hdr, end, stop
def half(ix, rows, c):
    w = [x for x in rows if x[ix['t']] > 1.5e5]; return sum(x[ix[c]] for x in w) / len(w), len(w)
P = print; ok = {}
# H1424b
kb = True
for f in ('F0', 'F1'):
    a = open(O + 'K25_%s.txt' % f).read(); b = open(O + 'K24_%s.txt' % f).read()
    same = a == b; kb &= same; P('K %s: local1424 (SPSH 0, HFCS 0) = local1325 bajtowo: %s (%d / %d bajtow)' % (f, same, len(a), len(b)))
ok['b'] = kb
R = {n: parse(n) for n in ('S_F0', 'S_F1', 'H_F0', 'H_F1', 'X_F0', 'X_F1')}
for n, (ix, rows, hdr, end, stop) in R.items():
    h24 = [x for x in hdr if x.startswith('# 1424')]
    P('%s: obiegi %d END %s STOP %s; %s' % (n, len(rows), end, stop, ' | '.join(h24)))
allend = all(v[3] and not v[4] for v in R.values())
# H1424z
def data_lines(n): return [l for l in open(O + n + '.txt') if not l.startswith('#')]
ok['z'] = data_lines('S_F0') == data_lines('S_F1')
P('S_F0 = S_F1 (wiersze danych): %s' % ok['z'])
# levels
def dJc_of(n):
    for x in R[n][2]:
        if x.startswith('# 1424'): p = x.split(); return float(p[p.index('dJ') + 1]), float(p[p.index('SS') + 1])
SSJ = {f: dJc_of('H_' + f) for f in ('F0', 'F1')}
C = {}; jok = True
for f in ('F0', 'F1'):
    EH, nH = half(R['H_' + f][0], R['H_' + f][1], 'E'); ES, nS = half(R['S_' + f][0], R['S_' + f][1], 'E')
    JH, _ = half(R['H_' + f][0], R['H_' + f][1], 'J_tot'); JS, _ = half(R['S_' + f][0], R['S_' + f][1], 'J_tot')
    dJss, ss = SSJ[f]; ratio = (JH - JS) / dJss; C[f] = EH - ES
    jok &= 0.99 <= ratio <= 1.01 and (C[f] > 0) == (ss > 0)
    P('%s: SS %+.2f; dJ_F = <J>H - <J>S = %+.6e, SS dJc = %+.6e, stosunek %.5f; C_F = %+.6e Ha = %+.3f MHz (obiegi %d / %d)' % (
        f, ss, JH - JS, dJss, ratio, C[f], C[f] * HA_MHZ, nH, nS))
ok['j'] = jok
rc = C['F0'] / C['F1']; ok['c'] = -3.03 <= rc <= -2.97
P('C_F0 / C_F1 = %.5f' % rc)
nu = (C['F1'] - C['F0']) * HA_MHZ; nuC = nu * SCALE; dev = nuC / NU_MEAS - 1; ok['f'] = abs(dev) <= 2e-3
lam = 299792458.0 / (nuC * 1e6) * 1e2
P('nu = %.4f MHz (C = 137); nu_C = %.4f MHz = %.4f cm = %.6e eV = %.4f ueV; wobec 1420,405751768 MHz: %+.3e' % (
    nu, nuC, lam, nuC * 1e6 * 4.135667696e-15, nuC * 1e6 * 4.135667696e-15 * 1e6, dev))
# report X
EX0, _ = half(R['X_F0'][0], R['X_F0'][1], 'E'); EX1, _ = half(R['X_F1'][0], R['X_F1'][1], 'E')
P('raport X (SPSH 0, HFCS 1): F1 - F0 = %+.3f MHz (x skala %+.3f MHz); czlon protonu = X - H: %+.3f MHz' % (
    (EX1 - EX0) * HA_MHZ, (EX1 - EX0) * HA_MHZ * SCALE, (EX1 - EX0) * HA_MHZ - nu))
P('wszystkie biegi END bez STOP: %s' % allend)
P('H1424b (kontrola) %s; H1424z %s; H1424j %s; H1424c %s; H1424f (GLOWNA) %s' % tuple('TAK' if ok[k] else 'NIE' for k in 'bzjcf'))
