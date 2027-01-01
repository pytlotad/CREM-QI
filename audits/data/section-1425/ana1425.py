# Audit 1425: verdicts H1425b, z, p, k, c, n (origin of b / k of 1424: dose HFCS 10; h = 0, 1 from archive runs1424).
import tarfile, math, statistics as st
D = '/home/teddy/Projekty/CREM-QI/audits/data/'
O = D + 'section-1425/out/runs/'; TAR = D + 'section-1424/runs/runs1424.tar.xz'
HA_MHZ = 6.579683920502e9; HA_UEV = 27.211386245988e6; C_LIGHT = 299792458.0; NU_MEAS = 1420.405751768
SCALE = (137.0 / 137.035999177) ** 2; T0 = 1.5e5; NB = 20
FEM = set('WE NE IE WB NB IB WX NX IX WL NL IL WS NS IS Wp Np Ip Wc Nc Ic Wo No Io muL hso Lev Kev'.split())
ARCH = {}
with tarfile.open(TAR, 'r:xz') as t:
    for m in t:
        n = m.name.split('/')[-1]
        if n in ('S_F0.txt', 'S_F1.txt', 'H_F0.txt', 'H_F1.txt', 'K24_F0.txt', 'K24_F1.txt'): ARCH[n[:-4]] = t.extractfile(m).read().decode()
def text(n): return ARCH[n] if n in ARCH else open(O + n + '.txt').read()
def parse(n):
    cols = None; rows = []; hdr = []; end = stop = False
    for l in text(n).splitlines():
        if l.startswith('# k t '): cols = l.split()[1:]; continue
        if l.startswith('#'):
            hdr.append(l)
            if l.startswith('# END'): end = True
            if l.startswith('# STOP'): stop = True
            continue
        p = l.split()
        if cols and len(p) == len(cols): rows.append(p)
    return cols, rows, hdr, end, stop
P = print; ok = {}
# H1425b
kb = True
for f in ('F0', 'F1'):
    a = ARCH['K24_' + f]; b = open(O + 'K24_%s.txt' % f).read(); s = a == b; kb &= s
    P('K24_%s nowa budowa = archiwum 1424 bajtowo: %s (%d / %d B)' % (f, s, len(a), len(b)))
ok['b'] = kb
R = {n: parse(n) for n in ('S_F0', 'S_F1', 'H_F0', 'H_F1', 'H10_F0', 'H10_F1')}
for n, (cols, rows, hdr, end, stop) in R.items():
    P('%s: obiegi %d END %s STOP %s; %s' % (n, len(rows), end, stop, ' | '.join(x for x in hdr if x.startswith('# 1424'))))
P('wszystkie END bez STOP: %s' % all(v[3] and not v[4] for v in R.values()))
# H1425z
cols = R['S_F0'][0]; keep = [i for i, c in enumerate(cols) if c not in FEM]
a, b = R['S_F0'][1], R['S_F1'][1]
ok['z'] = len(a) == len(b) and all([x[i] for i in keep] == [y[i] for i in keep] for x, y in zip(a, b))
diff = sorted({cols[i] for x, y in zip(a, b) for i in range(len(cols)) if x[i] != y[i]})
P('H1425z: S_F0 = S_F1 poza FEM 921 (%d kolumn): %s; kolumny rozne: %s' % (len(keep), ok['z'], diff))
# levels
def hd(n, key):
    for x in R[n][2]:
        if x.startswith('# 1424'): p = x.split(); return float(p[p.index(key) + 1])
MU = [float(x.split()[x.split().index('MU') + 1]) for x in R['S_F0'][2] if x.startswith('# 1159')][0]
def paired(hn, sn, col):
    c = R[hn][0]; it, ic = c.index('t'), c.index(col); ik = c.index('k')
    s = {x[ik]: float(x[ic]) for x in R[sn][1] if float(x[it]) > T0}
    d = [float(x[ic]) - s[x[ik]] for x in R[hn][1] if float(x[it]) > T0 and x[ik] in s]
    m = len(d) // NB; bm = [st.mean(d[i * m:(i + 1) * m]) for i in range(NB)]
    return st.mean(d), st.stdev(bm) / math.sqrt(NB), len(d)
res = {}
for h, pre in ((1, 'H_'), (10, 'H10_')):
    C = {}; J = {}; SG = {}
    for f in ('F0', 'F1'):
        C[f], SG[f], nn = paired(pre + f, 'S_' + f, 'E'); J[f] = paired(pre + f, 'S_' + f, 'J_tot')[0]
        P('h %2d %s: C = %+.6e Ha = %+.3f MHz (SE %.3f MHz, %d wierszy); dJ = %+.6e; SS dJc h = %+.6e; dJ / (h SS dJc) = %.5f' % (
            h, f, C[f], C[f] * HA_MHZ, SG[f] * HA_MHZ, nn, J[f], h * hd(pre + f, 'dJ'), J[f] / (h * hd(pre + f, 'dJ'))))
    k = (C['F1'] - C['F0']) / (J['F1'] - J['F0']); bb = C['F0'] - k * J['F0']
    w0 = J['F1'] / (J['F1'] - J['F0']); w1 = -J['F0'] / (J['F1'] - J['F0'])   # b = w0 C0 + w1 C1
    sb = math.hypot(w0 * SG['F0'], w1 * SG['F1'])
    nu = (C['F1'] - C['F0']) * HA_MHZ; snu = math.hypot(SG['F0'], SG['F1']) * HA_MHZ
    nup = h * (hd(pre + 'F1', 'dJ') - hd(pre + 'F0', 'dJ')) * MU * HA_MHZ
    res[h] = dict(k=k, b=bb, sb=sb, nu=nu, snu=snu, nup=nup, r=C['F0'] / C['F1'])
    P('h %2d: k = %.5f, b = %+.3f MHz (sigma %.3f, %+.2f sigma); nu = %.4f MHz (sigma %.3f), nu_pred = %.4f MHz, nu/nu_pred - 1 = %+.3e; C_F0/C_F1 = %.5f' % (
        h, k, bb * HA_MHZ, sb * HA_MHZ, bb / sb, nu, snu, nup, nu / nup - 1, C['F0'] / C['F1']))
r10 = res[10]; r1 = res[1]
nuC = r10['nu'] * SCALE / 10
P('nu(10)/10 skalowane = %.4f MHz = %.0f nm = %.4f ueV; wobec %.9f MHz (Hellwig 1970): %+.3e' % (nuC, C_LIGHT / (nuC * 1e6) * 1e9, nuC / HA_MHZ * HA_UEV, NU_MEAS, nuC / NU_MEAS - 1))
if r1['b'] != 0 and r10['b'] / r1['b'] > 0: P('wykladnik log(b10/b1)/log 10 = %.3f' % (math.log(r10['b'] / r1['b']) / math.log(10)))
else: P('wykladnik: b10 i b1 roznych znakow')
ok['p'] = abs(r10['b']) <= 3 * r10['sb']
ok['k'] = abs(r10['nu'] / r10['nup'] - 1) <= 1e-3
ok['c'] = -3.03 <= r10['r'] <= -2.97
ok['n'] = abs(r1['b']) <= 2 * r1['sb']
P('H1425b (kontrola) %s; H1425z %s; H1425p (GLOWNA) %s; H1425k %s; H1425c %s; H1425n %s' % tuple('TAK' if ok[x] else 'NIE' for x in 'bzpkcn'))
