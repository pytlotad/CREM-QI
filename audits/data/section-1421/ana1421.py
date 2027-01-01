# Audit 1421: verdicts H1421r, k, t, d (hydrogen on the Langer 1S ellipse, q 0.70) and the 4-channel table with Ps from 1419 / 1325.
import tarfile, io
D = '/home/teddy/Projekty/CREM-QI/audits/data/'
O = D + 'section-1421/out/runs/'
HA_MHZ = 6.579683920502e9; HA_UEV = 27.211386245988e6
def parse(f):
    cols = None; rows = []; end = stop = False
    for l in f:
        if l.startswith('# k t '): cols = l.split()[1:]; continue
        if l.startswith('# END'): end = True
        if l.startswith('#'):
            if l.startswith('# STOP'): stop = True  # odstepstwo 1: wczesniej 'RCUT' w linii parametrow '# 875' dawalo falszywy STOP
            continue
        p = l.split()
        if cols and len(p) == len(cols): rows.append([float(x) for x in p])
    return {c: i for i, c in enumerate(cols or [])}, rows, end, stop
def arc(path, member):
    with tarfile.open(D + path) as tf: return parse(io.TextIOWrapper(tf.extractfile(member), encoding='utf-8'))
def o10(ix, rows, c):
    w = rows[-max(1, len(rows) // 10):]; return sum(x[ix[c]] for x in w) / len(w)
def kref(ix, rows):
    w = [abs(x[ix['Wrr']]) for x in rows[:50]]; return sum(w) / len(w), len(w)
def dark(ix, rows, ref):
    n = len(rows) // 2; W = rows[n:]; s = sum(x[ix['Wrr']] for x in W); sp = sum(x[ix['Wp']] for x in W); m = len(W)
    q = [abs(x[ix['Wrr']]) / ref for x in W]
    win = [sum(q[k * m // 5:(k + 1) * m // 5]) / max(1, m // 5) for k in range(5)]
    return abs(s) / (ref * m), sp / (ref * m), win, m
def dE10(iP, rP, iR, rR):
    n = min(len(rP), len(rR)); out = []
    for k in range(10):
        a, b = k * n // 10, (k + 1) * n // 10
        out.append((sum(x[iP['E']] for x in rP[a:b]) - sum(x[iR['E']] for x in rR[a:b])) / (b - a) * HA_MHZ)
    return out
out = []; okr = okt = okd = okk = True; undec = False
CH = {'H_F0': 'wodor F = 0', 'H_F1': 'wodor F = 1', 'Ps_p': 'p-Ps', 'Ps_o': 'o-Ps'}
for ch in ('H_F0', 'H_F1', 'Ps_p', 'Ps_o'):
    out.append('== %s (Langer 1S, q 0,70)%s' % (CH[ch], '' if ch.startswith('H') else ' -- biegi 1419 / 1325'))
    if ch.startswith('H'):
        iP, rP, eP, sP = parse(open(O + 'P_' + ch + '.txt')); iR, rR, eR, sR = parse(open(O + 'R_' + ch + '.txt'))
        iK, rK, eK, sK = parse(open(O + 'K_' + ch + '.txt'))
    else:
        iP, rP, eP, sP = arc('section-1419/runs/runs1419.tar.xz', 'runs/P_' + ch + '.txt')
        iR, rR, eR, sR = arc('section-1325/runs/runs1325_Ps.tar.xz', 'runs/R_' + ch + '.txt')
        iK, rK, eK, sK = arc('section-1419/runs/runs1419.tar.xz', 'runs/K_' + ch + '.txt')
    ref, nk = kref(iK, rK); kok = eK and not sK and nk == 50
    out.append('  K: END %s STOP %s, obiegi %d; odn = <|Wrr|> obiegi 1-50 = %.6e Ha -> %s' % (eK, sK, len(rK), ref, 'TAK' if kok else 'NIE'))
    JR, LR = o10(iR, rR, 'J_tot'), o10(iR, rR, 'L'); rok = eR and not sR and abs(JR - 1) <= 1e-4 and abs(LR - 0.5) <= 1e-3
    out.append('  R (baza ze zwrotem): END %s STOP %s, obiegi %d; <J_tot> %.8f, <L> %.8f, E %.10f -> %s' % (eR, sR, len(rR), JR, LR, o10(iR, rR, 'E'), 'TAK' if rok else 'NIE'))
    JP, LP = o10(iP, rP, 'J_tot'), o10(iP, rP, 'L')
    tok = eP and not sP and abs(JP - 1) <= 1e-4 and abs(LP - 0.5) <= 1e-3 and abs(JP - JR) <= 1e-4
    out.append('  P (RR 2): END %s STOP %s, obiegi %d; <J_tot> %.8f, <L> %.8f, <J>_P - <J>_R %+.3e -> %s' % (eP, sP, len(rP), JP, LP, JP - JR, 'TAK' if tok else 'NIE'))
    if not (eP and eR and eK) or sP or sR: undec = True
    dr, wp, win, m = dark(iP, rP, ref); dok = dr <= 1e-2
    out.append('  D: |sum Wrr| / (odn x n) %.3e (n %d) -> %s; Wp / (odn x n) %+.3e; Wrr/odn w 5 oknach %s' % (dr, m, 'TAK' if dok else 'NIE', wp, ' '.join('%.2e' % x for x in win)))
    d = dE10(iP, rP, iR, rR); mean = sum(d[2:]) / 8
    out.append('  dE P - R w 10 oknach [MHz]: %s; srednia okien 3-10 %+.2f MHz = %+.4f ueV' % (' '.join('%+.1f' % x for x in d), mean, mean / HA_MHZ * HA_UEV))
    if ch.startswith('H'): okr &= rok; okt &= tok; okd &= dok; okk &= kok
yn = lambda b: 'TAK' if b else 'NIE'
out.append('H1421r (kontrola): %s; H1421k: %s; H1421t (GLOWNA 1): %s; H1421d (GLOWNA 2): %s%s' % (yn(okr), yn(okk), yn(okt), yn(okd),
           '  [czesc biegow bez END / ze STOP -> NIEROZSTRZYGNIETE dla kanalu]' if undec else ''))
print('\n'.join(out))
