# Audit 1419: K1 (RRP 0 = local1325), K2 (new detector, RR 1, cycles 1-50), D (RR 2, second half), B19 (level vs base R of 1325, vs 1403).
import tarfile, io, filecmp
D = '/home/teddy/Projekty/CREM-QI/audits/data/'
O = D + 'section-1419/out/runs/'
REF = {'H_F0': 1.6264e-6 * 1.001, 'H_F1': 1.6264e-6 * 1.001, 'Ps_p': 2 * 1.7933e-5, 'Ps_o': 2 * 1.7933e-5}
ARC = {'H_F0': 'runs1325_H.tar.xz', 'H_F1': 'runs1325_H.tar.xz', 'Ps_p': 'runs1325_Ps.tar.xz', 'Ps_o': 'runs1325_Ps.tar.xz'}
DE1403 = {'H_F0': 10.42, 'H_F1': 10.17, 'Ps_p': 464.9, 'Ps_o': 461.1}      # MHz, prereg1403 UZUPELNIENIE 1
TOLB = {'H_F0': 1.0, 'H_F1': 1.0, 'Ps_p': 200.0, 'Ps_o': 200.0}
NAME = {'H_F0': 'wodor F = 0', 'H_F1': 'wodor F = 1', 'Ps_p': 'p-Ps', 'Ps_o': 'o-Ps'}
HA_MHZ = 6.579683920502e9; HA_UEV = 27.211386245988e6

def parse(f):
    cols = None; rows = []; end = stop = False
    for l in f:
        if l.startswith('# k t '): cols = l.split()[1:]; continue
        if l.startswith('# END'): end = True
        if l.startswith('#'):
            if 'STOP' in l: stop = True
            continue
        p = l.split()
        if cols and len(p) == len(cols): rows.append([float(x) for x in p])
    return cols, rows, end, stop

out = []; ok1 = ok2 = okD = okB = True; undec = False
for ch in ('H_F0', 'H_F1', 'Ps_p', 'Ps_o'):
    ref = REF[ch]; out.append('== %s' % NAME[ch])
    same = filecmp.cmp(O + 'Q_' + ch + '.txt', O + 'Qref_' + ch + '.txt', shallow=False); ok1 &= same
    out.append('  K1: Q (local1419 RRP 0) = Qref (local1325) bajtowo: %s' % same)
    for tag in ('K', 'Q'):
        c, r, e, s = parse(open(O + tag + '_' + ch + '.txt')); ix = {x: i for i, x in enumerate(c)}
        w = r[:50]; kr = sum(abs(x[ix['Wrr']]) for x in w) / len(w) / ref
        line = '  %s (RR 1, RRP %d): END %s STOP %s, obiegi %d; |Wrr| / odn. (obiegi 1-%d) %.4f; E %.8f -> %.8f' % (
            tag, 1 if tag == 'K' else 0, e, s, len(r), len(w), kr, r[0][ix['E']], r[-1][ix['E']])
        if tag == 'K':
            k_ok = 0.95 <= kr <= 1.05 and len(w) == 50; ok2 &= k_ok; line += ' -> %s' % ('TAK' if k_ok else 'NIE')
            if not e or s: undec = True
        out.append(line)
    cP, rP, eP, sP = parse(open(O + 'P_' + ch + '.txt')); iP = {x: i for i, x in enumerate(cP)}
    if not eP or sP: undec = True
    h = len(rP) // 2; W = rP[h:]; n = len(W)
    sW = sum(x[iP['Wrr']] for x in W); dr = abs(sW) / (ref * n); sWp = sum(x[iP['Wp']] for x in W)
    d_ok = dr <= 1e-2; okD &= d_ok
    q = [abs(x[iP['Wrr']]) / ref for x in W]
    out.append('  P (RR 2, RRP 1): END %s STOP %s, obiegi %d (okno %d, t %.4g - %.4g); |sum Wrr| / (odn. x n) %.3e -> %s; max |Wrr|/odn %.3e; '
               'Wp / (odn. x n) %+.3e' % (eP, sP, len(rP), n, W[0][iP['t']], W[-1][iP['t']], dr, 'TAK' if d_ok else 'NIE', max(q), sWp / (ref * n)))
    out.append('     Wrr/odn w 5 oknach: ' + ' '.join('%.3e' % (sum(q[k * n // 5:(k + 1) * n // 5]) / max(1, n // 5)) for k in range(5)) +
               '; E okna %.10f -> %.10f' % (W[0][iP['E']], W[-1][iP['E']]))
    with tarfile.open(D + 'section-1325/runs/' + ARC[ch]) as tf:
        cR, rR, eR, sR = parse(io.TextIOWrapper(tf.extractfile('runs/R_' + ch + '.txt'), encoding='utf-8'))
    iR = {x: i for i, x in enumerate(cR)}
    m = lambda rows, ix, c: sum(x[ix[c]] for x in rows[-len(rows) // 10:]) / len(rows[-len(rows) // 10:])
    dJ = m(rP, iP, 'J_tot') - m(rR, iR, 'J_tot'); dE = m(rP, iP, 'E') - m(rR, iR, 'E'); dMHz = dE * HA_MHZ
    b_ok = abs(dMHz - DE1403[ch]) <= TOLB[ch]; okB &= b_ok
    out.append('  B19: <J>_P - <J>_R %+.3e; <E>_P - <E>_R %+.4e Ha = %+.3f MHz = %+.4f ueV (1403: %+.2f MHz; roznica %+.3f MHz, granica %g) -> %s' % (
        dJ, dE, dMHz, dE * HA_UEV, DE1403[ch], dMHz - DE1403[ch], TOLB[ch], 'TAK' if b_ok else 'NIE'))
yn = lambda b: 'TAK' if b else 'NIE'
out.append('K1: %s' % yn(ok1)); out.append('K2 (kontrola detektora): %s' % yn(ok2))
out.append('D (GLOWNA): %s' % ('NIEROZSTRZYGNIETE (bieg uciety)' if undec else yn(okD)))
out.append('B19: %s' % yn(okB))
print('\n'.join(out))
