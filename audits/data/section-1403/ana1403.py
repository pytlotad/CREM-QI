# Audit 1403: analysis of P (RR 2) and K (RR 1) runs against the reference Larmor power (1402) and the base R runs of 1325.
import tarfile, io, os
D = '/home/teddy/Projekty/CREM-QI/audits/data/'
O = D + 'section-1403/out/runs/'
REF = {'H_F0': 1.6264e-6 * 1.001, 'H_F1': 1.6264e-6 * 1.001, 'Ps_p': 2 * 1.7933e-5, 'Ps_o': 2 * 1.7933e-5}
ARC = {'H_F0': 'runs1325_H.tar.xz', 'H_F1': 'runs1325_H.tar.xz', 'Ps_p': 'runs1325_Ps.tar.xz', 'Ps_o': 'runs1325_Ps.tar.xz'}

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

out = []; okK = okD = okB = True; undec = False
for ch in ('H_F0', 'H_F1', 'Ps_p', 'Ps_o'):
    ref = REF[ch]
    # K
    cK, rK, eK, sK = parse(open(O + 'K_' + ch + '.txt'))
    iK = {c: i for i, c in enumerate(cK)}
    n20 = max(1, len(rK) // 5)
    kr = sum(abs(r[iK['Wrr']]) for r in rK[:n20]) / n20 / ref
    E0K = rK[0][iK['E']]; Ek = rK[-1][iK['E']]
    cK_ok = 0.8 <= kr <= 1.2
    out.append('%s K (RR 1): END %s STOP %s, obiegi %d; |Wrr| / odniesienie (pierwsze 20 %%) %.4f -> %s; E %.8f -> %.8f (t %.4g)' %
               (ch, eK, sK, len(rK), kr, cK_ok, E0K, Ek, rK[-1][iK['t']]))
    if not eK or sK: undec = True
    okK &= cK_ok
    # P
    cP, rP, eP, sP = parse(open(O + 'P_' + ch + '.txt'))
    iP = {c: i for i, c in enumerate(cP)}
    h = len(rP) // 2; W = rP[h:]; n = len(W)
    sW = sum(r[iP['Wrr']] for r in W); dr = abs(sW) / (ref * n)
    sWp = sum(r[iP['Wp']] for r in W)
    d_ok = dr <= 1e-2
    q = [abs(r[iP['Wrr']]) / ref for r in W]
    out.append('%s P (RR 2): END %s STOP %s, obiegi %d (okno %d, t %.4g - %.4g); |sum Wrr| / (odn. x n) %.3e -> %s; max |Wrr|/odn %.3e; '
               'sum Wp %+.4e (/ odn. x n %.3e)' % (ch, eP, sP, len(rP), n, W[0][iP['t']], W[-1][iP['t']], dr, d_ok, max(q), sWp, abs(sWp) / (ref * n)))
    out.append('   Wrr/odn w 5 oknach: ' + ' '.join('%.3e' % (sum(q[k * n // 5:(k + 1) * n // 5]) / max(1, n // 5)) for k in range(5)) +
               '; E okna %.10f -> %.10f' % (W[0][iP['E']], W[-1][iP['E']]))
    if not eP or sP: undec = True
    okD &= d_ok
    # B vs base R of 1325
    with tarfile.open(D + 'section-1325/runs/' + ARC[ch]) as tf:
        cR, rR, eR, sR = parse(io.TextIOWrapper(tf.extractfile('runs/R_' + ch + '.txt'), encoding='utf-8'))
    iR = {c: i for i, c in enumerate(cR)}
    m = lambda rows, ix, c: sum(r[ix[c]] for r in rows[-len(rows) // 10:]) / len(rows[-len(rows) // 10:])
    dJ = m(rP, iP, 'J_tot') - m(rR, iR, 'J_tot'); dE = m(rP, iP, 'E') - m(rR, iR, 'E')
    b_ok = abs(dJ) <= 1e-4 and abs(dE) <= 1e-6
    okB &= b_ok
    out.append('   B: <J>_P - <J>_R %+.3e, <E>_P - <E>_R %+.3e Ha (= %+.4f MHz) -> %s' % (dJ, dE, dE * 6.579683920502e9, b_ok))
out.append('K (kontrola): %s' % ('TAK' if okK else 'NIE'))
out.append('D (GLOWNA): %s' % ('NIEROZSTRZYGNIETE (bieg uciety)' if undec else ('TAK' if okD else 'NIE')))
out.append('B: %s' % ('TAK' if okB else 'NIE'))
out.append('kanaly: wodor F = 0, F = 1, p-Ps, o-Ps -- kazdy osobno')
print('\n'.join(out))
