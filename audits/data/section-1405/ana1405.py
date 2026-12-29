# Audit 1405: hydrogen 1S with the field account (LLACC 1) at KAPPA x5 / x20, control x20 with the return.  Same metrics as ana1404.py.
import tarfile, io
D = '/home/teddy/Projekty/CREM-QI/audits/data/'
O = D + 'section-1405/out/runs/'
HA = 6.579683920502e9   # MHz per Ha
UEV = 4.135667696e-3     # ueV per MHz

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

def mean_last(rows, ix, c, frac=10):
    w = rows[-max(1, len(rows) // frac):]
    return sum(r[ix[c]] for r in w) / len(w)

out = []; res = {}; lev = {}
for ch in ('H_F0', 'H_F1'):
    with tarfile.open(D + 'section-1325/runs/runs1325_H.tar.xz') as tf:
        cR, rR, _, _ = parse(io.TextIOWrapper(tf.extractfile('runs/R_' + ch + '.txt'), encoding='utf-8'))
    iR = {k: i for i, k in enumerate(cR)}
    JR, ER = mean_last(rR, iR, 'J_tot'), mean_last(rR, iR, 'E')
    for arm in ('A05', 'A20', 'C20'):
        c, rows, end, stop = parse(open(O + arm + '_' + ch + '.txt'))
        ix = {k: i for i, k in enumerate(c)}
        h = len(rows) // 2; W = rows[h:]; n = len(W)
        rad = -sum(r[ix['WL']] for r in W)
        gp = sum(r[ix['Wp']] for r in W)
        hasEf = 'Ef' in ix   # GBAL 0 (C20): no Ef column -- account absent, reported as 0
        dEf = W[-1][ix['Ef']] - rows[h - 1][ix['Ef']] if hasEf else 0.0
        dE = W[-1][ix['E']] - W[0][ix['E']]
        J, E = mean_last(rows, ix, 'J_tot'), mean_last(rows, ix, 'E')
        lev[(arm, ch)] = (J, E)
        lock_ok = abs(J - JR) <= 1e-4
        if arm == 'C20':
            ok = end and not stop and lock_ok
        else:
            ok = end and not stop and dEf <= 0.1 * rad and lock_ok
        res[(arm, ch)] = (end and not stop, ok)
        out.append('%s_%s: END %s STOP %s, obiegi %d (okno %d, t %.4g - %.4g)' % (arm, ch, end, stop, len(rows), n, W[0][ix['t']], W[-1][ix['t']]))
        out.append('   wypromieniowane LL %.6e Ha (na obieg %.4e); praca psi %+.6e (= %.4f wypr.); dEf %+.6e (= %.4f); dE orbity %+.4e (= %.4f); '
                   'Ef start %.4e polowa %.4e koniec %.4e' % (rad, rad / n, gp, gp / rad, dEf, dEf / rad, dE, dE / rad,
                                                             *((rows[0][ix['Ef']], rows[h - 1][ix['Ef']], rows[-1][ix['Ef']]) if hasEf else (0.0, 0.0, 0.0))))
        dEm = E - ER
        out.append('   <J> - <J>_R %+.3e; <E> - <E>_R %+.4e Ha = %+.3f MHz = %+.5f ueV -> blokada %s' % (J - JR, dEm, dEm * HA, dEm * HA * UEV, lock_ok))
    for arm in ('A05', 'A20'):
        dJ = lev[(arm, ch)][0] - lev[('C20', ch)][0]; dE = lev[(arm, ch)][1] - lev[('C20', ch)][1]
        out.append('   %s - C20 (%s): <J> %+.3e; <E> %+.4e Ha = %+.3f MHz = %+.5f ueV' % (arm, ch, dJ, dE, dE * HA, dE * HA * UEV))
for arm, name in (('A20', 'H1405a (GLOWNA, KAPPA x20, konto)'), ('A05', 'H1405b (KAPPA x5, konto)'), ('C20', 'H1405c (KAPPA x20, zwrot, blokada)')):
    v = [res[(arm, ch)] for ch in ('H_F0', 'H_F1')]
    per = ' '.join('%s:%s' % (ch, ('TAK' if o else 'NIE') if e else 'NIEROZSTRZ.') for ch, (e, o) in zip(('H_F0', 'H_F1'), v))
    verdict = 'NIEROZSTRZYGNIETE' if not all(e for e, _ in v) else ('TAK' if all(o for _, o in v) else 'NIE')
    out.append('%s: %s  [%s]' % (name, verdict, per))
out.append('kanaly: wodor F = 0, F = 1 -- kazdy osobno; Ps nie liczony (w 1404 juz przy KAPPA -4e-6)')
print('\n'.join(out))
