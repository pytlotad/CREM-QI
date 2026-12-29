# Audit 1404: self-reaction energy into the field account (LLACC 1): does the guidance give it back (account bounded) and does the lock hold?
import tarfile, io
D = '/home/teddy/Projekty/CREM-QI/audits/data/'
O = D + 'section-1404/out/runs/'
ARC = {'H_F0': 'runs1325_H.tar.xz', 'H_F1': 'runs1325_H.tar.xz', 'Ps_p': 'runs1325_Ps.tar.xz', 'Ps_o': 'runs1325_Ps.tar.xz'}
HA = 6.579683920502e9   # MHz per Ha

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

out = []; res = {}
k1 = open(D + 'section-1404/out/k1.txt').read()
k1ok = k1.count('identyczne') == 2 and 'ROZNE' not in k1
out.append('K1 (LLACC 0 = local1325 bajtowo, 2 biegi): %s' % ('TAK' if k1ok else 'NIE'))
for st, base in (('S1', 'R'), ('P2', 'A')):
    for ch in ('H_F0', 'H_F1', 'Ps_p', 'Ps_o'):
        c, rows, end, stop = parse(open(O + st + '_' + ch + '.txt'))
        ix = {k: i for i, k in enumerate(c)}
        h = len(rows) // 2; W = rows[h:]; n = len(W)
        rad = -sum(r[ix['WL']] for r in W)            # energy radiated by LL in the window (> 0)
        gp = sum(r[ix['Wp']] for r in W)              # work of the psi guidance on the particles
        dEf = W[-1][ix['Ef']] - rows[h - 1][ix['Ef']] if h > 0 else W[-1][ix['Ef']]
        dE = W[-1][ix['E']] - W[0][ix['E']]
        with tarfile.open(D + 'section-1325/runs/' + ARC[ch]) as tf:
            cR, rR, _, _ = parse(io.TextIOWrapper(tf.extractfile('runs/' + base + '_' + ch + '.txt'), encoding='utf-8'))
        iR = {k: i for i, k in enumerate(cR)}
        dJ = mean_last(rows, ix, 'J_tot') - mean_last(rR, iR, 'J_tot'); dEm = mean_last(rows, ix, 'E') - mean_last(rR, iR, 'E')
        acc_ok = dEf <= 0.1 * rad; lock_ok = abs(dJ) <= 1e-4
        ok = end and not stop and acc_ok and lock_ok
        res[(st, ch)] = (end and not stop, ok)
        out.append('%s_%s: END %s STOP %s, obiegi %d (okno %d, t %.4g - %.4g)' % (st, ch, end, stop, len(rows), n, W[0][ix['t']], W[-1][ix['t']]))
        out.append('   wypromieniowane LL %.6e Ha (na obieg %.4e = %.3e |E|); praca psi %+.6e (= %.4f wypromieniowanego); dEf %+.6e (= %.4f); '
                   'dE orbity %+.4e (= %.4f)' % (rad, rad / n, rad / n / abs(W[0][ix['E']]), gp, gp / rad, dEf, dEf / rad, dE, dE / rad))
        out.append('   Ef: start %.4e, polowa %.4e, koniec %.4e; <J> - <J>_%s %+.3e; <E> - <E>_%s %+.3e Ha = %+.3f MHz = %+.5f ueV -> konto %s, blokada %s' %
                   (rows[0][ix['Ef']], rows[h - 1][ix['Ef']], rows[-1][ix['Ef']], base, dJ, base, dEm, dEm * HA, dEm * HA * 4.135667696e-3, acc_ok, lock_ok))
for st, name in (('S1', 'A (GLOWNA, 1S)'), ('P2', 'C (2P)')):
    v = [res[(st, ch)] for ch in ('H_F0', 'H_F1', 'Ps_p', 'Ps_o')]
    per = ' '.join('%s:%s' % (ch, ('TAK' if o else 'NIE') if e else 'NIEROZSTRZ.') for ch, (e, o) in zip(('H_F0', 'H_F1', 'Ps_p', 'Ps_o'), v))
    verdict = 'NIEROZSTRZYGNIETE' if not all(e for e, _ in v) else ('TAK' if all(o for _, o in v) else 'NIE')
    out.append('%s: %s  [%s]' % (name, verdict, per))
out.append('kanaly: wodor F = 0, F = 1, p-Ps, o-Ps -- kazdy osobno')
print('\n'.join(out))
