# Audit 1421, PO FAKCIE (nie werdykt): L, J_tot, rmin, rmax, E in 10 windows for hydrogen R / P.
exec(open('ana1421.py').read().split('def o10')[0])
for ch in ('F0', 'F1'):
    for pr in ('R', 'P'):
        ix, rows, e, s = parse(open(O + '%s_H_%s.txt' % (pr, ch)))
        n = len(rows); print('== %s_H_%s  n %d' % (pr, ch, n))
        print('  pierwsze obiegi L:', ' '.join('%.4f' % rows[k][ix['L']] for k in (0, 1, 2, 5, 10, 50, 100, 500, 1000)))
        for w in range(10):
            ws = rows[w * n // 10:(w + 1) * n // 10]
            m = lambda c: sum(x[ix[c]] for x in ws) / len(ws)
            print('  okno %d  L %.5f  J %.7f  rmin %.4f  rmax %.4f  E %.9f' % (w + 1, m('L'), m('J_tot'), m('rmin'), m('rmax'), m('E')))
