# Audit 1419, PO FAKCIE (after reading ana1419): P 1419 (full detector) vs P 1403 (3-harmonic fit) vs R 1325, dE in 10 windows. Not a verdict.
import tarfile, io, sys
D = '/home/teddy/Projekty/CREM-QI/audits/data/'
exec(open(D + 'section-1419/ana1419.py').read().split('out = []')[0])
for ch in ('H_F0', 'H_F1', 'Ps_p', 'Ps_o'):
    c1, r1, _, _ = parse(open(D + 'section-1419/out/runs/P_' + ch + '.txt')); i1 = {x: i for i, x in enumerate(c1)}
    with tarfile.open(D + 'section-1403/runs/runs1403.tar.xz') as tf:
        c3, r3, _, _ = parse(io.TextIOWrapper(tf.extractfile('runs/P_' + ch + '.txt'), encoding='utf-8'))
    with tarfile.open(D + 'section-1325/runs/' + ARC[ch]) as tf:
        cR, rR, _, _ = parse(io.TextIOWrapper(tf.extractfile('runs/R_' + ch + '.txt'), encoding='utf-8'))
    i3 = {x: i for i, x in enumerate(c3)}; iR = {x: i for i, x in enumerate(cR)}
    n = min(len(r1), len(r3), len(rR)); print('==', ch, 'rows', len(r1), len(r3), len(rR), 'cols same', c1 == c3)
    for k in range(10):
        a, b = k * n // 10, (k + 1) * n // 10
        av = lambda r, ix, c: sum(x[ix[c]] for x in r[a:b]) / (b - a)
        print('  win %d t %.3g  E19-R %+8.3f  E03-R %+8.3f  E19-E03 %+8.3f MHz   J19-J03 %+.2e' % (k, r1[b - 1][i1['t']],
              (av(r1, i1, 'E') - av(rR, iR, 'E')) * HA_MHZ, (av(r3, i3, 'E') - av(rR, iR, 'E')) * HA_MHZ,
              (av(r1, i1, 'E') - av(r3, i3, 'E')) * HA_MHZ, av(r1, i1, 'J_tot') - av(r3, i3, 'J_tot')))
