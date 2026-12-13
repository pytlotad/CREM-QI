#!/usr/bin/env python3
# Audit 1062: static n = 1 (889 + DUDT 1) vs dynamic n = 1 (1061 A4): field terms per cycle and drag balance.  See prereg1062.txt.
import os, tarfile
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out/runs')
HA_MHZ = 6.579683920502e9; HA_EV = 27.211386245988; CCM = 2.99792458e10
CH = ['H_F0', 'H_F1', 'P_pPs', 'P_oPs']
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
PFIX = {'H': 3000 * 5.6797e-9, 'P': 6000 * 1.4215e-9}   # jobs888
E1L = {'H_F0': -0.4997149468, 'H_F1': -0.4997148658, 'P_pPs': -0.2500008187, 'P_oPs': -0.2499908142}   # jobs888
def parse(lines):
    cyc = []; dat = []
    for l in lines:
        if l.startswith('# 1061 CYC'): cyc.append([float(x) for x in l.split()[3:]])
        elif l.strip() and not l.startswith('#'): dat.append([float(x) for x in l.split()])
    return cyc, dat
def rates(cyc):
    T = [r[1] for r in cyc]; rr = cyc[1:]; dur = [T[i] - T[i - 1] for i in range(1, len(T))]
    sel = list(range(len(rr) - len(rr) // 5, len(rr))); tt = sum(dur[i] for i in sel); pc = tt / len(sel)
    m = {k: sum(rr[i][j] for i in sel) / tt for k, j in (('M', 2), ('W', 3), ('J', 4), ('G', 5), ('P', 6), ('Wfull', 7))}
    return m, pc, len(sel)
def l20(dat, j): k = len(dat) // 5; return sum(r[j] for r in dat[-k:]) / k
t61 = tarfile.open(os.path.join(D, '../section-1061/runs/runs1061.tar.xz')); t89 = tarfile.open(os.path.join(D, '../section-889/runs/runs889.tar.xz'))
out = []; P = out.append
P('# 1062: static n = 1 (889 + DUDT 1) vs dynamic n = 1 (1061 A4); window: last 20 % of cycles')
nk = ns = nc = 0
for c in CH:
    st = open(os.path.join(O, '%s_n1.txt' % c)).read().splitlines()
    arch = [l for l in t89.extractfile('runs/%s_n1.txt' % c).read().decode().splitlines() if not l.startswith('#')]
    same = [l for l in st if not l.startswith('#')] == arch; nk += same
    cs, ds = parse(st); cd, dd = parse(t61.extractfile('runs/A4_%s.txt' % c).read().decode().splitlines())
    ms, pcs, ns_ = rates(cs); md, pcd, nd_ = rates(cd)
    okS = abs(ms['Wfull']) < 0.1 * abs(md['Wfull']); ns += okS
    rel = {k: abs(ms[k] * pcs - md[k] * pcd) / abs(md[k] * pcd) for k in ('P', 'W', 'G')}; okC = all(v < 0.01 for v in rel.values()); nc += okC
    P('%-6s data vs 889: %s' % (c, 'IDENT' if same else 'ROZNE'))
    P('       stat: cycles %d T %.4f  per cycle MHz: P %+.3f W %+.3f G %+.3f Wfull %+.4f  (Wfull rate %+.4e Ha/t)' % (ns_, pcs, *(ms[k] * pcs * HA_MHZ for k in ('P', 'W', 'G', 'Wfull')), ms['Wfull']))
    P('       dyn : cycles %d T %.4f  per cycle MHz: P %+.3f W %+.3f G %+.3f Wfull %+.4f  (Wfull rate %+.4e Ha/t)' % (nd_, pcd, *(md[k] * pcd * HA_MHZ for k in ('P', 'W', 'G', 'Wfull')), md['Wfull']))
    P('       H1062s |Wfull_s/Wfull_d| %.4f %s ; H1062c rel P %.2e W %.2e G %.2e %s' % (abs(ms['Wfull'] / md['Wfull']), 'TAK' if okS else 'NIE', rel['P'], rel['W'], rel['G'], 'TAK' if okC else 'NIE'))
    sp = c[0]; E2L = -MU[sp] / 8
    dE = l20(dd, 6) - l20(ds, 6); pred = (E2L - E1L[c]) * md['Wfull'] / (4 * PFIX[sp])
    P('       H1062b dE1 obs %+.4e Ha (%+.1f MHz, %.3f cm, %.4f ueV)  drag-balance %+.4e  obs/pred %.4f' % (dE, dE * HA_MHZ, CCM / (abs(dE) * HA_MHZ * 1e6), dE * HA_EV * 1e6, pred, dE / pred))
P('H1062k: %d/4 -> %s' % (nk, 'TAK' if nk == 4 else 'NIE'))
P('H1062s (GLOWNA S): %d/4 -> %s' % (ns, 'TAK' if ns == 4 else 'NIE'))
P('H1062c (GLOWNA C): %d/4 -> %s' % (nc, 'TAK' if nc == 4 else 'NIE'))
print('\n'.join(out))
