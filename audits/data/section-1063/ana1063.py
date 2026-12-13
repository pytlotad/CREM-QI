#!/usr/bin/env python3
# Audit 1063: drag off at DOFF 90000 on the dynamic n = 1 lock (888 A4 + DUDT 1).  See prereg1063.txt.
import os, re, tarfile
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out/runs')
HA_MHZ = 6.579683920502e9; HA_EV = 27.211386245988; CCM = 2.99792458e10
CH = ['H_F0', 'H_F1', 'P_pPs', 'P_oPs']
def parse(lines):
    cyc = []; dat = []
    for l in lines:
        if l.startswith('# 1061 CYC'): cyc.append([float(x) for x in l.split()[3:]])
        elif l.strip() and not l.startswith('#'): dat.append(l)
    return cyc, dat
def num(dat): return [[float(x) for x in l.split()] for l in dat]
def l20(rows, j): k = len(rows) // 5; return sum(r[j] for r in rows[-k:]) / k
def percyc(cyc, a, b):   # mean per cycle (Ha) of cycles ending in [a, b)
    s = [r for r in cyc if a <= r[1] < b]; n = len(s)
    return n, {k: sum(r[j] for r in s) / n for k, j in (('W', 3), ('G', 5), ('P', 6), ('Wfull', 7))}
def percyc_l20(cyc):
    rr = cyc[1:]; s = rr[len(rr) - len(rr) // 5:]; n = len(s)
    return {k: sum(r[j] for r in s) / n for k, j in (('W', 3), ('G', 5), ('P', 6), ('Wfull', 7))}
t61 = tarfile.open(os.path.join(D, '../section-1061/runs/runs1061.tar.xz')); t62 = tarfile.open(os.path.join(D, '../section-1062/runs/runs1062.tar.xz'))
t88 = tarfile.open(os.path.join(D, '../section-888/runs/runs888.tar.xz')); t89 = tarfile.open(os.path.join(D, '../section-889/runs/runs889.tar.xz'))
lg = open(os.path.join(D, 'out/all1063.log')).read()
out = []; P = out.append
P('# 1063: drag off at t = 90000; window [130000, 150000]')
c2 = 'C2 IDENT' in lg; P('control C2 (no DOFF) local1063 vs local1061: %s' % ('IDENT' if c2 else 'ROZNE'))
nk = nr = nf = 0
for c in CH:
    lines = open(os.path.join(O, 'A4_%s.txt' % c)).read().splitlines(); cyc, dat = parse(lines); rows = num(dat)
    a61 = [l for l in t61.extractfile('runs/A4_%s.txt' % c).read().decode().splitlines() if l.strip() and not l.startswith('#')]
    pre = [l for l, r in zip(dat, rows) if r[1] < 90000]; ref = [l for l in a61 if float(l.split()[1]) < 90000]
    same = pre == ref; nk += same
    E1s = l20(num([l for l in t89.extractfile('runs/%s_n1.txt' % c).read().decode().splitlines() if l.strip() and not l.startswith('#')]), 6)
    E1d = l20(num([l for l in t88.extractfile('runs/A4_%s.txt' % c).read().decode().splitlines() if l.strip() and not l.startswith('#')]), 6)
    w = [r for r in rows if 130000 <= r[1] <= 150000]; E1w = sum(r[6] for r in w) / len(w)
    q = abs(E1w - E1s) / abs(E1d - E1s); okR = q < 0.1; nr += okR
    cs, _ = parse(t62.extractfile('runs/%s_n1.txt' % c).read().decode().splitlines()); st = percyc_l20(cs)
    n, pw = percyc(cyc, 130000, 150001)
    fr = {k: abs(pw[k] - st[k]) / abs(st[k]) for k in ('P', 'W')}; okF = all(v < 0.05 for v in fr.values()); nf += okF
    P('%-6s data t < 90000 vs 1061 A4: %s (%d lines)' % (c, 'IDENT' if same else 'ROZNE', len(pre)))
    P('       E1 stat %.10f dyn(888) %.10f window %.10f  (window - stat) %+.4e Ha (%+.1f MHz, %.4f ueV)  ratio %.4f  H1063r %s' % (
        E1s, E1d, E1w, E1w - E1s, (E1w - E1s) * HA_MHZ, (E1w - E1s) * HA_EV * 1e6, q, 'TAK' if okR else 'NIE'))
    P('       per cycle MHz window (%d cyc): P %+.3f W %+.3f G %+.3f Wfull %+.4f | stat P %+.3f W %+.3f G %+.3f | dev P %.4f W %.4f  H1063f %s' % (
        n, *(pw[k] * HA_MHZ for k in ('P', 'W', 'G', 'Wfull')), *(st[k] * HA_MHZ for k in ('P', 'W', 'G')), fr['P'], fr['W'], 'TAK' if okF else 'NIE'))
    P('       trace (t-bin: E - E1stat [Ha], per cycle MHz P W Wfull, Ef):')
    for a in range(85000, 150000, 5000):
        ww = [r for r in rows if a <= r[1] < a + 5000]
        if not ww: continue
        n2, pp = percyc(cyc, a, a + 5000)
        P('         %6d-%6d  %+.4e  P %+9.3f W %+9.3f Wfull %+8.4f  Ef %+.4e' % (a, a + 5000, sum(r[6] for r in ww) / len(ww) - E1s, pp['P'] * HA_MHZ, pp['W'] * HA_MHZ, pp['Wfull'] * HA_MHZ, ww[-1][15]))
P('H1063k: %s' % ('TAK' if c2 and nk == 4 else 'NIE'))
P('H1063r (GLOWNA R): %d/4 -> %s' % (nr, 'TAK' if nr == 4 else 'NIE'))
P('H1063f (GLOWNA F): %d/4 -> %s' % (nf, 'TAK' if nf == 4 else 'NIE'))
print('\n'.join(out))
