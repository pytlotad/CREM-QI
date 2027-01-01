# Audit 1422 (offline): hydrogen L drift on the Langer ellipse (1421) against the chi coherence rule of 1358:
# dpr = Jr - nT/4 + (MS2 if SPHI 1 else 0), coherence d = |dpr - round(dpr)| <= 0.05.  Verdicts G1-G4 as in prereg1422.txt.
import tarfile, io
D = '/home/teddy/Projekty/CREM-QI/audits/data/'
def parse(f):
    cols = None; rows = []; sphi = 0; ms2 = None; end = stop = False
    for l in f:
        if l.startswith('# k t '): cols = l.split()[1:]; continue
        if l.startswith('# END'): end = True
        if l.startswith('# STOP'): stop = True
        if l.startswith('# 1065 SPHI'): sphi = int(l.split()[3])
        if l.startswith('# 871 '):
            p = l.split(); ms2 = float(p[p.index('MS2') + 1])
        if l.startswith('#'): continue
        p = l.split()
        if cols and len(p) == len(cols): rows.append([float(x) for x in p])
    return {c: i for i, c in enumerate(cols)}, rows, sphi, ms2, end, stop
def arc(path, member):
    with tarfile.open(D + path) as tf: return parse(io.TextIOWrapper(tf.extractfile(member), encoding='utf-8'))
def windows(ix, rows, sphi, ms2):
    n = len(rows); out = []
    for w in range(10):
        ws = rows[w * n // 10:(w + 1) * n // 10]
        m = lambda c: sum(x[ix[c]] for x in ws) / len(ws)
        jr, nt, dpr, L, t0, t1 = m('Jr'), m('nT'), m('dpr'), m('L'), ws[0][ix['t']], ws[-1][ix['t']]
        pred = jr - nt / 4 + (ms2 if sphi else 0.0)
        out.append(dict(jr=jr, nt=nt, dpr=dpr, pred=pred, L=L, d=abs(dpr - round(dpr)), t0=t0, t1=t1))
    return out
P = print
RUNS = [('wodor F = 0', 'R', 'section-1421/runs/runs1421.tar.xz', 'runs/R_H_F0.txt'),
        ('wodor F = 0', 'P', 'section-1421/runs/runs1421.tar.xz', 'runs/P_H_F0.txt'),
        ('wodor F = 1', 'R', 'section-1421/runs/runs1421.tar.xz', 'runs/R_H_F1.txt'),
        ('wodor F = 1', 'P', 'section-1421/runs/runs1421.tar.xz', 'runs/P_H_F1.txt'),
        ('p-Ps', 'R', 'section-1325/runs/runs1325_Ps.tar.xz', 'runs/R_Ps_p.txt'),
        ('p-Ps', 'P', 'section-1419/runs/runs1419.tar.xz', 'runs/P_Ps_p.txt'),
        ('o-Ps', 'R', 'section-1325/runs/runs1325_Ps.tar.xz', 'runs/R_Ps_o.txt'),
        ('o-Ps', 'P', 'section-1419/runs/runs1419.tar.xz', 'runs/P_Ps_o.txt')]
g1 = g2 = g3 = g4 = True
for ch, pr, path, mem in RUNS:
    ix, rows, sphi, ms2, end, stop = arc(path, mem)
    W = windows(ix, rows, sphi, ms2)
    P('== %s %s (%s)  SPHI %d MS2 %+.1f  obiegi %d  END %s STOP %s' % (ch, pr, mem.split('/')[1], sphi, ms2, len(rows), end, stop))
    P('  okno  t0-t1            L         Jr        nT     dpr        pred       |dpr-pred|  d(mod 1)  Jr+L-1')
    for k, w in enumerate(W):
        P('  %2d  %8.0f-%8.0f  %.5f  %+.5f  %.3f  %+.6f  %+.6f  %.6f    %.5f   %+.2e' % (
            k + 1, w['t0'], w['t1'], w['L'], w['jr'], w['nt'], w['dpr'], w['pred'], abs(w['dpr'] - w['pred']), w['d'], w['jr'] + w['L'] - 1))
    if ch.startswith('wodor'):
        g1 &= all(abs(w['dpr'] - w['pred']) <= 0.01 for w in W)
        g2 &= all(w['d'] >= 0.05 for w in W)
        g3 &= all(abs(w['jr'] + w['L'] - 1) <= 1e-3 for w in W)
        a, b = W[8], W[9]; tm = lambda w: (w['t0'] + w['t1']) / 2
        rate = (b['L'] - a['L']) / (tm(b) - tm(a))
        P('  raport: dL/dt okna 9-10 %.3e / j.a.; liniowo do L = 1 jeszcze %.3e j.a.' % (rate, (1 - b['L']) / rate))
    else:
        w = W[-1]; g4 &= abs(w['dpr'] - w['pred']) <= 0.01 and w['d'] <= 0.05
P('G1 (GLOWNA) %s; G2 %s; G3 %s; G4 (kontrola Ps) %s' % tuple('TAK' if g else 'NIE' for g in (g1, g2, g3, g4)))
