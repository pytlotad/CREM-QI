# Audit 1358 (offline): coherence of the chi field by the phase per revolution (dpr) instead of cch, for every run used in 1354-1357 and archive 1164.
# Per run, last 20 % of cycles: dpr, Jr (raw radial action column), nT (turning points), cch; distance of dpr to the nearest integer d; predicted
# dpr_pred = Jr - nT/4 + (MS2 if SPHI 1 else 0) (1354 arithmetic: Maslov -pi/2 per turning point, electron spinor phase MS2 2 pi per revolution).
# Rules D1-D3 (prereg1358.txt).  python3 -B ana1358.py -> out/ana1358.txt.  ENV: NOWRITE.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
SRC = [('section-1347/runs/runs1347.tar.xz', r'G10_(H_F[01]|Ps_[op])\.txt$', 'kolo'), ('section-1338/runs/runs1338.tar.xz', r'L95_H_F[01]_u10\.txt$', 'kolo'),
       ('section-1335/runs/runs1335_Ps.tar.xz', r'L95_Ps_[op]\.txt$', 'kolo'), ('section-1355/runs/runs1355.tar.xz', r'[SC]_Mu_F[01]\.txt$', 'kolo'),
       ('section-1356/runs/runs1356.tar.xz', r'TM_[op]\.txt$', 'kolo'), ('section-1164/runs/runs1164.tar.xz', r'M[NP]_F[01]\.txt$', 'n2'),
       ('section-1357/runs/runs1357.tar.xz', r'E_(H_F[01]|Ps_[op])\.txt$', 'Langer')]
ROWS = []
P('archiwum            bieg              SPHI  MS2   Jr        nT    dpr        pred       |dpr-pred| d(mod 1) cch     wg dpr      wg cch')
for tp, pat, grp in SRC:
    with tarfile.open(os.path.join(DD, '..', tp)) as tf:
        for m in sorted(tf.getmembers(), key=lambda x: x.name):
            n = os.path.basename(m.name)
            if not re.search(pat, n): continue
            ls = tf.extractfile(m).read().decode().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
            sphi = any(l.startswith('# 1065 SPHI 1') for l in ls); ms2 = float(re.search(r' MS2 (\S+)', [l for l in ls if l.startswith('# 871 ')][0]).group(1))
            a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]; k0 = int(0.8 * len(a))
            jr, nt, dpr, cch = (float(np.mean(c(h)[k0:])) for h in ('Jr', 'nT', 'dpr', 'cch'))
            pred = jr - nt / 4 + (ms2 if sphi else 0.0); dd = abs(dpr - round(dpr)); ok = dd <= 0.05
            ROWS.append((tp.split('/')[0], n, grp, sphi, dpr, pred, dd, cch, ok, cch >= 0.8))
            P(f'{tp.split("/")[0]:19s} {n:17s} {int(sphi)}    {ms2:+.1f}  {jr:+.5f}  {nt:.2f}  {dpr:+.6f}  {pred:+.6f}  {abs(dpr - pred):.6f}   {dd:.5f}  {cch:.4f}  '
              f'{"spojne" if ok else "niespojne":10s}  {"spojne" if cch >= 0.8 else "niespojne"}')
d1 = all(r[8] == r[9] for r in ROWS if r[2] in ('kolo', 'n2'))
d2 = all(abs(r[4] - r[5]) <= 0.01 for r in ROWS)
d3 = all(r[8] == (not r[3]) for r in ROWS if r[2] == 'Langer')
P(f'biegi: {len(ROWS)} (kolo {sum(r[2] == "kolo" for r in ROWS)}, n 2 {sum(r[2] == "n2" for r in ROWS)}, Langer {sum(r[2] == "Langer" for r in ROWS)})')
P(f'D1 (GLOWNA): {"TAK" if d1 else "NIE"} (kolo i archiwum n = 2: klasyfikacja wg dpr (d <= 0,05) = wg cch (>= 0,8) w kazdym biegu)')
P(f'D2: {"TAK" if d2 else "NIE"} (kazdy bieg: |dpr - (Jr - nT/4 + MS2 [SPHI])| <= 0,01)')
P(f'D3: {"TAK" if d3 else "NIE"} (torus Langera 1357: wg dpr Ps spojne, wodor z SPHI niespojne)')
P('kanaly: wodor F = 0 / F = 1, muonium F = 0 / F = 1, Ps o / p, mionium o / p -- kazdy wiersz osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1358.txt'), 'w').write('\n'.join(OUT) + '\n')
