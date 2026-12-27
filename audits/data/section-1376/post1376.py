# Audit 1376, PO FAKCIE (nie werdykt): (1) G2 / G3 statistics without the runs whose capture came too late for the window (ok False);
# (2) growth of the PHI0 - B difference in L per cycle (rounding seed vs symmetry break), e-folding length in cycles from cycles 300..3000.
# python3 -B post1376.py -> out/post1376.txt.  ENV: RUNS1376 (dir or .tar.xz).
import os, re, math, numpy as np
os.environ['NOWRITE'] = '1'; import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ana1376.py')).read())
OUT2 = []
def Q(t): OUT2.append(t); print(t, flush=True)
for ch in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'):
    ms = [RES[ch][k] for k in sorted(RES[ch]) if k.startswith('M') and RES[ch][k]['ok']]; bad = [k for k in sorted(RES[ch]) if not RES[ch][k]['ok']]
    uD = [s['uD'] for s in ms]; w = [s['w'] for s in ms]; (Du, pu), (Dw, pw) = ksp(uD), ksp(w)
    Q(f'{ch}: bez biegow ok False {bad}: n {len(ms)} uD KS {Du:.3f} p {pu:.4f} R {rayl(uD):.3f} srednia {cmean(uD):.4f} | w KS {Dw:.3f} p {pw:.3f} R {rayl(w):.3f}')
    b = RES[ch]['B']
    for t in sorted(k for k in RES[ch] if k.startswith('P')):
        s = RES[ch][t]; m = min(len(s['Lk']), len(b['Lk'])); d = np.abs(s['Lk'][:m] - b['Lk'][:m])
        first = int(np.argmax(d > 0)) if (d > 0).any() else -1; k1, k2 = 300, min(3000, m - 1)
        ef = (k2 - k1) / math.log(max(d[k2], 1e-300) / max(d[k1], 1e-300)) if d[k1] > 0 and d[k2] > d[k1] else float('nan')
        Q(f'   {t}: |dL| pierwszy niezerowy cykl {first}; cykl 10 {d[10]:.1e}, 100 {d[100]:.1e}, 1000 {d[1000]:.1e}, {k2} {d[k2]:.1e}, max {d.max():.1e}; e-krotnosc {ef:.0f} cykli (300..{k2})')
open(os.path.join(DD, 'out', 'post1376.txt'), 'w').write('\n'.join(OUT2) + '\n')
