# Audit 922 POST HOC (after the results): x_chi, L - 1/2, J_p - n limits kappa -> 0 (linear in k) and then q -> 0 (linear), 922 (CHIR 1) vs archive 920
# (same lines without the return); hydrogen 1S and 2S, Ps report.  Print only.
import os, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs')
KV = {'k05': .5, 'k10': 1., 'k20': 2., 'k40': 4., 'k80': 8.}
def info(lines, n):
    cols = None; R = []; ms = {}
    for l in lines:
        if isinstance(l, bytes): l = l.decode()
        if l.startswith('# 871'): t = l.split()[2:]; ms = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif l.startswith('# k t'): cols = l.split()[1:]
        elif l.strip() and not l.startswith('#'): R.append([float(x) for x in l.split()])
    q = np.array(R); c = {k: q[:, i] for i, k in enumerate(cols)}; i0 = int(.8 * len(q)); dr = c['dpr'][i0:]
    return dict(x=(dr - np.round(dr.mean())).mean(), L=c['L'][i0:].mean() - .5, J=c['dps'][i0:].mean() - n)
def key(nm):
    t = nm.split('_'); return t[2], t[3], int(t[4][1:]), int(t[6][1:]), t[7]
A = {}
for f in os.listdir(O):
    if f.startswith('P_') and f.endswith('.txt'): k = key(f[:-4]); A[('922',) + k] = info(open(os.path.join(O, f)), k[2])
with tarfile.open(os.path.join(D, '..', 'section-920', 'runs', 'runs920.tar.xz'), 'r|xz') as tf:
    for m in tf:
        nm = os.path.basename(m.name)[:-4]
        if m.name.endswith('.txt') and nm.startswith('P_'): k = key(nm); A[('920',) + k] = info(tf.extractfile(m).readlines(), k[2])
pr = lambda *a: print(*a, flush=True)
pr("=== POST HOC: granice kappa -> 0 (liniowo po k) przy q 10 / 30 / 100 i q -> 0 (liniowo): x_chi, L - 1/2, x_psi = dps - n; 920 (bez zwrotu) wobec 922 (CHIR) ===")
for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('pPs', 'oPs'))):
    for ch in chs:
        for n, kts in ((1, ('k05', 'k10', 'k20')), (2, ('k20', 'k40', 'k80'))):
            for a in ('920', '922'):
                out = []
                for v in ('x', 'L', 'J'):
                    z = [np.polyfit([KV[k] for k in kts], [A[(a, sp, ch, n, q, k)][v] for k in kts], 1)[1] for q in (10, 30, 100) if all((a, sp, ch, n, q, k) in A for k in kts)]
                    if len(z) == 3: out.append(f"{v} " + '/'.join(f"{x:+.2e}" for x in z) + f" -> q0 {np.polyfit((10, 30, 100), z, 1)[1]:+.2e}")
                pr(f"  {a} {sp} {ch:3s} n{n}: " + ' | '.join(out))
