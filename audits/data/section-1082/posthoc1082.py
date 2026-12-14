# Audit 1082 post hoc (not pre-registered): psi force cycle integrals (FEM: Wp work, Np torque, Ip radial impulse) on the circular n 3, L 3 orbit
# (B vs K, last 20 % of cycles) and on the elliptic 3D3/2 / circular 3D5/2 of 1081 (archive), + the n 2 circular / elliptic of 1065 (archive);
# J offset at lock; second-order energy shift of a steady radial force at fixed J: dE = F^2 r0^3 / 2.
import os, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); pr = lambda *a: print(*a, flush=True)
HA_MHZ = 6.579683920502e9; s2 = (137.0 / 137.035999177) ** 2; MHZ = lambda x: s2 * x * HA_MHZ
def tab(lines):
    cols = [l for l in lines if l.startswith('# k t')][0].split()[1:]; q = np.array([[float(x) for x in l.split()] for l in lines if not l.startswith('#') and l.strip()])
    return {c: q[:, i] for i, c in enumerate(cols)}
def show(lab, lines, n):
    c = tab(lines); m = len(c['t']); a = int(0.8 * m); T = np.diff(c['t'])[a - 1:].mean(); mu = 1836.15267343 / 1837.15267343
    F = c['Ip'][a:].mean() / T; r0 = n * n / mu
    pr(f"  {lab:34s} J - n {c['J_tot'][a:].mean() - n:+.3e} | <F_psi,r> {F:+.3e} | Wp/cykl {c['Wp'][a:].mean():+.3e} | Np/cykl {c['Np'][a:].mean():+.3e} | F^2 r0^3/2 {MHZ(F * F * r0 ** 3 / 2):+.3f} MHz | (mu/J^3) dJ {MHZ(mu / n ** 3 * (c['J_tot'][a:].mean() - n)):+.1f} MHz")
O = os.path.join(D, 'out', 'runs')
for v in ('B', 'K', 'Q', 'S'):
    for kt in ('k05', 'k10', 'k20'):
        p = os.path.join(O, f'{v}_P_F_H_F0_n3_L6_q10_{kt}.txt')
        if os.path.exists(p): show(f'1082 {v} F0 {kt}', open(p).read().splitlines(), 3)
for sec, names, n in (('1081', ('H5_P_F_H_F0_n3_L6_q10_k10', 'H3_P_F_H_F0_n3_L4_q10_k10'), 3), ('1065', ('H3_P_F_H_F0_n2_L4_q10_k10', 'H1_P_F_H_F0_n2_L2_q10_k10'), 2)):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as t:
        for nm in names: show(f'{sec} {nm[:2]} n{n} {nm.split("_")[6]}', t.extractfile(f'runs/{nm}.txt').read().decode().splitlines(), n)
