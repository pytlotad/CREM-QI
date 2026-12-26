# Audit 1362 (Z3): cost of a true 3D grid for psi and chi in local1325 (formulas of lines 192, 231, 236-237: BOX, NG, kernel KR) vs the 2D grid, and the
# plane precession angle (904: H n = 1, 60 deg: 5.926e-5 / a.u.; o-Ps 3.056e-5 / a.u.) over the run length, the capture time and the field memory 1/GAM.
# python3 -B z3_1362.py -> out/z3_1362.txt
import math, os
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t)
for name, M1, M2, gam, tend, tcap, om in (('wodor', 1836.15267343, 1.0, 7.559e-9, 150000, 0.05 / 1e-6, 5.926e-5), ('Ps', 1.0, 1.0, 3.781558e-9, 60000, 0.05 / 4e-6, 3.056e-5)):
    mu = M1 * M2 / (M1 + M2); W = 0.5 / mu; DX = W / 5
    for N0, E0 in ((1.0, 0.0), (0.95, 0.8660254038)):
        A0 = N0 * N0 / mu; BOX = math.ceil(A0 * (1 + E0) + max(3.0, 3 * W + 1)); NG = round(2 * BOX / DX) + 1; KR = math.ceil(3 * W / DX) + 1
        k2 = sum(1 for i in range(-KR, KR + 1) for j in range(-KR, KR + 1) if (i * i + j * j) * DX * DX <= (3 * W + DX) ** 2)
        k3 = sum(1 for i in range(-KR, KR + 1) for j in range(-KR, KR + 1) for k in range(-KR, KR + 1) if (i * i + j * j + k * k) * DX * DX <= (3 * W + DX) ** 2)
        m2, m3 = 2 * 16 * NG ** 2, 2 * 16 * NG ** 3
        P(f'{name:6s} N0 {N0} E0 {E0:.3f}: W {W:.4f} DX {DX:.5f} BOX {BOX} NG {NG}; komorki 2D {NG**2} / 3D {NG**3}; pamiec dwoch pol 2D {m2/1e6:.3f} MB / 3D {m3/1e6:.1f} MB; '
          f'komorki jadra 2D {k2} / 3D {k3} (x {k3/k2:.1f})')
    P(f'{name:6s} precesja plaszczyzny {om:.3e} rad / j.a. (904): w czasie biegu (TEND {tend}) {om*tend:.2f} rad, w czasie wychwytu (t U0 ok. 0,05: {tcap:.0f} j.a.) '
      f'{om*tcap:.2f} rad, w pamieci pola 1/GAM {1/gam:.3e} j.a.: {om/gam:.0f} rad')
open(os.path.join(DD, 'out', 'z3_1362.txt'), 'w').write('\n'.join(OUT) + '\n')
