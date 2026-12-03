# Audit 914 (decomposition of the free-orbit deviation, KAPPA 0, KAPR 0): job list (no trailing spaces).  Base = 913 q 0 with TEND 3e4;
# (KAPR -0 written exactly as 913 q 0.)  Variants b (base), L (LL 0), S (SAVG 0), X (XRET 0), H (H 0.0025), C (C 274).  Program ../section-904/local904.cpp, D3 0.
import math
PS = 'M1=1 G1=2.00231930436'
MS = {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}
VAR = {'b': {}, 'L': {'LL': '0'}, 'S': {'SAVG': '0'}, 'X': {'XRET': '0'}, 'H': {'H': '0.0025'}, 'C': {'C': '274'}}
L = []
def job(var, sp, ch, n, l2):
    w = 2.0 if sp == 'H' else 4.0; ms = MS[ch]; e = math.sqrt(1 - (l2 / 2) ** 2 / n ** 2)
    kv = dict(MODE='1', EFIX='1', CANON='1', DIAG='1', XRET='1', LL='1', SRET='1', SAVG='1', CLOCK='3', OMEGA='0', C='137', N0=f"{n:.2f}", E0=f"{e:.10f}",
              W=f"{w}", DX=f"{w / 5:.4f}", TEND='30000', RR='0', GBAL='0', RCUT=f"{0.05 if sp == 'H' else 0.1}", MS1=f"{ms[0]}", MS2=f"{ms[1]}",
              KAPPA='0', RCLK='1', MAS='1', CHIP='1', KAPR=f"{0 * -2e-7:.9e}")
    kv.update(VAR[var]); ex = ' H=' + kv.pop('H') if 'H' in kv else ''
    L.append(' '.join(f"V_{var}_{sp}_{ch}_n{n}_L{l2} {PS if sp == 'P' else ''} {' '.join(f'{k}={v}' for k, v in kv.items())}{ex}".split()))
for var in ('H', 'b', 'L', 'S', 'X', 'C'):
    for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('pPs', 'oPs'))):
        for ch in chs:
            for n, l2 in ((1, 1), (2, 1), (2, 3)): job(var, sp, ch, n, l2)
print('\n'.join(L))
