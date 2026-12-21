# Audit 1203: level D intercept R0 (Ha, C = 137, k -> 0) of the Ps (2, 1/2) series of 923 at H = 0.005 (archive), 0.0025, 0.00125,
# per channel p-Ps / o-Ps, against Sommerfeld(mu) + Barker-Glover (as ana1202).  Series machinery: ../section-964/ana964.py (as ana965).
import os, sys, tarfile, numpy as np, mpmath as mp
D = D1203 = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
__file__ = os.path.join(D, '..', 'section-964', 'ana964.py'); exec(open(__file__).read().split('pr("=== H964b')[0]); D = D1203   # 1203: exec of ana964 overwrites D
mp.mp.dps = 40; C = mp.mpf(137); MU = mp.mpf(1) / 2; M = mp.mpf(2); n = 2; HA = 6579683920.502; S2 = (137 / 137.035999177) ** 2
def somm(L): a = 1 / C; return MU * C**2 * ((1 + a**2 / (n - L + mp.sqrt(L**2 - a**2))**2) ** mp.mpf(-0.5) - 1) + MU / (2 * n**2)
TS = somm(mp.mpf(1) / 2) - MU**2 / (8 * M * n**4) / C**2
P(f'cel S (2, 1/2) {float(TS):+.9e} Ha')
ARX = {}
with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', 'runs923_2.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt') and '_n2_L1_q10_' in b and b.startswith('P_P_P_'): ARX[b[:-4]] = tf.extractfile(m).read()
RD = os.environ.get('RUND', os.path.join(D, 'out', 'runs'))
def get(nm):
    if nm.startswith('H_'): return ARX.get(nm[2:])
    f = os.path.join(RD, nm + '.txt'); return open(f, 'rb').read() if os.path.exists(f) else None
HS = (('H_', 0.005), ('H2_', 0.0025), ('H4_', 0.00125)); res = {}
for ch in ('pPs', 'oPs'):
    P(f'== kanal {ch} ==')
    for pre, h in HS:
        nms = [f'{pre}P_P_P_{ch}_n2_L1_q10_{k}' for k in KS]
        if any(get(x) is None for x in nms): P(f'  H {h}: BRAK biegow'); continue
        g = series(get, nms, 2, 0.5, VS); r0 = np.polyfit(VS, [r['D'] for r in g['rs']], 1)[1]; res[(ch, h)] = r0
        P(f'  H {h:.5f}: R0 {r0:+.9e} Ha, R0 / cel {r0 / float(TS):.5f}, R0 - cel {(r0 - float(TS)) * HA * S2:+9.3f} MHz, D(k) ' + ' '.join(f"{r['D']:+.6e}" for r in g['rs']))
    if all((ch, h) in res for _, h in HS):
        a, b, c = (res[(ch, h)] for _, h in HS); d0 = a - float(TS); dz = c - a
        P(f'  zmiana H -> H/4: {dz * HA * S2:+.3f} MHz = {dz / d0:+.4f} niedoboru przy H ({d0 * HA * S2:+.3f} MHz)')
        if (b - c) != 0 and (a - b) / (b - c) > 0:
            p = np.log2((a - b) / (b - c)); ext = c - (b - c) / (2**p - 1)
            P(f'  rzad zbieznosci p {p:.3f}, Richardson H -> 0: R0 {ext:+.9e} Ha, R0 / cel {ext / float(TS):.5f}, R0 - cel {(ext - float(TS)) * HA * S2:+.3f} MHz')
        else: P(f'  brak monotonicznej zbieznosci (roznice {(a - b) * HA * S2:+.3f}, {(b - c) * HA * S2:+.3f} MHz)')
        P(f'  H1203z {ch}: ' + ('TAK' if abs(dz / d0) < 0.05 else 'NIE') + f' (|zmiana| / |niedobor| {abs(dz / d0):.4f}, prog 0,05)')
        P(f'  H1203r {ch}: ' + ('TAK' if 0.855 <= c / float(TS) <= 0.865 else 'NIE') + f' (R0 / cel przy H/4 {c / float(TS):.5f}, okno 0,855-0,865)')
if all(('pPs', h) in res and ('oPs', h) in res for _, h in HS):
    P('== H1203k: kanaly ==')
    for _, h in HS: P(f'  H {h:.5f}: o-Ps - p-Ps {(res[("oPs", h)] - res[("pPs", h)]) * HA * S2:+.4f} MHz')
os.makedirs(os.path.join(D, 'out'), exist_ok=True); open(os.path.join(D, 'out', 'ana1203.txt'), 'w').write('\n'.join(OUT) + '\n')
