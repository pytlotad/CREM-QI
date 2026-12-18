# Audit 1127: hyperfine splittings F = 1 - F = 0 of 2P1/2 and 2S (variant (b): L 1, MS2 +1/2) from archived runs; rules H1127p, s.
# A11 / A24 / A26 = unpacked runs of 1111 / 1124 / 1126.  D (1112 reading) mean in 2e4 - 5e4 (sin^4).
import os, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__))
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('A11', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
A = {k: os.environ[k] for k in ('A11', 'A24', 'A26')}; pr = lambda t: print(t, flush=True); MHZ = 4.135667696e-3
P2, S2 = 59.22, 177.5568343   # Lundeen, Jessop, Pipkin PRL 34, 377 (1975): 59,22(14) MHz;  Kolachevsky et al. PRL 102, 213002 (2009): 177 556 834,3(6,7) Hz
def hfs(d, nm): v = {c: av(rd(os.path.join(d, f'{nm}_{c}.txt'), 1., 1), 'D', 2e4, 5e4) for c in ('F0', 'F1')}; return v['F1'] - v['F0'], v
def show(lab, h, ref): pr(f"{lab}: F1 - F0 = {h:+.3f} MHz = {h * MHZ:+.4f} ueV = {29979.2458 / abs(h):.3f} cm; pomiar {ref} MHz; odchylka {h - ref:+.3f} MHz ({(h - ref) / ref * 100:+.1f} %)")
hp11, v11 = hfs(A['A11'], 'N'); hp24, v24 = hfs(A['A24'], 'N'); hs, vs = hfs(A['A26'], 'S2P')
show('2P1/2 (1111 N: W 0,25, U0 2e-7, SRET 1)', hp11, P2); show('2P1/2 (1124 N: W 0,4, U0 2,5e-5, SRET 0)', hp24, P2); show('2S jako L 1, MS2 +1/2 (1126 S2P)', hs, S2)
pr(f"roznica HFS(2S) - HFS(2P1/2) (1124/1126): {hs - hp24:+.3f} MHz; z pomiarow {S2 - P2:+.3f} MHz")
H = {'p': all(abs(h - P2) <= .1 * P2 for h in (hp11, hp24)), 's': abs(hs - S2) <= .05 * S2}
for q in 'ps': pr(f"H1127{q}: {'TAK' if H[q] else 'NIE'}")
