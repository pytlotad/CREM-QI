# Audit 914 POST HOC (after results, not rules): (a) linear step extrapolation delta(H -> 0) = 2 delta(H/2) - delta(H) vs LL 0;
# (b) is the orbit the same in b and H (J, L, E, D differences) -- energy readout lag vs dynamics; (c) columns that differ between spin channels.
import io, contextlib, os
__file__ = os.path.abspath('ana914.py')
with contextlib.redirect_stdout(io.StringIO()): exec(open('ana914.py').read().split('res = {}')[0])
for sp, ch in (('H', 'Z'), ('P', 'pPs')):
    pr(f"=== {sp} {ch} ===")
    for n, l2 in ST:
        b, h, l, s = (F[(v, sp, ch, n, l2)] for v in 'bHLS'); ex = 2 * h['d'] - b['d']
        pr(f"  ({n}, {l2}/2): delta b {b['d']:+.3f}, H/2 {h['d']:+.3f}, iloraz {b['d'] / h['d']:.3f}, H -> 0 {ex:+.3f} ueV | LL 0 {l['d']:+.3f}, SAVG 0 {s['d']:+.3f} ueV")
        pr(f"          H/2 - b: J {h['J'] - b['J']:+.2e}, L {h['L'] - b['L']:+.2e}, E {(h['E'] - b['E']) * M2E:+.3f} ueV, D {(h['D'] - b['D']) * M2E:+.3f} ueV, R_ref {(h['R'] - b['R']) * M2E:+.3f} ueV"
           f" | LL 0 - b: J {l['J'] - b['J']:+.2e}, L {l['L'] - b['L']:+.2e}, E {(l['E'] - b['E']) * M2E:+.3f} ueV, R_ref {(l['R'] - b['R']) * M2E:+.3f} ueV")
def cols(f): return [x.split() for x in open(os.path.join(O, f)).read().splitlines() if not x.startswith('#') and x.strip()]
hd = [x for x in open(os.path.join(O, 'V_b_H_Z_n1_L1.txt')) if x.startswith('# k t')][0].split()[1:]
for v in VARS:
    for a, b in (('H_Z', 'H_F0'), ('H_Z', 'H_F1'), ('P_pPs', 'P_oPs')):
        dif = set()
        for n, l2 in ST:
            for ra, rb in zip(cols(f"V_{v}_{a}_n{n}_L{l2}.txt"), cols(f"V_{v}_{b}_n{n}_L{l2}.txt")): dif |= {i for i, (x, y) in enumerate(zip(ra, rb)) if x != y}
        pr(f"  {v} {b} wobec {a}: rozne kolumny {[hd[i] for i in sorted(dif)]}")
