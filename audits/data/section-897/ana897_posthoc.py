# Audit 897 POST HOC (after results; not a rule): direction and rate of the L drift towards the arm's target set, time to reach it,
# kappa scaling of the rate (E arm).  Rate = drift L / (0.2 x run length) (drift: mean 90-100 % minus 70-80 % of cycles).  Reads out/runs via ana897.summ.
import os, sys, math, glob, contextlib, io, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
with contextlib.redirect_stdout(io.StringIO()): import ana897 as A
R = A.R; pr = lambda *a: print(*a, flush=True)
def tgt(r):   # nearest target strictly different from the current L, in the arm's set (A, T, E: l + 1/2; B: l + 1)
    T = A.targets(r['mas'], r['n']); return min(T, key=lambda x: abs(x - r['Lk']))
pr("=== kierunek dryfu L wobec najblizszego celu (biegi z e >= 0,3; kolowe bez punktow zwrotnych) ===")
for arm in ('A', 'B', 'T', 'E'):
    rs = [r for r in R.values() if r['arm'] == arm and r['ok'] and r['et'] != 'e0']; good = 0; tt = []
    for r in rs:
        Lt = tgt(r); rate = r['drL'] / (0.2 * r['tend']); ok = rate * (Lt - r['Lk']) > 0; good += ok
        if ok: tt.append(abs(Lt - r['Lk']) / abs(rate))
    pr(f"  {arm}: ku celowi {good}/{len(rs)}; czas dojscia (liniowo) mediana {np.median(tt) if tt else float('nan'):.2e}, zakres {min(tt) if tt else 0:.1e} - {max(tt) if tt else 0:.1e} j.a.")
    for r in sorted(rs, key=lambda r: (r['sp'], r['ch'], r['n'], r['et'], r['k'])):
        Lt = tgt(r); rate = r['drL'] / (0.2 * r['tend'])
        pr(f"     {r['name']:22s} L_k {r['Lk']:.5f} cel {Lt:.1f} tempo {rate:+.2e} /j.a. {'ku' if rate * (Lt - r['Lk']) > 0 else 'OD'}  J_phi-n {r['Jk'] - r['n']:+.1e} dryf J {r['drJ']:+.1e}")
pr("=== skala tempa z kappa (E: k 0,5 / 1 / 2, Z) ===")
for sp in ('H', 'P'):
    for n in (1, 2):
        for e in A.ES[1:]:
            rs = [R.get(f"E_{sp}_Z_n{n}_{e}_k05"), R.get(f"A_{sp}_Z_n{n}_{e}"), R.get(f"E_{sp}_Z_n{n}_{e}_k20")]
            if any(r is None or not r['ok'] for r in rs): continue
            v = [r['drL'] / (0.2 * r['tend']) for r in rs]; pr(f"  {sp} n{n} {e}: tempo {', '.join(f'{x:+.2e}' for x in v)}  stosunek do k 1: {v[0] / v[1]:.2f} / {v[2] / v[1]:.2f}")
pr("=== raport: linia kolowa n = 1 -> kolowa n = 2 (ramie A, e 0, zablokowane L = n; stan koncowy nie jest 2S) ===")
LN = {}
for sp in ('H', 'P'):
    for ch in A.CHS[sp]:
        a, b = R[f"A_{sp}_{ch}_n1_e0"], R[f"A_{sp}_{ch}_n2_e0"]
        if not (a['ok'] and b['ok']): continue
        e = b['Ek'] - a['Ek']; m = e * A.HA_MHZ; ref = A.REF[sp]; LN[(sp, ch)] = m
        pr(f"  {sp} {ch:3s} (blokady {'T' if a['lock'] else '-'}{'T' if b['lock'] else '-'}): {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * A.HA_EV:.6f} eV, wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / A.HA_MHZ * A.HA_EV * 1e6:+.1f} ueV")
if ('H', 'F0') in LN: pr(f"  wodor F=1 - F=0 {LN[('H', 'F1')] - LN[('H', 'F0')]:+.1f} MHz (pomiar -1242,85)")
if ('P', 'pPs') in LN: pr(f"  Ps o-Ps - p-Ps {LN[('P', 'oPs')] - LN[('P', 'pPs')]:+.1f} MHz")
