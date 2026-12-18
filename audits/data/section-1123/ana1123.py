# Audit 1123: rules H1123w / a / r / q from out/synth_{1S,2S,2P12}.txt (synth1122.py output).
import re, os, math
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out'); a3 = (1 / 137.035999084) ** 3
ST = {'1S': (1, .5), '2S': (2, .5), '2P12': (2, 1.)}; mu = 1836.15267343 / 1837.15267343
ND = {s: a3 * (1 - (L / n) ** 2) / (n * L ** 4) for s, (n, L) in ST.items()}; U0 = 1.141e-5
cap, apo = {}, {}
for s in ST:
    W = None
    for l in open(os.path.join(D, f'synth_{s}.txt')):
        m = re.match(r'W ([\d.]+):', l)
        if m: W = float(m.group(1)); continue
        m = re.search(r'Cap ([\d.]+); apocentrum \+-45 st\. ([\d.]+); th80 ([\d.]+)', l)
        if m: cap[s, W] = float(m.group(1)); apo[s, W] = (float(m.group(2)), float(m.group(3)))
Ws = sorted({w for _, w in cap})
for s, (n, L) in ST.items():
    e = math.sqrt(1 - (L / n) ** 2); A = n * n / mu; print(f"{s}: N_def {ND[s]:.4e} Ha; r_peri {A * (1 - e):.3f}, r_apo {A * (1 + e):.3f}")
    for w in Ws:
        c = cap.get((s, w)); print(f"   W {w}: Cap {c if c is None else f'{c:.4f}'}; U*chi {'-' if not c else f'{ND[s] / c:.3e}'}; apo {apo.get((s, w))}")
    cs = [(w, cap[s, w]) for w in Ws if cap.get((s, w))]
    print("   wykladniki: " + ' '.join(f"{math.log(c2 / c1) / math.log(w2 / w1):.2f}" for (w1, c1), (w2, c2) in zip(cs, cs[1:])))
def wmin(fac, corr=1.):
    for w in Ws:
        if all(cap.get((s, w)) and U0 * cap[s, w] / corr >= fac * ND[s] for s in ST): return w
    return None
print(f"H1123w: {'TAK' if wmin(1) is not None else 'NIE'}  W_min (czynnik 1) {wmin(1)}; zapas 2: {wmin(2)}; poprawka Cap/0,90: {wmin(1, .9)}; Cap/0,76: {wmin(1, .76)}")
ok = all(apo.get((s, w)) and apo[s, w][0] >= .9 for s in ('1S', '2S') for w in Ws if w <= .5); print(f"H1123a: {'TAK' if ok else 'NIE'}")
for s, lo, hi, tag in (('1S', 1, 6, 'r'), ('2S', .5, 2, 'q')):
    r = cap.get((s, .25), 0) / cap[('2P12', .25)]; print(f"H1123{tag}: Cap({s}, 0,25) / Cap(2P1/2, 0,25) = {r:.3f} -> {'TAK' if lo <= r <= hi else 'NIE'}")
