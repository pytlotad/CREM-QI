# Audit 1124: W* = grid W minimising max_s U*chi(W, s) (s = 1S, 2S, 2P1/2; U*chi = N_def / Cap_syn); U0 = 2 x that maximum (one amplitude, psi and chi).
import re, os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out'); a3 = (1 / 137.035999084) ** 3; ST = {'1S': (1, .5), '2S': (2, .5), '2P12': (2, 1.)}
ND = {s: a3 * (1 - (L / n) ** 2) / (n * L ** 4) for s, (n, L) in ST.items()}; cap = {}
for s in ST:
    W = None
    for l in open(os.path.join(D, f'synth_{s}.txt')):
        m = re.match(r'W ([\d.]+):', l)
        if m: W = float(m.group(1)); continue
        m = re.search(r'Cap ([\d.]+);', l)
        if m: cap[s, W] = float(m.group(1))
Ws = sorted({w for _, w in cap}); need = {w: max(ND[s] / cap[s, w] for s in ST) for w in Ws}
for w in Ws: print(f"W {w}: " + ' '.join(f"{s} Cap {cap[s, w]:.4f} U*chi {ND[s] / cap[s, w]:.3e}" for s in ST) + f"; max {need[w]:.3e}")
ws = min(Ws, key=lambda w: need[w]); u0 = 2 * need[ws]; print(f"WSTAR {ws} U0 {u0:.4e}")
print("okno W (max U*chi <= U0 / 1,5): " + ' '.join(str(w) for w in Ws if need[w] <= u0 / 1.5))
