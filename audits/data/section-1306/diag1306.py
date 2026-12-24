# Audyt 1306, diagnostyka po fakcie (nie werdykt): R2 ze stalymi silnika k_c (eps0 CODATA 2022) i hbar = h/(2 pi) dokladne.
import re, math, os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ana1306.py")).read().split("log = open")[0])
kc = 1.602176634e-19**2/(4*math.pi*8.8541878188e-12); hbar = 6.62607015e-34/(2*math.pi)   # stale silnika (CODATA 2022, h dokladne)
for tag in runs:
    ev = [dict((k, float(v)) for k, v in re.findall(r"(\w+)=([-+0-9.eEna]+)", l)) for l in open(os.path.join(D, "runs", tag, "inflight.txt"))]
    worst = 0.0
    for g in ev:
        X, chi = X_of(g["K"]*eV, g["L"]*hbar)
        if g["X"] > 0: worst = max(worst, abs(X/g["X"] - 1), abs(g["C"]*X*g["w"]/g["P2g"] - 1) if g["P2g"] > 0 else 0)
    print(tag, "max odchylenie przeliczenia z k_c silnika: %.2e" % worst)
