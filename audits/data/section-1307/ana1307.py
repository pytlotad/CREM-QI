# Audyt 1307: wybor kanalu spinowego Borna przy kontakcie w locie (CREM_INFLIGHT_BORN, wiersze INFLIGHT1307), te same zdarzenia
# co 1306 (seed 1306).  R2: wiersze INFLIGHT1306 bajtowo jak w 1306 (multizbiory; watki mieszaja kolejnosc); R3: <P_S> i udzial
# wylosowanych singletow = 1/4 w 3 SE (wszystkie 600 zdarzen); R4: P2gBorn = C X P_S, P3gBorn = C X eps (1 - P_S), Pdrawn z wiersza
# 1306 do 1e-12; raport: srednie po spinach 2 gamma / 3 gamma z Borna (estymator HT) wobec Borna 1/4 (kwadratura 1306) i wobec 1306 (w).
import os, re, math
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "out"); D6 = os.path.join(H, "..", "section-1306", "out")
runs = {"A05": 300e-12, "A10": 220e-12, "A50": 100e-12}
quad1306 = {"A05": 3.909647e-05, "A10": 1.956581e-05, "A50": 3.958991e-06}     # sigma_X kwadratury pasma s (out/ana1306.txt)
num = lambda l: dict((k, v) for k, v in re.findall(r"(\w+)=([^ ]+)", l))
log = open(os.path.join(D, "runs1307.log")).read() if os.path.exists(os.path.join(D, "runs1307.log")) else ""
R1 = "F BAJTOWO TAK" in log
R2 = True; R4 = True; allPS = []; allS = []
out = []
for tag, sb in runs.items():
    lines = open(os.path.join(D, "runs", tag, "inflight.txt")).read().splitlines()
    l6 = sorted(l for l in lines if l.startswith("INFLIGHT1306"))
    l7 = [num(l) for l in lines if l.startswith("INFLIGHT1307")]
    old = sorted(open(os.path.join(D6, "runs", tag, "inflight.txt")).read().splitlines())
    if l6 != old: R2 = False
    by_b6 = {num(l)["b"]: num(l) for l in l6}
    worst = 0.0; ht2 = []; ht3 = []; htB2 = []; htB3 = []
    for g in l7:
        h = by_b6[g["b"]]; C = float(h["C"]); X = float(h["X"]); eps = float(h["eps"]); PS = float(g["PS"])
        exp2, exp3 = C*X*PS, C*X*eps*(1 - PS); drawn = C*X if g["ch"] == "singlet" else C*X*eps
        for a, b_ in ((exp2, float(g["P2gBorn"])), (exp3, float(g["P3gBorn"])), (drawn, float(g["Pdrawn"]))):
            if a != 0 or b_ != 0: worst = max(worst, abs(a/b_ - 1) if b_ != 0 else 1.0)
        allPS.append(PS); allS.append(1 if g["ch"] == "singlet" else 0)
        wt = 2*math.pi*sb*sb*math.exp(float(g["b"])**2/(2*sb*sb))*1e4      # cm^2 na jednostke P
        htB2.append(wt*exp2); htB3.append(wt*exp3)
        w = float(h["w"]); ht2.append(wt*C*X*w); ht3.append(wt*C*X*(1 - w)*eps)
    if worst > 1e-12: R4 = False
    n = len(l7); C = float(num(l6[0])["C"]); eps = float(num(l6[0])["eps"])
    m = lambda v: (sum(v)/n, math.sqrt(sum((x - sum(v)/n)**2 for x in v)/(n - 1)/n))
    b2, b3, e2, e3 = m(htB2), m(htB3), m(ht2), m(ht3)
    q2, q3 = 0.25*C*quad1306[tag]*1e4, 0.75*C*eps*quad1306[tag]*1e4
    out.append("%s: zdarzen %d, max odchylenie przeliczenia %.1e; <P_S> %.4f, singletow wylosowanych %d" % (tag, n, worst,
               sum(allPS[-n:])/n, sum(allS[-n:])))
    out.append("   srednia po spinach [cm^2] (HT z probki): Born 2g %.4e +- %.1e, 3g %.4e +- %.1e;  kwadratura x Born 1/4: 2g %.4e, 3g %.4e"
               % (b2[0], b2[1], b3[0], b3[1], q2, q3))
    out.append("   ta sama probka z w silnika (1306): 2g %.4e, 3g %.4e;  stosunek 2g Born/w %.3f" % (e2[0], e3[0], b2[0]/e2[0]))
N = len(allPS); mPS = sum(allPS)/N; sPS = math.sqrt(sum((x - mPS)**2 for x in allPS)/(N - 1)/N)
fS = sum(allS)/N; sS = math.sqrt(0.25*0.75/N)
R3 = abs(mPS - 0.25) <= 3*sPS and abs(fS - 0.25) <= 3*sS
print("R1 (F stary = nowy bajtowo):", "TAK" if R1 else "NIE")
print("\n".join(out))
print("Wszystkie %d: <P_S> %.4f +- %.4f (%.2f SE od 1/4); udzial singletow %.4f +- %.4f (%.2f SE)" % (N, mPS, sPS, (mPS - 0.25)/sPS, fS, sS, (fS - 0.25)/sS))
for k_, v in zip(("R2", "R3", "R4"), (R2, R3, R4)): print(k_, "TAK" if v else "NIE")
