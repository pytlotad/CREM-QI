# Audyt 1308: anihilacja w locie jako zdarzenie (CREM_INFLIGHT_EVENT).  Odniesienie wewnetrzne: wiersze INFLIGHT1307 tych samych
# zdarzen (section-1307/out/runs/A05: P_drawn, kanal) -- oczekiwana liczba anihilacji E = sum min(1, S P_drawn).
import os, re, math
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "out")
D7 = os.path.join(H, "..", "section-1307", "out", "runs", "A05", "inflight.txt")
kv = lambda l: dict(re.findall(r"(\w+)=([^ ]+)", l))
ref = {}
for l in open(D7):
    if l.startswith("INFLIGHT1307"):
        g = kv(l); ref[g["b"]] = (float(g["Pdrawn"]), g["ch"], float(g["X"]))
rd = lambda t, f: open(os.path.join(D, "runs", t, f)).read().splitlines()
log = open(os.path.join(D, "runs1308.log")).read()
R1 = "F BAJTOWO TAK" in log
n0 = sorted(rd("N0", "capdump.txt"))
R2 = len(rd("S1", "events.txt")) == 0 and sorted(rd("S1", "capdump.txt")) == n0
def check(tag, S):
    ev = [kv(l) for l in rd(tag, "events.txt")]
    E = sum(min(1.0, S*p) for p, c, x in ref.values())
    Es = sum(min(1.0, S*p) for p, c, x in ref.values() if c == "singlet")
    ok = True; worstP = 0.0; worstE = 0.0
    for g in ev:
        b = "%.12e" % float(g["b"])
        r = ref.get(b)
        if r is None or r[2] <= 0 or r[1] != g["ch"]: ok = False; continue
        worstP = max(worstP, abs(float(g["P"])/min(1.0, S*r[0]) - 1))
        W = float(g["W_keV"]); e = [float(g["E1_keV"]), float(g["E2_keV"]), float(g["E3_keV"])]
        if g["ch"] == "singlet": worstE = max(worstE, abs(e[0]/(W/2) - 1), abs(e[1]/(W/2) - 1), abs(e[2]))
        else: worstE = max(worstE, abs(sum(e)/W - 1), max(0.0, max(e)/(W/2) - 1))
    n = len(ev); ns = sum(1 for g in ev if g["ch"] == "singlet")
    cnt_ok = abs(n - E) <= 3*math.sqrt(max(E, 1e-12)) + 1e-9
    # zdarzenia bez anihilacji: CAPDUMP jak w N0
    annb = set("%.6e" % float(g["b"]) for g in ev)
    rest = sorted(l for l in rd(tag, "capdump.txt") if "out=InflightAnnihilation" not in l)
    n0rest = sorted(l for l in n0 if kv(l)["b"] not in annb)
    same = rest == n0rest
    print("%s (skala %.0e): anihilacji %d (singlet / 2 gamma %d, tryplet / 3 gamma %d); oczekiwane %.3f (singlet %.3f), %.2f sqrt(E)"
          % (tag, S, n, ns, n - ns, E, Es, (n - E)/math.sqrt(E)))
    print("   kanal i b zgodne z 1307: %s; max odchylenie P %.1e; energie fotonow max %.1e; pozostale CAPDUMP = N0: %s"
          % (ok, worstP, worstE, same))
    for g in ev[:12]:
        print("   b %.2f pm  %s  P %.4e  r %.4f pm  W %.6f keV  E %.4f / %.4f / %.4f keV"
              % (float(g["b"])*1e12, g["ch"], float(g["P"]), float(g["r"])*1e12, float(g["W_keV"]),
                 float(g["E1_keV"]), float(g["E2_keV"]), float(g["E3_keV"])))
    return cnt_ok and ok and worstP <= 1e-10, worstE <= 1e-12, same
print("R1 (F stary = nowy bajtowo):", "TAK" if R1 else "NIE")
print("R2 (skala 1: zero anihilacji, CAPDUMP = N0):", "TAK" if R2 else "NIE")
a5, e5, s5 = check("S5", 1e5); a8, e8, s8 = check("S8", 1e8)
print("R3 (glowna, skala 1e5: liczba w 3 sqrt(E), kanal i P jak 1307):", "TAK" if a5 else "NIE")
print("R4 (skala 1e8: jak R3; energie fotonow 2 gamma W/2, 3 gamma suma W do 1e-12, obie skale):", "TAK" if (a8 and e5 and e8) else "NIE")
print("R5 (zdarzenia bez anihilacji = N0 w S5 i S8):", "TAK" if (s5 and s8) else "NIE")
