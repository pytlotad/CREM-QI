# Audyt 1303: elektron o K_CM elektronu 1 eV na spoczywajacy cel (e+, mu+, p), b = 100 pm -- rozpraszanie kulombowskie czy kolizja?
# Czyta wiersze CAPDUMP i PHOTON5 biegow P_*, porownuje z hiperbola Keplera: r_min = sqrt(a^2 + b^2) - a, a = k/(2K);
# kat odchylenia w ukladzie srodka masy chi = 2 arcsin(1/e), e = sqrt(1 + 2 E L^2/(mu k^2)) (z koncowych E i L silnika) wobec
# Rutherforda tan(chi/2) = a/b.  Granica kolizji: e+e- 1,933e-13 m (bariera Comptona), pozostale 0,005 a_pary.
import os, re, math
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "runs")
k = 1.43996448e-9                     # eV m (e^2 / 4 pi eps0)
hbar_eVs = 6.582119569e-16; c = 299792458.0
me, mmu, mp = 9.1093837139e-31, 1.883531627e-28, 1.67262192595e-27
eV = 1.602176634e-19; hbar = 1.054571817e-34
a0 = 5.29177210903e-11
pairs = {"P_pos": ("e- + e+", me, 0.5), "P_amu": ("e- + mu+", mmu, mmu/(me + mmu)), "P_pro": ("e- + p", mp, mp/(me + mp))}
def boundary(tag, m2):
    mu = me*m2/(me + m2)
    return 1.933e-13 if tag == "P_pos" else 0.005*a0*me/mu
num = r"([-+0-9.eE]+)"
out = []; ok = {"R2": True, "R3": True, "R4": True, "R5": True}
for f in ("F_old", "F_new"):
    pass
for tag, (name, m2, Kt) in pairs.items():
    mu = me*m2/(me + m2)
    txt = open(os.path.join(D, tag, "out.txt")).read(); err = open(os.path.join(D, tag, "err.txt")).read()
    rc = open(os.path.join(D, tag, "rc.txt")).read().strip()
    ev = []
    for line in txt.splitlines():
        if not line.startswith("CAPDUMP"): continue
        g = dict(re.findall(r"(\w+)=([^ ]+)", line))
        ev.append(g)
    ph = [dict(re.findall(r"(\w+)=([^ ]+)", l)) | {"raw": l} for l in err.splitlines() if l.startswith("PHOTON5")]
    hz = [float(re.search(r"captureHazard " + num, p["raw"]).group(1)) for p in ph]
    fired = [int(re.search(r"fired (\d+)", p["raw"]).group(1)) for p in ph]
    cls = {}
    for g in ev: cls[g["out"]] = cls.get(g["out"], 0) + 1
    out.append("%s (%s): rc %s, zdarzen CAPDUMP %d, klasy %s" % (tag, name, rc, len(ev), cls))
    if not ev:
        ok["R2"] = ok["R3"] = ok["R4"] = ok["R5"] = False; continue
    K = float(ev[0]["K"]); b = float(ev[0]["b"])
    a = k/(2*K); rmin0 = math.sqrt(a*a + b*b) - a; chi0 = 2*math.degrees(math.atan(a/b))
    rb = boundary(tag, m2)
    out.append("  K_CM silnika %.6f eV (cel %.6f, wzgl. %.1e); b %.3f pm; a = k/2K %.3f pm; r_min Keplera %.4f pm; granica kolizji %.4f pm;"
               " chi Rutherforda %.3f deg" % (K, Kt, K/Kt - 1, b*1e12, a*1e12, rmin0*1e12, rb*1e12, chi0))
    if abs(K/Kt - 1) > 1e-4: ok["R5"] = False
    for i, g in enumerate(ev):
        rmin = float(g["rmin"]); E = float(g["Ecoul"].split("/")[1]); L = float(g["L"])*hbar; rad = float(g["rad"])
        ee = 1 + 2*E*eV*L*L/(mu*(k*eV)**2)
        chi = 2*math.degrees(math.asin(1/math.sqrt(ee))) if ee > 1 else float("nan")
        out.append("  ev %2d %-17s rmin %.4f pm (%.2e)  E_kon %.6f eV  L %.4f hbar  rad %.3e eV  chi %.3f deg (%.1e)  t %.3e s  fotony %d  hazard wychwytu %.3e"
                   % (i, g["out"], rmin*1e12, rmin/rmin0 - 1, E, float(g["L"]), rad, chi, chi/chi0 - 1, float(g["t"]),
                      fired[i] if i < len(fired) else -1, hz[i] if i < len(hz) else float("nan")))
        if g["out"] != "Scattering": ok["R2"] = False
        if not abs(rmin/rmin0 - 1) <= 0.02: ok["R3"] = False
        if not abs(chi/chi0 - 1) <= 0.01: ok["R4"] = False
    if hz: out.append("  hazard wychwytu: srednia %.3e, max %.3e; fotony lacznie %d" % (sum(hz)/len(hz), max(hz), sum(fired)))
fo = os.path.join(os.path.dirname(D), "runs1303.log")
log = open(fo).read() if os.path.exists(fo) else ""
R1 = "F BAJTOWO TAK" in log
print("R1 (kontrola plikowa F stary = nowy bajtowo):", "TAK" if R1 else "NIE")
print("\n".join(out))
for r in ("R2", "R3", "R4", "R5"): print(r, "TAK" if ok[r] else "NIE")
