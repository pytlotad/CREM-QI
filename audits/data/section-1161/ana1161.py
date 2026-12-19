# Audit 1161: muonium with import #25 (out/p1161_Mu.txt) vs measurements; controls: hydrogen and CREM_NO_MU_LAMB=1 bytewise as 1160.  prereg1161.txt.
import os, re
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..')
def rd(p):
    v = {}
    for l in open(p):
        t = l.split()
        for i in range(0, len(t) - 1, 2):
            try: v[t[i]] = float(t[i + 1])
            except ValueError: pass
    return v
H, M = rd(os.path.join(D, 'out', 'p1161_H.txt')), rd(os.path.join(D, 'out', 'p1161_Mu.txt'))
same = lambda a, b: open(os.path.join(D, 'out', a), 'rb').read() == open(os.path.join(R, 'section-1160', 'out', b), 'rb').read()
ref = rd(os.path.join(R, 'section-1030', 'out', 'p1030_after.txt'))
UEV = 4.135667696e-3; CM = 29979.2458; L = []
def P(s): L.append(s); print(s)
k = all(abs(H[q] - ref[q]) <= 1e-6 for q in ('F_1S', 'F_2S', 'F_2P1/2', 'F_2P3/2', 'binding_MHz')) and abs(H['HFS_1S'] * 1e3 - 1420399.280851) <= 1e-3
k = k and same('p1161_H.txt', 'p1160_H.txt') and same('p1161_Mu_off.txt', 'p1160_Mu.txt')
P(f"kontrole (wodor = 1160 bajtowo, CREM_NO_MU_LAMB=1 = 1160 bajtowo, wodor = p1030 / p1148): {'TAK' if k else 'NIE'}")
P(f"muonium: m_mu/m_e {M['heavy_over_me']:.9f}, g_mu {M['heavyG']:.11f}, wiazanie {M['binding_MHz']:.6f} MHz")
def line(name, e, m, s, src):
    z = (e - m) / s
    P(f"{name}: silnik {e:.6f} MHz = {CM / e:.6f} cm = {e * UEV:.6f} ueV; pomiar {m:.6f}({s}) MHz [{src}]; reszta {e - m:+.6f} MHz = {(e - m) * UEV:+.4e} ueV; z {z:+.1f}")
    return z
hfs = M['HFS_1S']
P(f"HFS 1S kanaly: U(F=1) {M['U_1S_F1']:+.6f} MHz = {M['U_1S_F1'] * UEV:+.6f} ueV, U(F=0) {M['U_1S_F0']:+.6f} MHz = {M['U_1S_F0'] * UEV:+.6f} ueV, srodek {M['centroid']:.1e}")
zh = line('HFS 1S (F1-F0)', hfs, 4463.302765, 0.000053, 'Liu i in., PRL 82, 711 (1999)')
P(f"  wzgl. reszta {(hfs / 4463.302765 - 1) * 1e6:+.2f} ppm; teoria 4463,302872(515) MHz (arXiv 2603.04026, tylko raport)")
c12 = 0.75 * M['binding_MHz'] + M['F_2S'] - M['F_1S']
zs = line('1S-2S (srodek F)', c12, 2455528941.0, 9.8, 'Meyer i in., PRL 84, 1136 (2000)')
P(f"  1S-2S dlugosc fali (pelna przerwa) {2.99792458e11 / c12:.6f} nm; dwufotonowo {2 * 2.99792458e11 / c12:.6f} nm")
for f in ('F1', 'F0'): P(f"  1S-2S kanal {f}: {c12 + M['U_2S_' + f] - M['U_1S_' + f]:.6f} MHz")
P(f"  rozklad: silnik - teoria QED 2455528935,4 = {c12 - 2455528935.4:+.2f} MHz; wklad QED teorii -7056,062 MHz; czlon Diraca teorii 2455535991,3(1,4) -> silnik - Dirac {c12 - 2455535991.3:+.2f} MHz (Cortinovis i in., EPJ D 2023, arXiv 2301.12883)")
lamb = M['F_2S'] - M['F_2P1/2']
zl = line('Lamb 2S1/2-2P1/2', lamb, 1047.2, 2.5, 'Ohayon i in., PRL 128, 011802 (2022)')
line('Lamb 2S1/2-2P1/2 (drugi)', lamb, 1045.5, 6.8, 'Janka i in., Nat. Commun. 13, 7273 (2022)')
P(f"  brak wobec teorii 1047,498 MHz (Janka, Ohayon, Crivelli): {1047.498 - lamb:.4f} MHz")
fs = M['F_2P3/2'] - M['F_2P1/2']
P(f"2P3/2-2P1/2 (raport, bez pomiaru): {fs:.6f} MHz = {CM / fs:.6f} cm = {fs * UEV:.6f} ueV (659: 10 921,36)")
open(os.path.join(D, 'out', 'ana1161.txt'), 'w').write('\n'.join(L) + '\n')
ok = abs(zs) <= 2 and abs(zl) <= 2 and abs(M['HFS_1S'] - 4464.202740923) < 1e-6
P(f"  Lamb - teoria 1047,498: {lamb - 1047.498:+.4f} MHz; 1S-2S - teoria 2455528935,4(1,4): {c12 - 2455528935.4:+.2f} MHz")
P(f"H1161s: {'TAK' if ok and k else 'NIE'} (|z| 1S-2S {abs(zs):.2f}, Lamb {abs(zl):.2f}; HFS bez zmian)")
open(os.path.join(D, 'out', 'ana1161.txt'), 'w').write('\n'.join(L) + '\n')
