# Audit 1386: forecast of the true muonium (mu+ mu-) ortho lifetime with the one-photon channel 3S1 -> e+ e- (import #28, probe only, leading
# order).  Reads out/p1386_electron.txt, out/p1386_muon.txt and the 1286 probe outputs.  Rules R1-R3, report R4 (prereg1386.txt).
import os, re
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def kv(path):
    d = {}
    for l in open(path):
        t = l.split()
        for i in range(0, len(t) - 1):
            if re.match(r'^[A-Za-z_][A-Za-z_0-9]*$', t[i]):
                try: d[t[i]] = float(t[i + 1])
                except ValueError: pass
    return d
E = kv(os.path.join(DD, 'out', 'p1386_electron.txt')); M = kv(os.path.join(DD, 'out', 'p1386_muon.txt'))
E86 = kv(os.path.join(DD, '..', 'section-1286', 'out', 'p1286_electron.txt')); M86 = kv(os.path.join(DD, '..', 'section-1286', 'out', 'p1286_muon.txt'))
rel = lambda a, b: abs(a / b - 1)
r1 = E['r_ee'] == 0 and rel(E['tau_para_s'], E86['tau_para_s']) <= 1e-9 and rel(E['tau_ortho_with_ee_s'], E86['tau_ortho_s']) <= 1e-9
P(f'R1 Ps: r_ee {E["r_ee"]:.3e}; tau p-Ps {E["tau_para_s"] * 1e12:.6f} ps (1286 {E86["tau_para_s"] * 1e12:.6f}), o-Ps {E["tau_ortho_with_ee_s"] * 1e9:.6f} ns (1286 {E86["tau_ortho_s"] * 1e9:.6f}) -> {"TAK" if r1 else "NIE"}')
r2 = rel(M['tau_para_s'], M86['tau_para_s']) <= 1e-9 and rel(M['tau_ortho_3g_s'], M86['tau_ortho_s']) <= 1e-9
P(f'R2 mu+ mu-: tau para {M["tau_para_s"] * 1e12:.6f} ps (1286 {M86["tau_para_s"] * 1e12:.6f}), orto tylko 3 gamma {M["tau_ortho_3g_s"] * 1e9:.6f} ns (1286 {M86["tau_ortho_s"] * 1e9:.6f}) -> {"TAK" if r2 else "NIE"}')
r3 = all(abs(d['ratio'] - 1) <= 1e-6 for d in (E, M)) and abs(M['r_ee'] * 3 - 1) <= 1e-4
P(f'R3 k rho / (alfa^5 m c^2 / 2 hbar): Ps {E["ratio"]:.12f}, mu mu {M["ratio"]:.12f}; 3 r_ee {3 * M["r_ee"]:.12f} (x {M["x"]:.6e}) -> {"TAK" if r3 else "NIE"}')
P(f'R4 prognoza mu+ mu-: tau orto z e+ e- {M["tau_ortho_with_ee_s"] * 1e12:.6f} ps (sam kanal e+ e- {M["tau_ortho_ee_only_s"] * 1e12:.6f} ps), BR(e+ e-) {M["BR_ee"]:.6f}, '
  f'skrocenie wzgledem 1286 x{M86["tau_ortho_s"] / M["tau_ortho_with_ee_s"]:.2f}; tau para bez zmian {M["tau_para_s"] * 1e12:.6f} ps')
P(f'R1: {"TAK" if r1 else "NIE"}; R2: {"TAK" if r2 else "NIE"}; R3 (GLOWNA): {"TAK" if r3 else "NIE"}')
P('kanaly: para (F 0 / S 0) i orto (F 1 / S 1) osobno; Ps: p-Ps i o-Ps osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1386.txt'), 'w').write('\n'.join(OUT) + '\n')
