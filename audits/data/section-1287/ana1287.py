# Audit 1287: muonic hydrogen (mu- p) from the engine probe vs Antognini 2013 -> out/ana1287.txt
import os, filecmp
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
v = {}
for line in open(os.path.join(D, 'out', 'p1287_mup.txt')):
    t = line.split()
    for i in range(0, len(t) - 1, 2):
        try: v[t[i]] = float(t[i + 1])
        except ValueError: pass
h = 4.135667696e-15; c = 299792458.0
def three(f):
    lam = c / (f * 1e6); u, s = ('um', 1e6) if lam < 1e-3 else ('mm', 1e3)
    return f'{f:.4f} MHz = {lam*s:.6f} {u} = {f*1e6*h*1e3:.6f} meV'
same = filecmp.cmp(os.path.join(D, 'out', 'p1287_Mu.txt'), os.path.join(D, '..', 'section-1253', 'out', 'p1253_Mu.txt'), shallow=False)
P(f"R1: muonium z sondy bajtowo = p1253_Mu.txt: {same} -> {'TAK' if same else 'NIE'}")
L = v['F_2S'] - v['F_2P1/2']; Lm = 202.3706; Ls = 0.0023; Le = L * 1e6 * h * 1e3
P(f'R2: Lamb 2S1/2 - 2P1/2 silnik {three(L)} wobec {Lm} ({Ls}) meV: silnik/pomiar {Le/Lm:.3e}, roznica {Le-Lm:+.4f} meV = {(Le-Lm)/Ls:+.3e} sigma -> {"TAK" if abs(Le-Lm) < 0.01*Lm else "NIE"}')
H = v['HFS_2S']; Hm = 22.8089; Hs = 0.0051; He = H * 1e6 * h * 1e3
P(f'R3: HFS 2S silnik {three(H)} wobec {Hm} ({Hs}) meV: {(He/Hm-1)*100:+.3f} %, {(He-Hm)*1e3:+.1f} ueV = {(He-Hm)/Hs:+.2f} sigma -> {"TAK" if abs(He-Hm) < 0.01*Hm else "NIE"}')
P(f"   kanaly 2S: U(F = 1) {v['U_2S_F1']:+.4f} MHz = {v['U_2S_F1']*1e6*h*1e3:+.6f} meV, U(F = 0) {v['U_2S_F0']:+.4f} MHz = {v['U_2S_F0']*1e6*h*1e3:+.6f} meV")
P(f"R4 (raport): 2P3/2 - 2P1/2 {three(v['F_2P3/2'] - v['F_2P1/2'])} (bez pomiaru niezaleznego); HFS 1S {three(v['HFS_1S'])} (bez pomiaru: HyperMu, FAMU w toku)")
P(f"   kanaly 1S: U(F = 1) {v['U_1S_F1']*1e6*h*1e3:+.6f} meV, U(F = 0) {v['U_1S_F0']*1e6*h*1e3:+.6f} meV; wiazanie 1S {v['binding_MHz']*1e6*h:.4f} eV")
open(os.path.join(D, 'out', 'ana1287.txt'), 'w').write('\n'.join(OUT) + '\n')
