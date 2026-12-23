# Audit 1286: R1 (Ps control), R2 (scaling mu mu / Ps), R3 (forecast in three units) -> out/ana1286.txt
import os
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rd(f):
    v = {}
    for line in open(os.path.join(D, 'out', f)):
        t = line.split()
        for i in range(0, len(t) - 1, 2):
            try: v[t[i]] = float(t[i + 1])
            except ValueError: pass
    return v
e, m = rd('p1286_electron.txt'), rd('p1286_muon.txt')
r = m['heavy_over_me']; h = 4.135667696e-15; c = 299792458.0
r1p, r1o = e['tau_para_s'] / 125.161e-12 - 1, e['tau_ortho_s'] / 142.046e-9 - 1
P(f"R1: Ps tau para {e['tau_para_s']*1e12:.4f} ps ({r1p:+.2e}), orto {e['tau_ortho_s']*1e9:.4f} ns ({r1o:+.2e}) -> {'TAK' if max(abs(r1p), abs(r1o)) < 1e-4 else 'NIE'}")
sp = e['tau_para_s'] / m['tau_para_s'] / r - 1; so = e['tau_ortho_s'] / m['tau_ortho_s'] / r - 1
sb = m['binding_MHz'] / e['binding_MHz'] / r - 1; sh = m['HFS_1S'] / e['HFS_1S'] / r - 1
P(f'R2: tau_p {sp:+.2e}, tau_o {so:+.2e} (prog 1e-9); wiazanie {sb:+.2e} (1e-4); HFS 1S {sh:+.2e} (1e-2)')
ok2 = abs(sp) < 1e-9 and abs(so) < 1e-9 and abs(sb) < 1e-4 and abs(sh) < 1e-2
P(f"R2 -> {'TAK' if ok2 else 'NIE'}")
def three(f):   # MHz -> MHz, wavelength, eV
    lam = c / (f * 1e6); u = 'nm' if lam < 1e-6 else 'um' if lam < 1e-3 else 'mm'
    s = {'nm': 1e9, 'um': 1e6, 'mm': 1e3}[u]
    return f'{f:.6e} MHz = {lam*s:.6f} {u} = {f*1e6*h:.6f} eV'
b2 = m['binding_MHz'] / 4   # Bohr 2S; engine levels F_nS are beyond-Bohr MHz
cen1 = -m['binding_MHz'] + m['F_1S'] + m['U_1S_F1'] * 0.75 + m['U_1S_F0'] * 0.25
cen2 = -b2 + m['F_2S'] + m['U_2S_F1'] * 0.75 + m['U_2S_F0'] * 0.25
P('R3 prognoza mu+ mu- (silnik bez QED poziomow, bez polaryzacji proznie):')
P(f"  wiazanie 1S (Bohr) {three(m['binding_MHz'])}")
P(f'  1S-2S (srodek spinu, centroid 3/4 F1 + 1/4 F0) {three(cen2 - cen1)}')
P(f"  1S-2S orto (S 1) {three(-b2 + m['F_2S'] + m['U_2S_F1'] - (-m['binding_MHz'] + m['F_1S'] + m['U_1S_F1']))}")
P(f"  1S-2S para (S 0) {three(-b2 + m['F_2S'] + m['U_2S_F0'] - (-m['binding_MHz'] + m['F_1S'] + m['U_1S_F0']))}")
P(f"  HFS 1S (orto - para) {three(m['HFS_1S'])};  HFS 2S {three(m['HFS_2S'])}")
P(f"  tau para (2 gamma) {m['tau_para_s']*1e12:.4f} ps;  tau orto (tylko 3 gamma) {m['tau_ortho_s']*1e9:.4f} ns")
P(f"  Ps z tej samej sondy dla porownania: HFS 1S {e['HFS_1S']:.4f} MHz")
P('  poziomy 2P sondy: bez struktury J dla pary czastka-antyczastka (sonda 1160 liczy P jak dla pary wodoropodobnej) -- nie raportowane jako prognoza')
alpha = 1 / m['alpha_inv']; mmu = 105.6583755e6; hb = 6.582119569e-16
P(f'RAPORT (teoria LO, nie odniesienie): orto -> e+ e-: tau = 6 hbar/(alfa^5 m_mu c^2) = {6*hb/(alpha**5*mmu)*1e12:.3f} ps; para LO 2 hbar/(alfa^5 m c^2) = {2*hb/(alpha**5*mmu)*1e12:.3f} ps; '
  f'a_B(mu mu) / lambdabar_C(e) = {(2/ (r*alpha))*1:.3f} (a_B = 2 lambdabar_C(mu)/alfa)')
open(os.path.join(D, 'out', 'ana1286.txt'), 'w').write('\n'.join(OUT) + '\n')
