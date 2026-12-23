# Audit 1289: import 27 in the engine probe (mu- p) -> R1 (implementation vs 1288 Q), R2 (non-circular vs T), R3 (circular vs CREMA)
import os
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rd(f):
    v = {}
    for line in open(f):
        t = line.split()
        for i in range(0, len(t) - 1, 2):
            try: v[t[i]] = float(t[i + 1])
            except ValueError: pass
    return v
old = rd(os.path.join(D, '..', 'section-1287', 'out', 'p1287_mup.txt')); new = rd(os.path.join(D, 'out', 'p1289_proton_muon.txt'))
meV = 4.135667696e-9 * 1e3   # MHz -> meV
import math
al = 1 / 137.035999177; hc = 197.3269804; mmu, mp = 105.6583755, 938.27208816
aB = hc / (al * mmu * mp / (mmu + mp)); size = (2 / 3) * al * hc * 0.84087**2 / (aB**3 * 8) * 1e9   # meV
d2s = (new['F_2S'] - old['F_2S']) * meV; d2p = (new['F_2P1/2'] - old['F_2P1/2']) * meV
q2s, q2p = -219.5840, -14.5766   # 1288 (Q), 4 decimals
r1 = max(abs((d2s - size) / q2s - 1), abs(d2p / q2p - 1))
P(f'   (po fakcie) (Q) 1288 przy 9 miejscach: 2S -219,583964903, 2P -14,576584960 meV -> wzgl. {max(abs((d2s-size)/-219.583964903-1), abs(d2p/-14.576584960-1)):.1e}')
P(f'R1: przyrost F_2S {d2s:.6f} meV (minus rozmiar {size:.6f}: {d2s-size:.6f} wobec (Q) {q2s}), F_2P1/2 {d2p:.6f} wobec {q2p}; max wzgl. {r1:.2e} (prog 1e-6; (Q) z 4 miejscami -> rozdzielczosc ~5e-7) -> {"TAK" if r1 < 1e-6 else "NIE"}')
L = (new['F_2P1/2'] - new['F_2S']) * meV; T = 205.9861; dT = 0.0871   # CREMA convention E(2P1/2) - E(2S1/2) (sign fixed after the first run)
P(f'   (po fakcie) T poprawione o znak czesci silnika 1287: 202,3706 + 5,2275 x 0,833^2 + 0,011759 = {202.3706+5.2275*0.833**2+0.011759:.4f}; Lamb_nowy + rozmiar wobec niego {((L+size)/(202.3706+5.2275*0.833**2+0.011759)-1)*100:+.3f} %')
P(f'R2: Lamb_nowy + rozmiar = {L+size:.4f} meV wobec T {T} ({dT}): {((L+size)/T-1)*100:+.3f} % -> {"TAK" if abs(L+size-T) < 0.01*T else "NIE"}')
P(f'R3 (kolowe): Lamb_nowy {L:.4f} meV = {L/meV:.2f} MHz = {299792458/(L/meV*1e6)*1e6:.3f} um wobec 202,3706(23): {L-202.3706:+.4f} meV = {(L-202.3706)/0.0023:+.0f} sigma ({(L/202.3706-1)*100:+.3f} %)')
P(f"   2S kanaly (U bez zmian): F = 1 {(new['F_2S']+new['U_2S_F1'])*meV:.4f}, F = 0 {(new['F_2S']+new['U_2S_F0'])*meV:.4f} meV (wzgledem Bohra); HFS 2S {new['HFS_2S']*meV:.6f} meV (bez zmian: {new['HFS_2S']==old['HFS_2S']})")
P(f"   1S: przyrost F_1S {(new['F_1S']-old['F_1S'])*meV:.4f} meV; 2P3/2 - 2P1/2 {(new['F_2P3/2']-new['F_2P1/2'])*meV:.6f} meV (bylo {(old['F_2P3/2']-old['F_2P1/2'])*meV:.6f})")
open(os.path.join(D, 'out', 'ana1289.txt'), 'w').write('\n'.join(OUT) + '\n')
