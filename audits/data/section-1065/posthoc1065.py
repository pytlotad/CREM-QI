# Audit 1065 POST HOC (after results): level D = E + mu/(2 J^2) (blind to the lock J offset) per state, k -> 0, vs the Sommerfeld reference
# Rref (ana911) and the prediction; J offsets per state.
exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), 'ana1065.py')).read().split('pr("=== H1065k')[0])
import numpy as np
def ser2(arm, ch, j):
    rs = []
    for kt, v in KT:
        b = raw(arm, nm(ch, j, kt)); rs.append(meas(kt, b.decode().splitlines(), 2, LJ[j][0], v))
    k = [a['k'] for a in rs]; f0 = lambda key: np.polyfit(k, [a[key] for a in rs], 1)[1]
    return dict(D0=f0('D'), E0=f0('Ek'), J0=f0('Jt'), Rr=np.mean([a['Rr'] for a in rs]), mu=rs[0]['mu'])
T = {('Z', 0): ser2('B', 'Z', 0)}
for ch in HF: T[(ch, 3)] = ser2('H3', ch, 3); T[(ch, 1)] = ser2('H1', ch, 1)
for key, g in T.items(): pr(f"  {key}: D0 {g['D0']:+.6e} Rref {g['Rr']:+.6e} D0 - Rref {g['D0'] - g['Rr']:+.3e} Ha | J0 - 2 {g['J0'] - 2:+.4e} | mu dJ/J^3 {g['mu'] * (g['J0'] - 2) / 8:+.3e} Ha")
for ch in HF:
    dD = T[(ch, 3)]['D0'] - T[(ch, 1)]['D0']; dR = T[(ch, 3)]['Rr'] - T[(ch, 1)]['Rr']
    pr(f"  {ch}: Delta_D {dD:.6e} Ha = {MHZ(dD):.3f} MHz (D / pred {dD / PRED:.6f}; Rref diff {MHZ(dR):.3f} MHz)")
m = sum(T[(ch, 3)]['D0'] - T[(ch, 1)]['D0'] for ch in HF) / 2; mm = MHZ(m)
pr(f"  srednia F Delta_D {m:.6e} Ha = {mm:.3f} MHz = {CM(mm):.5f} cm = {MZ2E(mm):.5f} ueV; / pred {m / PRED:.6f}; vs Hagley-Pipkin {(mm - HAG) / HAG:+.3e}")
E3 = sum(T[(ch, 3)]['D0'] for ch in HF) / 2; E1 = sum(T[(ch, 1)]['D0'] for ch in HF) / 2; EZ = T[('Z', 0)]['D0']
pr(f"  x_D = {(E3 - EZ) / (EZ - E1):.5f} (prognoza 0,499988)")
