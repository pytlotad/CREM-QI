# Audit 942 POST HOC (written after the results): Darwin term magnitude from column E (energy(), sign set by EFIX):
# E(ND) - E(B) = +2 T_D per checkpoint (EFIX 0: +T_D, EFIX 1: -T_D); level term (Jackson sign) = -<T_D>, mean over last 20 %, linear k -> 0.
# Also: column Eev bytewise identical ND vs B (EFIX only relabels: Eev = energy - 2 T_D with EFIX 0, = energy with EFIX 1).
import os, numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ana942.py')).read().split('pr("=== H942b')[0])
for ch in PCH:
    for n, KK in ((1, (('k05', .5), ('k10', 1.), ('k20', 2.))), (2, (('k20', 2.), ('k40', 4.), ('k80', 8.)))):
        T, same = [], 0
        for kt, v in KK:
            nm = f"P_P_P_{ch}_n{n}_L1_q10_{kt}"
            _, cb, _ = load(A923[nm].decode().splitlines()); _, cd, _ = load(open(os.path.join(O, f"ND_{nm}.txt")).read().splitlines())
            i0 = int(0.8 * len(cb['t'])); T.append(((cd['E'] - cb['E']) / 2)[i0:].mean()); same += int(np.array_equal(cd['Eev'], cb['Eev']))
        k = [v for _, v in KK]; T0 = np.polyfit(k, T, 1)[1]
        pr(f"  {ch} {n}S: Eev ND == B {same} / 3 | <T_D> k 0,5..: " + ' / '.join(f"{UE(x):+.3f}" for x in T) + f" ueV | k -> 0 {UE(T0):+.3f} ueV | czlon w poziomie -<T_D> {-UE(T0):+.3f} ueV")
