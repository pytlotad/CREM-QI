# Audit 1090 POST HOC: does the L wave follow the delay of the Maslov jump (turning point -> end of the integration step)?
import os, sys, math, subprocess, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); S = os.environ['SCR']; mu = 1836.15267343 / 1837.15267343; H = .005
def kin(jd, L=2.0):
    a = [3 - 2.3e-4, L, 6.66e-6, mu, 137., -.5, .50116, 2., .4, 1e-3, 50.9215, 23., H, 0., 60]
    return float(subprocess.run([S + '/kinjd'] + [repr(x) for x in a], env=dict(os.environ, JD=str(jd)), capture_output=True, text=True, check=True).stdout.split()[3])
n0, n1, n2, nl = kin(0), kin(1), kin(2), kin(0, 2.0002); s = (n2 - n0) / 2; sl = (nl - n0) / 2e-4; KR = -2.001089234e-06
print(f'N_chi: JD 0/1/2 {n0:+.4f} {n1:+.4f} {n2:+.4f} -> dN/dstep {s:+.4f}; dN/dL {sl:+.1f}; L przesuniecie na krok opoznienia {-s / sl:+.2e}; relaksacja {1 / abs(KR * sl):.0f} cykli')
for f in ('1087/H3_P_F_H_F0_n3_L4_q10_k05', '1087/H3_P_F_H_F0_n3_L4_q10_k10', '1087/H3_P_F_H_F0_n3_L4_q10_k20', '1070/H3_P_F_H_F0_n3_L4_q10_k025'):
    T = open(f"{S}/a{f.split('/')[0]}/runs/{f.split('/')[1]}.txt").read().splitlines(); c = [l for l in T if l.startswith('# k t ')][0][2:].split()
    d = np.array([l.split() for l in T if l and l[0] != '#'], float); t = d[:, 1]; L = d[:, c.index('L')]; N = len(t)
    Tc = np.gradient(t); dp = np.ceil(t / H) - t / H; ta = t + Tc / 2; da = np.ceil(ta / H) - ta / H   # delay (steps) to the end of the step containing the turn
    dl = (dp + da) / 2 - .5; g = 0.1697; m = np.zeros(N); a = 0.
    for i in range(N): a = a * math.exp(-g) + dl[i] * (1 - math.exp(-g)); m[i] = a
    x = np.zeros(N)
    for i in range(N - 1): x[i + 1] = x[i] + KR * (sl * x[i] + s * m[i])
    h = slice(N // 2, None); fr = np.median(np.diff(t) / H) % 1
    print(f"{f[:4]} {f[-3:]}: T/H ulamek {fr:.3f} | opoznienie sr. 2. polowa {(dl[h]).mean() + .5:.3f} kroku | L obs p-p {np.ptp(L[h]):.2e}, model opoznienia p-p {np.ptp(x[h]):.2e}, korel. {np.corrcoef(L[h] - np.polyval(np.polyfit(t[h], L[h], 1), t[h]), x[h])[0, 1]:+.3f}")
