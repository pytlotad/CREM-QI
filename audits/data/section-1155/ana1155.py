# Audit 1155: candidates for the kernel width W (units a0/mu) against data windows O1-O3 (prereg1155.txt).
import math
def qm(n, l): r1 = (3*n*n - l*(l+1))/2; r2 = n*n*(5*n*n + 1 - 3*l*(l+1))/2; return r1, r2 - r1*r1
def kl(n, L): a = n*n; e2 = 1 - L*L/(n*n); r1 = a*(1 + e2/2); r2 = a*a*(1 + 1.5*e2); return r1, r2 - r1*r1
D1 = {0.25: 2.53, 0.5: 0.98, 1.0: 0.81, 1.5: 1.19, 2.0: 0.94}
D2w = [0.0625, 0.125, 0.25, 0.5, 1.0]; D2t = [1.64e-4, 5.04e-5, 1.93e-5, 1.37e-5, 5.59e-5]; U0 = 2.499e-5
def o1(w): return any(abs(w - p)/p <= 0.10 and 0.90 <= t <= 1.10 for p, t in D1.items())
def thr(w):
    for i in range(len(D2w) - 1):
        if D2w[i] <= w <= D2w[i+1]:
            x = (math.log(w) - math.log(D2w[i]))/(math.log(D2w[i+1]) - math.log(D2w[i])); return math.exp(math.log(D2t[i]) + x*(math.log(D2t[i+1]) - math.log(D2t[i])))
    return float('nan')
def o2(w): t = thr(w); return t == t and t < U0
def o3(w): return w >= 0.25
# O2 window edges (log-log)
lo = hi = None; g = [10**(k/2000) for k in range(-2800, 1)]
ok = [w for w in g if o2(w)]; print(f'O2 okno W: [{min(ok):.3f}; {max(ok):.3f}]  (prog 1S < {U0:.3e} Ha)')
st = {'1s': (1, 0, 0.5), '2p(L7, L=3/2)': (2, 1, 1.5), '2p(1116, L=1)': (2, 1, 1.0), '2s': (2, 0, 0.5)}
print('\nmomenty radialne (a0/mu):  stan  <r>_QM var_QM  <r>_kl var_kl  C2=sqrt(dvar)  C4=dr_QM')
C2 = {}; C4 = {}
for k, (n, l, L) in st.items():
    a, va = qm(n, l); b, vb = kl(n, L); C2[k] = math.sqrt(va - vb); C4[k] = math.sqrt(va)
    print(f'  {k:15s} {a:6.3f} {va:6.3f}  {b:6.3f} {vb:6.3f}   {C2[k]:.4f}   {C4[k]:.4f}')
cand = {'C1 hbar/(2 p1)': {s: 0.5 for s in st}, 'C2 sqrt(dvar)': C2, 'C3 hbar/p = n': {s: float(st[s][0]) for s in st}, 'C4 dr_QM': C4, 'C5 a0/mu': {s: 1.0 for s in st}}
print('\nkandydat           O1(1s, 2p L7)          O2(1S)                O3(2P L=1)   wszystkie')
npass = []
for c, v in cand.items():
    a1 = o1(v['1s']) and o1(v['2p(L7, L=3/2)']); a2 = o2(v['1s']); a3 = o3(v['2p(1116, L=1)'])
    print(f'{c:17s} {v["1s"]:.3f},{v["2p(L7, L=3/2)"]:.3f} {"TAK" if a1 else "NIE":4s}   {v["1s"]:.3f} prog {thr(v["1s"]):.3e} {"TAK" if a2 else "NIE":4s}   {v["2p(1116, L=1)"]:.3f} {"TAK" if a3 else "NIE":4s}   {"TAK" if a1 and a2 and a3 else "NIE"}')
    if a1 and a2 and a3: npass.append(c)
print(f'\nH1155u (dokladnie jeden): {"TAK" if len(npass) == 1 else "NIE"} {npass}')
print(f'H1155c (C1): {"TAK" if npass == ["C1 hbar/(2 p1)"] else "NIE"}')
