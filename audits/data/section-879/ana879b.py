# Audit 879 POST HOC (written after ana879.txt): lock on the total phase J_phi = J - (MS1 Phi1 + MS2 Phi2) / (2 pi) (the S3 clock includes the
# Thomas-BMT term), prereg runs re-scored; longer runs (XL_) for censored captures; C 137 spin-scale control (XC_) -> out/ana879b.txt.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); pr = lambda *a: print(*a, flush=True)
HZ = 6.579683920502e9; HC = 1239.84198433; EVH = 27.211386245988; HEV = 4.135667696e-15; REF = {'H': 2466061413.187, 'Ps': 1233607216.4}
def load(p):
    hdr = {}; rows = []; stop = False
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    return hdr, np.array(rows), stop
def summ(p):
    h, q, stop = load(p); n = len(q); nn = round(h['N0']); sp = 'H' if h['M1'] > 2 else 'Ps'
    ch = {(-0.5, 0.5): 'F0', (0.5, 0.5): 'F1'}.get((h['MS1'], h['MS2']), '-')
    if sp == 'Ps' and ch != '-': ch = {'F0': 'p-Ps', 'F1': 'o-Ps'}[ch]
    Jp = q[:, 2] - (h['MS1'] * q[:, 7] + h['MS2'] * q[:, 8]) / (2 * math.pi); k0 = int(0.8 * n)
    J = Jp[k0:].mean(); dr = abs(Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean()); rat = q[k0:, 4].mean() / q[0, 4]
    cls = 'SPADA' if (stop or rat < 0.2) else ('TRZYMA' if rat > 0.8 else 'POSREDNIE'); lock = not stop and dr < 0.002 and abs(J - nn) < 0.005 and cls == 'TRZYMA'
    cap = np.where(np.abs(Jp - nn) < 0.005)[0]; tc = q[cap[0], 1] if len(cap) else float('nan')
    return dict(name=os.path.basename(p)[:-4], sp=sp, ch=ch, n=nn, e=h['E0'], w=h['W'], C=h['C'], cyc=n, Jorb=q[k0:, 2].mean(), Jp=J, dr=dr, rat=rat, cls=cls,
                lock=lock, tc=tc, sp2=(q[k0:, 2] - Jp[k0:]).mean(), Ek=q[k0:, 6].mean(), tend=q[-1, 1])
def row(r): return (f"  {r['name']:12s} {r['sp']:2s} {r['ch']:5s} n {r['n']} e {r['e']:.2f} w {r['w']:.1f} C {r['C']:.0f} obiegi {r['cyc']:6d} t_k {r['tend']:7.0f}  J_orb {r['Jorb']:.6f} "
                    f"spin/2pi {r['sp2']:+.6f}  J_phi {r['Jp']:.6f} dryf {r['dr']:.1e} L_k/L0 {r['rat']:.3f} {r['cls']}  LOCK_phi {'T' if r['lock'] else 'N'}  t_wych {r['tc']:.0f}")
P = {r['name']: r for r in (summ(p) for p in sorted(glob.glob(os.path.join(D, 'out', 'runs', '*.txt'))))}
X = {r['name']: r for r in (summ(p) for p in sorted(glob.glob(os.path.join(D, 'out', 'runs_ph', '*.txt'))))}
pr("=== (1) biegi preregu z blokada na fazie calkowitej J_phi (definicja LOCK jak w preregu, ale na J_phi) ===")
for r in P.values(): pr(row(r))
for arm in ('O', 'W', 'E', 'R'):
    for n in (1, 2):
        s = [r for x, r in P.items() if x.startswith(f"{arm}_") and r['n'] == n]
        pr(f"  {arm} n = {n}: LOCK_phi {sum(r['lock'] for r in s)}/{len(s)}  {[(r['ch'], 'T' if r['lock'] else 'N') for r in s]}")
pr("=== (2) dogrywka XL_ (dluzej) i XC_ (C 137) ===")
for r in X.values(): pr(row(r))
pr("=== (3) skala fazy spinu: spin/2pi na obieg przy C 10 i C 137 (Thomas-BMT ~ 1 / c^2: oczekiwany stosunek (137 / 10)^2 = 187,7) ===")
for ch in ('oPs', 'pPs'):
    a, b = P[f"O_P1_{ch}"], X[f"XC_O_P1_{ch}"]
    pr(f"  O_P1_{ch}: C 10 {a['sp2']:+.6e}, C 137 {b['sp2']:+.6e}, stosunek {a['sp2'] / b['sp2'] if b['sp2'] else float('nan'):.1f}")
pr("=== (4) linia 1S-2S przy C 137 (Ps n = 2 z biegu O przy C 10 -- przy p-Ps spin znosi sie dokladnie, przy o-Ps poprawka n = 2 z C 10 skalowana 1 / 187,7) ===")
for ch in ('pPs', 'oPs'):
    r1, r2 = X[f"XC_O_P1_{ch}"], P[f"O_P2_{ch}"]
    # E_k(n = 2) at C 137: orbital J_orb = 2 + spin/2pi, spin term scaled by (10 / 137)^2; E = -mu / (2 J_orb^2) shift relative to C 10 value
    mu = 0.5; j10 = r2['Jorb']; j137 = r2['Jp'] + r2['sp2'] * (10 / 137) ** 2; E2 = r2['Ek'] - (-mu / (2 * j10 ** 2)) + (-mu / (2 * j137 ** 2))
    dE = E2 - r1['Ek']; f = dE * HZ; ref = REF['Ps']
    pr(f"  {ch}: {f:,.1f} MHz = {HC / (dE * EVH):.4f} nm = {dE * EVH:.6f} eV; wzgl. {f / ref - 1:+.3e} = {(f - ref) * 1e6 * HEV * 1e6:+.1f} ueV".replace(',', ' '))
pr("=== (5) linia 1S-2S wodoru: n = 1 z XL_O_H1 (w 2,0, 1,2e5), n = 2 z O_H2 (w 2,0); czlon spinu C 10 przeskalowany do C 137 w obu (przyblizenie Kepler E = -mu / (2 J_orb^2)) ===")
mu = 1836.15267343 / 1837.15267343; lh = {}
for ch in ('F0', 'F1'):
    E = []
    for r in (X[f"XL_O_H1_{ch}"], P[f"O_H2_{ch}"]):
        j137 = r['Jp'] + r['sp2'] * (10 / 137) ** 2; E.append(r['Ek'] - (-mu / (2 * r['Jorb'] ** 2)) + (-mu / (2 * j137 ** 2)))
    for lab, dE in (('C 10 (surowe)', P[f"O_H2_{ch}"]['Ek'] - X[f"XL_O_H1_{ch}"]['Ek']), ('C 137 (przeskal.)', E[1] - E[0])):
        f = dE * HZ; ref = REF['H']; lh[(ch, lab)] = f
        pr(f"  {ch} {lab}: {f:,.1f} MHz = {HC / (dE * EVH):.4f} nm = {dE * EVH:.6f} eV; wzgl. {f / ref - 1:+.3e} = {(f - ref) * 1e6 * HEV * 1e6:+.1f} ueV".replace(',', ' '))
for lab in ('C 10 (surowe)', 'C 137 (przeskal.)'):
    df = lh[('F1', lab)] - lh[('F0', lab)]; pr(f"  F1 - F0 {lab}: {df:+.3f} MHz = {df * 1e6 * HEV * 1e6:+.4f} ueV")
