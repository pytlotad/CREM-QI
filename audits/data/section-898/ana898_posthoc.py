# Audit 898 POST HOC (after results; not a rule): per arm -- STOP (fall) count and time, final J_phi, J_r, L; whether the chi lock (J_r -> 1/2 or
# n_r + 1/2) holds while J leaves n; early phase (first 10 % of cycles / first 2000 a.u.) direction of L and J.  Reads out/runs via ana898.load.
import os, sys, math, glob, contextlib, io, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
with contextlib.redirect_stdout(io.StringIO()): import ana898 as A
pr = lambda *a: print(*a, flush=True)
rows = []
for p in sorted(glob.glob(os.path.join(A.O, '*.txt'))):
    nm = os.path.basename(p)[:-4]; h, c, stop = A.load(p); r = A.R[nm]
    if 't' not in c or len(c['t']) < 2: rows.append((nm, r, None)); continue
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); t = c['t']
    i2 = np.searchsorted(t, 2000.0); i2 = min(max(i2, 1), len(t) - 1)
    rows.append((nm, r, dict(tl=t[-1], J=Jp[-1], Jr=c['Jr'][-1], L=c['L'][-1], J2=Jp[i2], L2=c['L'][i2], Jr2=c['Jr'][i2], t2=t[i2], fr=abs(c['Jr'][-1] - round(c['Jr'][-1] - 0.5) - 0.5),
                                    Jr_end=c['Jr'][int(0.8 * len(t)):].mean(), stop=stop)))
pr("=== per ramie i q: spadki (STOP r < RCUT), czas, odchylenie J_r od n_r + 1/2 (koniec), J_phi - n (koniec) ===")
for key in sorted({(r['arm'], r['q'], r['k']) for _, r, _ in rows}):
    sel = [(nm, r, d) for nm, r, d in rows if (r['arm'], r['q'], r['k']) == key and d]; st = [d for _, _, d in sel if d['stop']]
    pr(f"  {key[0]} q {key[1]:+6d} k {key[2]}: biegi {len(sel)}, STOP {len(st)} (t mediana {np.median([d['tl'] for d in st]) if st else float('nan'):.0f}, zakres "
       f"{min((d['tl'] for d in st), default=0):.0f}-{max((d['tl'] for d in st), default=0):.0f}); |J_r - (n_r + 1/2)| mediana {np.median([d['fr'] for _, _, d in sel]):.3f};"
       f" |J_phi - n| mediana {np.median([abs(d['J'] - r['n']) for _, r, d in sel]):.3f}")
pr("=== J_r zablokowane (|J_r - (n_r + 1/2)| < 0,02 na koncu) i J utrzymane (|J_phi - n| < 0,01 na koncu, bez STOP) ===")
for key in sorted({(r['arm'], r['q'], r['k']) for _, r, _ in rows}):
    sel = [(r, d) for _, r, d in rows if (r['arm'], r['q'], r['k']) == key and d]
    pr(f"  {key[0]} q {key[1]:+6d} k {key[2]}: J_r przy n_r + 1/2 {sum(d['fr'] < 0.02 for _, d in sel)}/{len(sel)}; J utrzymane {sum(abs(d['J'] - r['n']) < 0.01 and not d['stop'] for r, d in sel)}/{len(sel)};"
       f" oba {sum(d['fr'] < 0.02 and abs(d['J'] - r['n']) < 0.01 and not d['stop'] for r, d in sel)}/{len(sel)}; L koncowe przy STOP {', '.join(f'{d['L']:.2f}' for r, d in sel if d['stop'])}")
pr("=== per bieg: start -> t 2000 -> koniec ===")
for nm, r, d in rows:
    if not d: pr(f"  {nm:22s} brak danych"); continue
    pr(f"  {nm:22s} q {r['q']:+6d} n {r['n']} L0 {r.get('L0', float('nan')):.3f} | t {d['t2']:.0f}: J-n {d['J2'] - r['n']:+.3f} L {d['L2']:.3f} J_r {d['Jr2']:.3f} | koniec t {d['tl']:.0f}: J-n {d['J'] - r['n']:+.3f}"
       f" L {d['L']:.3f} J_r {d['Jr']:.3f} {'STOP' if d['stop'] else ''}")
