# Audit 1335: figures of track 1116 basins / capture (runs of 1335) for Artykul-prototyp.md.  Reuses the SVG helpers of fig1333.py
# (the part before its first figure).  python3 -B fig1335.py -> figures/prototyp/fig1b_dryf_tor1116.svg, fig2b_wychwyt_tor1116.svg
import os, math, numpy as np
_H = os.path.dirname(os.path.abspath(__file__)); _src = open(os.path.join(os.path.dirname(_H), 'section-1333', 'fig1333.py'), encoding='utf-8').read()
exec(_src.split('# ---------- Fig. 1')[0].replace("OUT = []", "OUT = []  # (fig1333 helpers)"))
H = _H; O = os.path.join(H, 'out', 'runs'); OUT = []   # assigned after exec
def cols(fn):
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    return c['t'], c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi)
def rate(t, J, t0=5e3, t1=None):
    u = (t >= t0) & ((t <= t1) if t1 else True); return float(np.polyfit(t[u], J[u], 1)[0])
G = [(80, 'G80'), (90, 'G90'), (95, 'L95'), (140, 'G140'), (150, 'G150'), (155, 'G155'), (160, 'G160')]
V = {}
for ch in ('H_F0', 'Ps_o'):
    for g, nm in G:
        t, J = cols(os.path.join(O, f'{nm}_{ch}.txt')); V[ch, g] = rate(t, J, 5e3, 5e4 if g == 95 else None)
P('== Rys. 1b: v [1/j.a.] tor 1116 (H F0, o-Ps): ' + '; '.join(f'{ch} {g / 100:.2f} {V[ch, g]:+.4e}' for ch in ('H_F0', 'Ps_o') for g, _ in G))
s = Svg(900, 470)
for i, (ch, lab, col, yr, yt) in enumerate((('H_F0', 'wodór F = 0 (U₀ = 2·10⁻⁷ Ha)', C1, (-1.5e-7, 1.5e-7), [-1e-7, -5e-8, 0, 5e-8, 1e-7]),
                                             ('Ps_o', 'o-Ps (U₀ = 4·10⁻⁶ Ha)', C2, (-3e-6, 3e-6), [-3e-6, -2e-6, -1e-6, 0, 1e-6, 2e-6, 3e-6]))):
    x0 = 100 + i * 410
    ax = Axes(s, x0, 70, 320, 300, (0.7, 1.7), yr, [0.8, 1.0, 1.2, 1.4, 1.6], yt, lambda v: f'{v:.1f}'.replace('.', ','), lambda v: sci(v),
              'J na starcie', 'dJ/dt  [1/j.a.]')
    ax.hline(0); ax.vline(1.0, 'n = 1'); ax.vline(1.5, ''); s.text(ax.X(1.5) - 4, ax.y0 + 12, 'J_b = 1,500', 11, 'end', INK2)
    X = ax.X(1.5422); s.add(f'<line x1="{X:.1f}" y1="{ax.y0}" x2="{X:.1f}" y2="{ax.y0 + ax.h}" stroke="{INK2}" stroke-width="1" stroke-dasharray="1 3"/>')
    s.text(X + 4, ax.y0 + ax.h - 8, '1,542 (linia A)', 11, 'start', INK2)
    gg = [g for g, _ in G if not (ch == 'Ps_o' and g == 95)]; k = sum(1 for g in gg if g < 100)
    x = [g / 100 for g in gg]; y = [V[ch, g] for g in gg]
    ax.line(x[:k], y[:k], col); ax.line(x[k:], y[k:], col); ax.dots(x, y, col)
    s.text(x0, 60, lab, 13, 'start', INK, 'bold')
s.text(100, 28, 'Rys. 1b. Dryf J w torze 1116 (local1325, postać P, MODE 1; audyt 1335)', 13, 'start', INK, 'bold')
s.text(100, 440, 'Granica basenów wypada w połowie między poziomami (zero między 1,50 i 1,55: 1,5001 H, 1,5001 o-Ps); w linii A 1,542.', 11, 'start', INK2)
s.text(100, 456, 'F = 1 jak F = 0 i p-Ps jak o-Ps do 0,5 % (poza J 1,50, gdzie tempo ~0). Ps bez startu 0,95 (wychwyt w 1,3·10⁴ j.a., w oknie dopasowania). Osobne skale y.', 11, 'start', INK2)
s.save(os.path.join(FIG, 'fig1b_dryf_tor1116.svg'))

s = Svg(760, 460); ax = Axes(s, 90, 50, 620, 310, (0, 3e5), (0.945, 1.005), [0, 5e4, 1e5, 1.5e5, 2e5, 2.5e5, 3e5], [0.95, 0.96, 0.97, 0.98, 0.99, 1.00],
    lambda v: f'{v / 1e5:.1f}·10⁵'.replace('.', ',') if v else '0', lambda v: f'{v:.2f}'.replace('.', ','), 'czas  [j.a.]', 'J')
ax.hline(1.0)
for ch, col, lab, dy, anc, dx in (('H_F0', C1, 'wodór', -10, 'end', -10), ('Ps_o', C2, 'pozytonium', 18, 'start', 8)):
    t, J = cols(os.path.join(O, f'L95_{ch}.txt')); cap = np.where(np.abs(J - 1) < 0.005)[0]; tc = float(t[cap[0]])
    xb, yb = binned(t, J, 600); ax.line(xb, yb, col)
    X, Y = ax.X(tc), ax.Y(J[cap[0]]); s.add(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="5" fill="{col}" stroke="#ffffff" stroke-width="2"/>')
    s.text(X + dx, Y + dy, f'{lab}: wychwyt {tc:,.0f} j.a.'.replace(',', ' '), 12, anc)
    P(f'  L95 {ch}: wychwyt {tc:.0f} j.a.')
s.text(90, 28, 'Rys. 2b. Wychwyt 0,95 → 1 w torze 1116 (local1325, postać P; audyt 1335)', 13, 'start', INK, 'bold')
s.text(90, 424, 'Kropka: pierwsza chwila |J − 1| < 0,005. Średnie w 600 przedziałach. Ps ma U₀ 20 razy większe niż wodór.', 11, 'start', INK2)
s.text(90, 440, 'Wodór F = 1 jak F = 0 (259 161 j.a.), p-Ps jak o-Ps (12 965 wobec 12 977 j.a.).', 11, 'start', INK2)
s.save(os.path.join(FIG, 'fig2b_wychwyt_tor1116.svg'))
open(os.path.join(H, 'out', 'fig1335.txt'), 'w').write('\n'.join(OUT) + '\n')
