# Audit 1333: figures for Artykul-prototyp.md from saved runs (1273, 1275, 1325).  numpy + hand-written SVG.
# python3 -B fig1333.py -> ../../../figures/prototyp/fig{1,2,3}_*.svg and out/fig1333.txt (rules R1, R2 of prereg1333.txt).
import os, math, re, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.dirname(H); REPO = os.path.dirname(os.path.dirname(DATA))
FIG = os.path.join(REPO, 'figures', 'prototyp'); os.makedirs(FIG, exist_ok=True); os.makedirs(os.path.join(H, 'out'), exist_ok=True)
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
C1, C2, INK, INK2, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e3e3e3'

def load878(p):   # as ana1273 / ana1275: J_phi = J - (MS1 Phi1 + MS2 Phi2) / 2 pi
    hdr, rows = {}, []
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return hdr, q[:, 1], q[:, 2] - (hdr['MS1'] * q[:, 7] + hdr['MS2'] * q[:, 8]) / (2 * math.pi)
def drift(t, Jp, t0=5e3):
    u = t >= t0; return float(np.polyfit(t[u], Jp[u], 1)[0])
def cols1325(fn):   # as ana1325
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    return c['t'], c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi)
def binned(x, y, n=500):
    e = np.linspace(x[0], x[-1], n + 1); k = np.clip(np.searchsorted(e, x, side='right') - 1, 0, n - 1)
    s = np.bincount(k, y, n); c = np.bincount(k, None, n); m = c > 0; xc = 0.5 * (e[1:] + e[:-1])
    return xc[m], s[m] / c[m]

class Svg:
    def __init__(s, w, h): s.w, s.h, s.el = w, h, []
    def add(s, x): s.el.append(x)
    def text(s, x, y, t0, size=12, anchor='start', color=INK, weight='normal', rot=None):
        t = t0.replace('&', '&amp;').replace('<', '&lt;')
        tr = f' transform="rotate({rot} {x:.1f} {y:.1f})"' if rot else ''
        s.add(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}" fill="{color}" font-weight="{weight}"{tr}>{t}</text>')
    def save(s, fn):
        open(fn, 'w', encoding='utf-8').write(f'<svg xmlns="http://www.w3.org/2000/svg" width="{s.w}" height="{s.h}" viewBox="0 0 {s.w} {s.h}" '
            f'font-family="Helvetica, Arial, sans-serif"><rect width="100%" height="100%" fill="#ffffff"/>' + ''.join(s.el) + '</svg>\n')

class Axes:
    def __init__(s, svg, x0, y0, w, h, xr, yr, xt, yt, xfmt, yfmt, xlabel, ylabel):
        s.svg, s.x0, s.y0, s.w, s.h, s.xr, s.yr = svg, x0, y0, w, h, xr, yr
        for v in yt:
            Y = s.Y(v); svg.add(f'<line x1="{x0}" y1="{Y:.1f}" x2="{x0 + w}" y2="{Y:.1f}" stroke="{GRID}" stroke-width="1"/>')
            svg.text(x0 - 6, Y + 4, yfmt(v), 11, 'end', INK2)
        for v in xt:
            X = s.X(v); svg.add(f'<line x1="{X:.1f}" y1="{y0 + h}" x2="{X:.1f}" y2="{y0 + h + 4}" stroke="{INK2}" stroke-width="1"/>')
            svg.text(X, y0 + h + 17, xfmt(v), 11, 'middle', INK2)
        svg.add(f'<line x1="{x0}" y1="{y0 + h}" x2="{x0 + w}" y2="{y0 + h}" stroke="{INK2}" stroke-width="1"/>')
        svg.text(x0 + w / 2, y0 + h + 36, xlabel, 12, 'middle', INK)
        svg.text(x0 - 64, y0 + h / 2, ylabel, 12, 'middle', INK, rot=-90)
    def X(s, v): return s.x0 + (v - s.xr[0]) / (s.xr[1] - s.xr[0]) * s.w
    def Y(s, v): return s.y0 + s.h - (v - s.yr[0]) / (s.yr[1] - s.yr[0]) * s.h
    def line(s, x, y, color, width=2, dash=None):
        pts = ' '.join(f'{s.X(a):.1f},{s.Y(b):.1f}' for a, b in zip(x, y)); d = f' stroke-dasharray="{dash}"' if dash else ''
        s.svg.add(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round"{d}/>')
    def dots(s, x, y, color, r=4.5):
        for a, b in zip(x, y): s.svg.add(f'<circle cx="{s.X(a):.1f}" cy="{s.Y(b):.1f}" r="{r}" fill="{color}" stroke="#ffffff" stroke-width="2"/>')
    def vline(s, v, label, color=INK2):
        X = s.X(v); s.svg.add(f'<line x1="{X:.1f}" y1="{s.y0}" x2="{X:.1f}" y2="{s.y0 + s.h}" stroke="{color}" stroke-width="1" stroke-dasharray="4 3"/>')
        s.svg.text(X + 4, s.y0 + 12, label, 11, 'start', INK2)
    def hline(s, v, color=INK2):
        Y = s.Y(v); s.svg.add(f'<line x1="{s.x0}" y1="{Y:.1f}" x2="{s.x0 + s.w}" y2="{Y:.1f}" stroke="{color}" stroke-width="1"/>')

SUP = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')
def sci(v, d=0):
    if v == 0: return '0'
    m, e = f'{v:.{d}e}'.split('e'); return (m.replace('-', '−').replace('.', ',') + '·10' + str(int(e)).translate(SUP))
def nice_ticks(lo, hi):
    e = 10 ** math.floor(math.log10(hi - lo))
    for st in (e / 5, e / 2, e, 2 * e, 5 * e):
        k = np.arange(math.ceil(lo / st), math.floor(hi / st) + 1) * st
        if len(k) <= 5: return [float(x) for x in k]

# ---------- Fig. 1: drift rate v(J) ----------
R73 = os.path.join(DATA, 'section-1273', 'out', 'runs'); R75 = os.path.join(DATA, 'section-1275', 'out', 'runs')
starts = [(R75, 'G30'), (R75, 'G50'), (R75, 'G80'), (R75, 'G90'), (R73, 'G140'), (R73, 'G145'), (R73, 'G150'), (R73, 'G155'), (R73, 'G160')]
V = {}
for ch in ('H_F0', 'H_F1', 'P_oPs', 'P_pPs'):
    for d, g in starts:
        h, t, Jp = load878(os.path.join(d, f'{g}_{ch}.txt')); V[ch, g] = (h['N0'], drift(t, Jp))
P('== Rys. 1: v(J_phi) [1/j.a.] (dopasowanie liniowe od t 5e3, jak ana1273 / ana1275)')
for ch in ('H_F0', 'H_F1', 'P_oPs', 'P_pPs'):
    P(f'  {ch}: ' + '; '.join(f'{V[ch, g][0]:.2f} {V[ch, g][1]:+.4e}' for _, g in starts))
def jb(ch):
    a, b = V[ch, 'G150'], V[ch, 'G155']; return a[0] - a[1] * (b[0] - a[0]) / (b[1] - a[1])
JB = {ch: jb(ch) for ch in ('H_F0', 'H_F1', 'P_oPs', 'P_pPs')}
P('  J_b (zero miedzy 1,50 i 1,55): ' + ', '.join(f'{k} {v:.4f}' for k, v in JB.items()))
s = Svg(760, 470); ax = Axes(s, 90, 50, 620, 340, (0.2, 1.7), (-6e-8, 6e-8), [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6],
    [-6e-8, -4e-8, -2e-8, 0, 2e-8, 4e-8, 6e-8], lambda v: f'{v:.1f}'.replace('.', ','), lambda v: sci(v), 'J na starcie (działanie / ħ)', 'tempo dryfu dJ/dt  [1/j.a.]')
ax.hline(0); ax.vline(1.0, 'n = 1'); ax.vline(JB['H_F0'], f'J_b = {JB["H_F0"]:.4f} (H), {JB["P_oPs"]:.4f} (Ps)'.replace('.', ','))
for ch, col, lab in (('H_F0', C1, 'wodór'), ('P_oPs', C2, 'pozytonium')):
    x = [V[ch, g][0] for _, g in starts]; y = [V[ch, g][1] for _, g in starts]
    ax.line(x[:4], y[:4], col, 2); ax.line(x[4:], y[4:], col, 2); ax.dots(x, y, col)
    s.text(ax.X(x[-1]) + 8, ax.Y(y[-1]) + 4, lab, 12, 'start', INK)
s.text(90, 28, 'Rys. 1. Dryf działania J ku najbliższemu poziomowi (program local878, MODE 0, C 137; audyty 1273, 1275)', 13, 'start', INK, 'bold')
s.text(90, 444, 'Poniżej 1 i między 1 a J_b dryf ku n = 1, powyżej J_b ku n = 2. Wodór F = 1 jak F = 0, p-Ps jak o-Ps (do 4 cyfr).', 11, 'start', INK2)
s.text(90, 460, 'Przy J 0,3 i 0,5 tempo jest rzędu 10⁻¹¹–10⁻¹² (na tej skali zero).', 11, 'start', INK2)
s.save(os.path.join(FIG, 'fig1_dryf.svg'))

# ---------- Fig. 2: capture from J 0.95 ----------
P('== Rys. 2: wychwyt z J 0,95 (L95)')
s = Svg(760, 440); ax = Axes(s, 90, 50, 620, 310, (0, 6e5), (0.945, 1.005), [0, 1e5, 2e5, 3e5, 4e5, 5e5, 6e5], [0.95, 0.96, 0.97, 0.98, 0.99, 1.00],
    lambda v: f'{v / 1e5:.0f}·10⁵' if v else '0', lambda v: f'{v:.2f}'.replace('.', ','), 'czas  [j.a.]', 'J')
ax.hline(1.0)
TC = {}
for ch, col, lab in (('H_F0', C1, 'wodór'), ('P_oPs', C2, 'pozytonium')):
    h, t, Jp = load878(os.path.join(R75, f'L95_{ch}.txt')); cap = np.where(np.abs(Jp - 1) < 0.005)[0]; TC[ch] = float(t[cap[0]])
    x, y = binned(t, Jp, 600); ax.line(x, y, col, 2)
    Y = ax.Y(Jp[cap[0]]); X = ax.X(TC[ch]); s.add(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="5" fill="{col}" stroke="#ffffff" stroke-width="2"/>')
    s.text(X + 8, Y + 18, f'{lab}: wychwyt {TC[ch]:,.0f} j.a.'.replace(',', ' '), 12, 'start', INK)
    P(f'  {ch}: chwila wychwytu (|J_phi - 1| < 0,005) {TC[ch]:.0f} j.a.; J koniec {Jp[-1]:.6f}')
for ch in ('H_F1', 'P_pPs'):
    h, t, Jp = load878(os.path.join(R75, f'L95_{ch}.txt')); cap = np.where(np.abs(Jp - 1) < 0.005)[0]; P(f'  {ch}: {float(t[cap[0]]):.0f} j.a.')
s.text(90, 28, 'Rys. 2. Wychwyt na poziom n = 1 ze startu J = 0,95 (program local878, MODE 0; audyt 1275)', 13, 'start', INK, 'bold')
s.text(90, 420, 'Kropka: pierwsza chwila |J − 1| < 0,005. Średnie w 600 przedziałach czasu. Wodór F = 1 i p-Ps jak F = 0 i o-Ps (do 0,1 %).', 11, 'start', INK2)
s.save(os.path.join(FIG, 'fig2_wychwyt.svg'))

# ---------- Fig. 3: J after the photon jump (1325) ----------
P('== Rys. 3: <J> - 1 po skoku 2P -> 1S (1325), okno 1e5 - 3e5')
R25 = os.path.join(DATA, 'section-1325', 'out', 'runs')
s = Svg(840, 570)
pan = [('H_F0', 'wodór F = 0'), ('H_F1', 'wodór F = 1'), ('Ps_p', 'p-Ps'), ('Ps_o', 'o-Ps')]
for i, (ch, lab) in enumerate(pan):
    tJ, JJ = cols1325(os.path.join(R25, f'J_{ch}.txt')); tR, JR = cols1325(os.path.join(R25, f'R_{ch}.txt'))
    mJ = float(JJ[(tJ >= 1e5) & (tJ <= 3e5)].mean() - 1); mR = float(JR[(tR >= 1e5) & (tR <= 3e5)].mean() - 1)
    P(f'  {ch}: J {mJ:+.3e}, R {mR:+.3e}')
    xJ, yJ = binned(tJ, JJ - 1, 300); xR, yR = binned(tR, JR - 1, 300)
    u = (xJ >= 2e4); lo = min(yJ[u].min(), yR[xR >= 2e4].min()); hi = max(yJ[u].max(), yR[xR >= 2e4].max())
    e = 10 ** math.floor(math.log10(max(abs(lo), abs(hi)))); lo = math.floor(lo / e) * e; hi = math.ceil(hi / e) * e
    if lo == hi: lo, hi = lo - e, hi + e
    x0 = 110 + (i % 2) * 390; y0 = 96 + (i // 2) * 230
    ax = Axes(s, x0, y0, 300, 150, (0, 3e5), (lo, hi), [0, 1e5, 2e5, 3e5], nice_ticks(lo, hi),
              lambda v: f'{v / 1e5:.0f}·10⁵' if v else '0', lambda v: sci(v, 0), 'czas  [j.a.]', '⟨J⟩ − 1')
    ax.line(xJ, np.clip(yJ, lo, hi), C1, 2); ax.line(xR, np.clip(yR, lo, hi), C2, 2, '5 5')
    s.text(x0, y0 - 10, lab, 13, 'start', INK, 'bold')
s.text(90, 28, 'Rys. 3. Blokada n = 1 po skoku 2P → 1S w polu zostawionym przez 2P (tor 1116; audyt 1325)', 13, 'start', INK, 'bold')
s.add(f'<line x1="90" y1="44" x2="114" y2="44" stroke="{C1}" stroke-width="2"/>'); s.text(120, 48, 'skok: pole i fazy po 2P', 12)
s.add(f'<line x1="300" y1="44" x2="324" y2="44" stroke="{C2}" stroke-width="2" stroke-dasharray="5 5"/>'); s.text(330, 48, 'ten sam start w pustym polu', 12)
s.text(90, 538, 'Średnie w 300 przedziałach; skala y z t ≥ 2·10⁴ j.a. (pierwsze obiegi przycięte). Każdy panel ma własną skalę osi y.', 11, 'start', INK2)
s.text(90, 554, 'W wodorze krzywe się pokrywają (przerywana leży na ciągłej); średnie z okna 1·10⁵–3·10⁵ j.a. w tekście szkicu.', 11, 'start', INK2)
s.save(os.path.join(FIG, 'fig3_skok.svg'))

# ---------- R1 ----------
ref = {('H_F0', 'G140'): -2.455e-08, ('H_F0', 'G145'): -1.759e-08, ('H_F0', 'G150'): -8.961e-09, ('H_F0', 'G155'): 1.667e-09, ('H_F0', 'G160'): 1.493e-08,
       ('P_oPs', 'G140'): -4.944e-08, ('P_oPs', 'G145'): -3.544e-08, ('P_oPs', 'G150'): -1.819e-08, ('P_oPs', 'G155'): 3.214e-09, ('P_oPs', 'G160'): 3.001e-08,
       ('H_F0', 'G80'): 4.855e-09, ('H_F0', 'G90'): 2.126e-08, ('P_oPs', 'G80'): 9.712e-09, ('P_oPs', 'G90'): 4.273e-08,
       ('H_F0', 'G30'): -1.244e-12, ('H_F0', 'G50'): 4.096e-11, ('P_oPs', 'G30'): -3.147e-12, ('P_oPs', 'G50'): 8.138e-11}
ok_v = all(abs(V[k][1] - r) <= 5e-4 * abs(r) for k, r in ref.items())
ok_b = abs(JB['H_F0'] - 1.5422) <= 1e-4 and abs(JB['P_oPs'] - 1.5425) <= 1e-4
P(f'R1 v(J) = ana1273 / ana1275 (4 cyfry, 18 wartosci): {ok_v}; J_b: {ok_b}; chwile wychwytu: H {TC["H_F0"]:.0f} (384367), o-Ps {TC["P_oPs"]:.0f} (193325)')
open(os.path.join(H, 'out', 'fig1333.txt'), 'w').write('\n'.join(OUT) + '\n')
