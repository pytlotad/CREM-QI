# Audit 1196: Fermi-Segre contact (FSEG) on S states with integer L (1S / 2S as L = 1, m_s +1/2), hydrogen F = 0 / F = 1 and Ps p-Ps / o-Ps.
# References (HFC 0): archives runs1126.tar.xz (hydrogen) and runs1190.tar.xz (Ps KF0 / KF1).  RUNS=<dir> python3 -B ana1196.py
import os, tarfile, numpy as np, mpmath as mp
H0 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(H0, 'out', 'runs')); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rows(txt): return [l for l in txt.splitlines() if l and l[0].isdigit()]
def arr(r): return np.array([[float(x) for x in l.split()[:3]] for l in r])
def arch(sec, nm): return tarfile.open(os.path.join(H0, '..', sec, 'runs', f'runs{sec[-4:]}.tar.xz')).extractfile(f'runs/{nm}.txt').read().decode()
REF = {'HC0': ('section-1126', 'C1P_F0'), 'HC1': ('section-1126', 'C1P_F1'), 'HS0': ('section-1126', 'S2P_F0'), 'HS1': ('section-1126', 'S2P_F1'),
       'HM0': ('section-1126', 'C1M_F0'), 'PK0': ('section-1190', 'KF0'), 'PK1': ('section-1190', 'KF1')}
HA = mp.mpf('6.579683920502e9'); C = 137; M1H = mp.mpf('1836.15267343'); MUH = M1H / (M1H + 1); GP, GE, GPS = mp.mpf('5.5856946893'), mp.mpf('2.00231930436'), mp.mpf('2.00233184123')
DJ = {'H': mp.mpf(2) / 3 * GP * GE * MUH**2 / (M1H * C**2), 'P': mp.mpf(2) / 3 * GPS * GPS * mp.mpf(1) / 4 / C**2}; MU = {'H': MUH, 'P': mp.mpf(1) / 2}
SS = {'0': mp.mpf(-3) / 4, '1': mp.mpf(1) / 4}; NN = {'HC': 1, 'HS': 2, 'HM': 1, 'PK': 1}; WIN = {'H': (2.5e4, 5e4), 'P': (5e4, 1e5)}
R = {}
P('== R1: liczba kontaktow / zdarzen; HM0 (L 1, m_s -1/2) wiersze = archiwum 1126 ==')
for k in REF:
    f = open(os.path.join(RUNS, k + '.txt')).read(); c = [l for l in f.splitlines() if l.startswith('# 1196 contacts')]
    nc, ne = (int(c[0].split()[3]), int(c[0].split()[5])) if c else (-1, -1); rf = rows(arch(*REF[k])); rr = rows(f); R[k] = (nc, ne, rr, rf)
    extra = ''
    if k == 'HM0': same = sum(a == b for a, b in zip(rr, rf)); extra = f' | wiersze zgodne z archiwum {same} / {len(rr)}'; R['HMid'] = (same == len(rr) and len(rr) > 0)
    P(f'  {k}: kontakty {nc} zdarzenia {ne}' + extra)
P('== R2: tempo kontaktu / (mu / (2 pi n^3)) = gestosc / |psi_ns(0)|^2 (Fermi-Segre: 2 mu^2 na okres) ==')
for k in ('HC0', 'HC1', 'HS0', 'HS1', 'PK0', 'PK1'):
    a = arr(R[k][2]); tend = a[-1, 1]; q = R[k][0] / tend / float(MU[k[0]] / (2 * mp.pi * NN[k[:2]]**3)); R['r' + k] = q
    P(f'  {k}: kontakty {R[k][0]} do t {tend:.1f} -> tempo / oczekiwane {q:.6f}')
P('== R3: dJ = J(FSEG) - J(archiwum) w oknie, wobec dJ_c = DJ955 SS ==')
for k in ('HC0', 'HC1', 'HS0', 'HS1', 'PK0', 'PK1'):
    a, b = arr(R[k][2]), arr(R[k][3]); m = min(len(a), len(b)); assert np.all(a[:m, 0] == b[:m, 0]); lo, hi = WIN[k[0]]
    u = (a[:m, 1] > lo) & (a[:m, 1] <= hi); d = a[:m, 2][u] - b[:m, 2][u]; h = len(d) // 2; dc = float(DJ[k[0]] * SS[k[2]])
    R['j' + k] = float(np.mean(d)) / dc
    P(f'  {k}: dJ {np.mean(d):+.4e} (polowy {np.mean(d[:h]):+.4e} / {np.mean(d[h:]):+.4e}, sd {np.std(d):.2e}) dJ_c {dc:+.4e} -> {R["j" + k]:.4f}')
P('== R4 (raport): wielkosci wobec pomiarow ==')
def sh(x): return float(mp.mpf(x) * HA)
for pre, n, nm, meas, cit in (('HC', 1, 'wodor 1S F=1 - F=0', 1420.405751768, 'Hellwig i in. 1970'), ('HS', 2, 'wodor 2S F=1 - F=0', 177.5568343, 'Kolachevsky i in. 2009')):
    dj = (R['j' + pre + '1'] * float(DJ['H'] * SS['1']) - R['j' + pre + '0'] * float(DJ['H'] * SS['0'])); nu = float(MUH) * dj / n**3 * float(HA); nf = float(MUH * DJ['H'] * HA) / n**3
    P(f'  {nm}: z dJ {nu:.4f} MHz (wzor {nf:.4f}) wobec {meas} MHz ({cit}): {nu / meas - 1:+.3e} (wzor {nf / meas - 1:+.3e})')
dj = R['jPK1'] * float(DJ['P'] * SS['1']) - R['jPK0'] * float(DJ['P'] * SS['0']); nc = 0.5 * dj * float(HA); na = float(HA) / C**2 / 4
P(f'  Ps 1S kontakt Fermiego z dJ {nc / 1e3:.4f} GHz; + anihilacja wirtualna 1/4 (import, nie w tej galezi kodu) {(nc + na) / 1e3:.4f} GHz wobec 203,38910(74) GHz (Ritter i in. 1984): {(nc + na) / 203389.10 - 1:+.3e}')
a = 1 / mp.mpf('137.035999177'); hb, me, c = mp.mpf('1.054571817e-34'), mp.mpf('9.1093837015e-31'), 299792458
Gp = a**5 * me * c**2 / (2 * hb) * (1 - (5 - mp.pi**2 / 4) * a / mp.pi); Go = a**5 * me * c**2 / (2 * hb) * 4 * (mp.pi**2 - 9) * a / (9 * mp.pi) * (1 - mp.mpf('10.286606') * a / mp.pi)
for k, G, meas, cit, u in (('PK0', Gp, 125.142, 'Al-Ramadhan i Gidley 1994', 1e12), ('PK1', Go, 142.037, 'Vallery i in. 2003', 1e9)):
    tau = float(u / G) / R['r' + k]; P(f'  tau {"p-Ps" if k == "PK0" else "o-Ps"} z tempa kontaktu {tau:.4f} {"ps" if u == 1e12 else "ns"} wobec {meas} ({cit}): {tau / meas - 1:+.3e}')
H = {'s': all(R[k][0] == R[k][1] > 0 for k in ('HC0', 'HC1', 'HS0', 'HS1', 'PK0', 'PK1')) and R['HM0'][0] == 0 and R['HMid'],
     'r': all(abs(R['r' + k] - 1) <= 1e-3 for k in ('HC0', 'HC1', 'PK0', 'PK1')),
     'j': all(abs(R['j' + k] - 1) <= 0.05 for k in ('HC0', 'HC1', 'PK0', 'PK1'))}
for q, t in (('s', 'wybor: kontakt w kazdym cyklu 1S / 2S L 1 m_s +1/2, zero przy m_s -1/2 i HM0 = archiwum'), ('r', 'tempo kontaktu 1S w 1e-3 od mu/(2 pi)'), ('j', 'dJ / dJ_c w 5 % dla HC0, HC1, PK0, PK1')):
    P(f'H1196{q} ({t}): {"TAK" if H[q] else "NIE"}')
P(f'H1196g (GLOWNA: s i j): {"TAK" if H["s"] and H["j"] else "NIE"}')
os.makedirs(os.path.join(H0, 'out'), exist_ok=True); open(os.path.join(H0, 'out', 'ana1196.txt'), 'w').write('\n'.join(OUT) + '\n')
