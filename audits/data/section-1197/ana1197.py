# Audit 1197: FSEG selection in P states (2P1/2 elliptic L = 1, m_s -1/2; 2P3/2 circular L = 2, m_s +1/2), hydrogen F = 0 / F = 1.
# R1 contacts / events and rows = archive 1124 (HFC 0); R2 margin of the rule: x = |Lc| - m_s - 1/2 per cycle, distance of x from the
# nearest rounding edge (l +- 1/2), also for the S lines of 1196 (archive runs1196.tar.xz).  RUNS=<dir> python3 -B ana1197.py
import os, tarfile, numpy as np
H0 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(H0, 'out', 'runs')); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rows(txt): return [l for l in txt.splitlines() if l and l[0].isdigit()]
def arch(sec, nm): return tarfile.open(os.path.join(H0, '..', sec, 'runs', f'runs{sec[-4:]}.tar.xz')).extractfile(f'runs/{nm}.txt').read().decode()
def ms2(txt): h = [l for l in txt.splitlines() if l.startswith('# 871 ')][0].split(); return float(h[h.index('MS2') + 1])
def margin(txt):
    Lc = np.array([float(l.split()[4]) for l in rows(txt)]); x = np.abs(Lc) - ms2(txt) * np.sign(Lc) - 0.5; l = np.round(x)
    return int(l.min()), int(l.max()), float(np.min(0.5 - np.abs(x - l)))
REF = {'NP0': 'N_F0', 'NP1': 'N_F1', 'PP0': 'P_F0', 'PP1': 'P_F1'}; R = {}
P('== R1: kontakty / zdarzenia; wiersze = archiwum 1124 (HFC 0) ==')
for k, a in REF.items():
    f = open(os.path.join(RUNS, k + '.txt')).read(); c = [l for l in f.splitlines() if l.startswith('# 1196 contacts')]
    nc, ne = (int(c[0].split()[3]), int(c[0].split()[5])) if c else (-1, -1); rr, rf = rows(f), rows(arch('section-1124', a)); same = sum(x == y for x, y in zip(rr, rf))
    R[k] = (nc, ne, same, len(rr)); P(f'  {k}: kontakty {nc} zdarzenia {ne} | wiersze zgodne {same} / {len(rr)} (archiwum {len(rf)})')
P('== R2: zapas reguly: l = round(|Lc| - m_s - 1/2), najmniejsza odleglosc od krawedzi zaokraglenia ==')
for k in REF: lo, hi, mg = margin(open(os.path.join(RUNS, k + '.txt')).read()); R['m' + k] = (lo, hi, mg); P(f'  {k}: l {lo}..{hi}, zapas {mg:.4f}')
for k in ('HC0', 'HC1', 'HS0', 'HS1', 'PK0', 'PK1'): lo, hi, mg = margin(arch('section-1196', k)); R['m' + k] = (lo, hi, mg); P(f'  1196 {k}: l {lo}..{hi}, zapas {mg:.4f}')
H = {'z': all(R[k][0] == 0 and R[k][1] > 0 and R[k][2] == R[k][3] > 0 for k in REF), 'm': all(R['m' + k][0] == R['m' + k][1] == 1 and R['m' + k][2] >= 0.4 for k in REF)}
P(f'H1197z (zero kontaktow, wiersze = archiwum w NP0, NP1, PP0, PP1): {"TAK" if H["z"] else "NIE"}')
P(f'H1197m (l = 1 w kazdym cyklu, zapas >= 0,4): {"TAK" if H["m"] else "NIE"}')
P(f'H1197g (GLOWNA = z): {"TAK" if H["z"] else "NIE"}')
os.makedirs(os.path.join(H0, 'out'), exist_ok=True); open(os.path.join(H0, 'out', 'ana1197.txt'), 'w').write('\n'.join(OUT) + '\n')
