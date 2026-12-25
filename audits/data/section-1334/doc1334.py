# Audit 1334: checks of the "2.1. Metody numeryczne" section of Artykul-prototyp.md (rules R1-R3 of prereg1334.txt).
# python3 -B doc1334.py -> out/doc1334.txt.  R4 = ../section-1332/doc1332.py, run separately.
import os, re, glob, subprocess, io
H = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.dirname(H); R = os.path.dirname(os.path.dirname(DATA))
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rd(p): return io.open(p, encoding='utf-8', errors='replace').read()
DRAFT = rd(os.path.join(R, 'Artykul-prototyp.md'))
MET = DRAFT[DRAFT.index('### 2.1. Metody numeryczne'):DRAFT.index('## 3. Wyniki')]
RES = DRAFT[DRAFT.index('## 3. Wyniki'):DRAFT.index('## 4. Czego')]

def expand(tok):
    tok = tok.strip()
    if '–' in tok: a, b = tok.split('–'); return [str(k) for k in range(int(a), int(b) + 1)]
    return [tok]
def sec(n): return os.path.join(DATA, f'section-{n}')
def evidence(n):   # text of the audit's own files that name programs
    fs = []
    for pat in ('runs/*.sh', 'runs/*.py', '*.sh', 'prereg*.txt', 'PROVENANCE.txt', 'ana*.py', '*.cpp'):
        fs += glob.glob(os.path.join(sec(n), pat))
    return ''.join(rd(f) for f in fs), fs
def prog_exists(name): return glob.glob(os.path.join(DATA, 'section-*', name))

# ---- R1: table rows (audit groups ; program groups) ----
rows = [l for l in MET.splitlines() if re.match(r'\| 3\.\d \|', l)]
P(f'== R1: {len(rows)} wierszy tabeli')
ok1 = True; covered = set()
for l in rows:
    c = [x.strip() for x in l.strip('|').split('|')]
    auds = [g.strip() for g in c[2].split(';')]; progs = [g.strip() for g in c[3].split(';')]
    if len(auds) != len(progs): P(f'  NIE (liczba grup) {l}'); ok1 = False; continue
    for ag, pg in zip(auds, progs):
        ns = [k for t in ag.split(',') for k in expand(t)]; covered.update(t.strip() for t in ag.split(','))
        if pg.startswith('offline'):
            for n in ns:
                bad = os.path.isdir(os.path.join(sec(n), 'runs')) or glob.glob(os.path.join(sec(n), 'local*.cpp'))
                P(f'  {n}: offline -> {"NIE" if bad else "TAK"}'); ok1 &= not bad
            continue
        names = re.findall(r'`([a-z]+\d+\.cpp)`', pg)
        if '–' in pg:   # `local882.cpp`–`local888.cpp`
            a, b = [int(re.search(r'\d+', x).group()) for x in names]; names = [f'local{k}.cpp' for k in range(a, b + 1)]
        for nm in names:
            ex = prog_exists(nm); base = nm[:-4]
            hit = [n for n in ns if os.path.isdir(sec(n)) and base in evidence(n)[0]]
            okp = bool(ex) and bool(hit); ok1 &= okp
            P(f'  {ag} / {nm}: plik {"jest" if ex else "BRAK"}; wymieniony w audytach {hit} -> {"TAK" if okp else "NIE"}')
P(f'R1 {"TAK" if ok1 else "NIE"}')

# ---- R2: switch names and values literally in sources ----
def jobs(n, *a):
    return subprocess.run(['python3', '-B', os.path.join(sec(n), 'runs', f'jobs{n}.py'), *a], capture_output=True, text=True, cwd=H).stdout
J1325 = jobs(1325, 'A', '/S') + jobs(1325, 'B', '/S'); J1273 = jobs(1273); J1275 = jobs(1275)
L878 = rd(os.path.join(sec(878), 'local878.cpp')); L1325 = rd(os.path.join(sec(1325), 'local1325.cpp'))
L1104 = rd(os.path.join(sec(1104), 'local1104.cpp')) if os.path.exists(os.path.join(sec(1104), 'local1104.cpp')) else ''
CHK = [
 ('`C`', 'envd("C", 10.0)', L878), ('$C=10$', 'envd("C", 10.0)', L878), ('C=137', 'C=137', J1325 + J1273 + J1275),
 ('Rungego–Kutty 4', '// RK4', L878 + L1325), ('`H`', 'envd("H", 0.005)', L878), ('0,005 j.a.', 'envd("H", 0.005)', L878),
 ('0,0025 j.a.', 'H=0.0025', J1325), ('`DX`', 'DX', L878), ('`W`', '"W"', L878), ('`TAUEX`', 'TAUEX', L878), ('`GAM`', 'GAM', L878),
 ('jeden cykl orbity (perycentrum lub pełny obrót)', 'one line per cycle (pericentre if E0 >= 0.1, else angular revolution of r)', L878),
 ('identyczne bajtowo', 'output identical to', L1325),
 ('`MODE 0`', 'MODE 0: non-relativistic, instantaneous Coulomb', L878),
 ('\\mathbf F=\\kappa\\nabla\\,\\mathrm{Re}[\\psi(\\mathbf r)e^{-i\\varphi_s}]', 'F = KAPPA grad Re[psi(r) e^{-i phi_s}]', L878),
 ('`CLOCK 3`, $d\\varphi/dt=\\sum_i\\mathbf p_i\\cdot\\mathbf v_i$', 'CLOCK 3 (default) d phi/dt = sum p_i.v_i', L878),
 ('$\\sum_i m_{s,i}\\Omega_{z,i}$', 'minus sum m_i Omega_z,i (Thomas-BMT)', L878),
 ('`W=2.0`, `DX=0.4000`', 'W=2.0 DX=0.4000', J1273 + J1275), ('`W=4.0`, `DX=0.8000`', 'W=4.0 DX=0.8000', J1273 + J1275),
 ('`H=0.005`', 'H=0.005', J1275), ('`FORM 1`', 'FORM 1: phase guidance', L1325),
 ('$V=U_0\\cos(\\arg\\psi-\\varphi)$', 'V = U0 cos(arg psi(r) - phi)', L1325), ('$U_0=-\\kappa$', 'U0 = -KAPPA', L1325),
 ('niezależna od amplitudy', 'the force does not depend on the field amplitude', L1325),
 ('`BETA=0`', 'BETA=0', J1325), ('`WAUTO 1`: $W=a_0/(2\\mu)$, $DX=W/5$', 'W = hbar/(2 mu alpha c)\n//   = a0/(2 mu) = 0.5 (M1 + M2)/(M1 M2) a.u. (unit charges), DX = W/5', L1325),
 ('`SSD`, pole dipola partnera w BMT', 'the field of the\n//   partner magnetic dipole', L1325), ('`ANN`', 'ANN (default 0', L1325),
 ('`DUMPF` / `LOADF`', 'BOXF / DUMPF / LOADF', L1325),
 ('`RCAN`, kanoniczny pęd Darwina w zegarze $\\chi$', 'uses the canonical Darwin relative momentum', rd(os.path.join(sec(1244), 'local1244.cpp'))),
 ('`MODE 1`', 'Base program MODE 1 from 901: EFIX 1 CANON 1 XRET 1 LL 1 SRET 1 SAVG 1', L1325),
 ('(`XRET 1`)', 'XRET=1', J1325), ('(`LL 1`)', 'LL=1', J1325), ('(`SRET 1`, `SAVG 1`)', 'SRET=1 SAVG=1', J1325),
 ('(`RCLK 1`)', 'RCLK 1: d phi_r/dt = (p_rel.r^)(v_rel.r^) (radial action)', L1325),
 ('$-\\pi/2$ w każdym\n  punkcie zwrotnym (`MAS 1`)', 'MAS 1: phi_r -= pi/2 at every radial turning point', L1325),
 ('`GAM=7.559e-9`', 'GAM=7.559e-9', J1325), ('`KAPPA=-2e-07`', 'KAPPA=-2e-07', J1325),
 ('`GAM=3.781558e-09`', 'GAM=3.781558e-09', J1325), ('`KAPPA=-4e-06`', 'KAPPA=-4e-06', J1325), ('`H=0.0025`', 'H=0.0025', J1325),
 ('$F=0$: $-\\tfrac12,+\\tfrac12$', 'MS1=-0.5 MS2=0.5', J1325), ('$F=1$: $+\\tfrac12,+\\tfrac12$', 'MS1=0.5 MS2=0.5', J1325),
 ('$J_{orb}=J_{tot}+L_{cm}\\,p$ (od audytu 1112', 'J_orb = J_tot + Lcm p', rd(os.path.join(R, 'audits', '2026-09-10-para-ortho-after-dipole-fix.txt'))),
 ('`EJs`', 'EJs = cycle time\n//   mean of EJ with gamma - 1 computed without cancellation', L1325), ('`CMD 1`', 'CMD 1 appends', L1325),
 ('0,01–0,02 MHz dla $2P$ wodoru [1114]', 'Linia 2P z biegu ma blad odczytu 0,01 - 0,02 MHz', rd(os.path.join(R, 'audits', '2026-09-10-para-ortho-after-dipole-fix.txt'))),
 ('$t=5\\cdot10^3$ j.a.', 't0=5e3', rd(os.path.join(sec(1333), 'fig1333.py'))),
]
ok2 = True
for d, src_s, src in CHK:
    a = d in MET; b = src_s in src; ok2 &= a and b
    P(f'  {"TAK" if a and b else "NIE"}  szkic:{a} zrodlo:{b}  {d[:60]!r}')
P(f'R2 {"TAK" if ok2 else "NIE"} ({sum(1 for d, s_, x in CHK if d in MET and s_ in x)} / {len(CHK)})')

# ---- R3: every reference of 3.1-3.4 covered by the table ----
refs = set(x.strip() for g in re.findall(r'\[([0-9][0-9, –-]*)\]', RES) for x in g.split(','))
miss = sorted(refs - covered - {'1333'})
P(f'== R3: odwolania w 3.1-3.4: {len(refs)} (bez [1333] -- odwolanie do rysunkow); brak w tabeli: {miss}')
P(f'R3 {"TAK" if not miss else "NIE"}')
io.open(os.path.join(H, 'out', 'doc1334.txt'), 'w', encoding='utf-8').write('\n'.join(OUT) + '\n')
