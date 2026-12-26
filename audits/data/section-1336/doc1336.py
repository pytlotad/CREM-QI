# Audit 1336: U0 windows in Artykul-prototyp.md (rules R1-R3 of prereg1336.txt).  No runs; reads the preregs of 1158-1217.
# python3 -B doc1336.py -> out/doc1336.txt (+ out/doc1332_po1336.txt, out/doc1334_po1336.txt; the out files of 1332 / 1334 are restored).
import os, re, glob, subprocess, io
H = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.dirname(H); R = os.path.dirname(os.path.dirname(DATA))
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rd(p): return io.open(p, encoding='utf-8', errors='replace').read()
def sec(n): return os.path.join(DATA, f'section-{n}')
def pre(n): return rd(os.path.join(sec(n), f'prereg{n}.txt'))
DRAFT = rd(os.path.join(R, 'Artykul-prototyp.md'))
MOD = DRAFT[DRAFT.index('## 2. Model'):DRAFT.index('### 2.1. Metody numeryczne')]
MET = DRAFT[DRAFT.index('### 2.1. Metody numeryczne'):DRAFT.index('## 3. Wyniki')]
MHZ_UEV = 4.135667696e-3   # 1 MHz in ueV (h = 4.135667696e-15 eV s)

# ---- R1: every number of the new text literally in its source prereg ----
CHK = [  # (string in the draft, string in the source, audit)
 ('$U_0=10^{-8}$', 'C (U0 1e-8)', 1163), ('$10^{-7}$', 'A (U0 1e-7)', 1158), ('$2\\cdot10^{-7}$', 'odniesienie 1157, U0 2e-7', 1158),
 ('$10^{-6}$ Ha, reszta', 'B (U0 1e-6)', 1158),
 ('najwyżej o 0,0062 MHz', 'roznica +0,0062', 1158), ('najwyżej o 0,0062 MHz', 'roznica -0,0062', 1158),
 ('$=2{,}6\\cdot10^{-5}$ µeV', '+2,6e-5 ueV', 1158), ('(0,0002 MHz przy $10^{-8}$ Ha)', 'roznica +0,0002', 1163),
 ('o 0,0318 MHz', 'roznica +0,0318', 1163), ('$=1{,}3\\cdot10^{-4}$ µeV', '+1,3e-4 ueV', 1163),
 ('rozrzucie okien 0,1965 MHz', 'std okien 0,1965', 1163),
 ('$U_0=2\\cdot10^{-6}$ i $4\\cdot10^{-6}$ Ha, $Q=D/T$', 'KAPPA = KAPR = -2e-6 (k2) lub -4e-6 (k4)', 1204),
 ('1,00005 i 1,00006 (wodór)', 'ZH wodor: k2 Q 1,00005 (D - T -1,833 MHz), k4 1,00006 (-2,179 MHz)', 1204),
 ('1,00008 i 1,00010 (Ps)', 'ZP Ps:    k2 Q 1,00008 (D - T -1,482 MHz', 1204), ('1,00008 i 1,00010 (Ps)', 'k4 1,00010 (-1,847 MHz)', 1204),
 ('$-0{,}033$ i $-0{,}109$ MHz', 'k2 Q 1,000009 (D - T -0,033 MHz), k4 1,000031 (-0,109)', 1205),
 ('$(2,\\tfrac32)$ Ps bez spinu, te same $U_0$', 'KAPPA -2e-6 / -4e-6', 1205),
 ('$-6{,}988$ i $-6{,}825$ MHz', 'k4 Q 1,000061 (D - T -6,988 MHz = -2,89e-2 ueV), k8 1,000059 (-6,825)', 1207),
 ('$4\\cdot10^{-6}$ i $8\\cdot10^{-6}$ Ha, $-6', 'KAPPA -4e-6 (k4) / -8e-6 (k8)', 1207),
 ('$+3655{,}151$ i $+3655{,}221$ MHz', 'UP k2 +3655,151', 1214), ('$+3655{,}151$ i $+3655{,}221$ MHz', 'UP k4 +3655,221', 1214),
 ('($M_S=+1$)', 'UP (+1/2, +1/2) and DN (-1/2, -1/2)', 'J1214'),
 ('stosunek $1+5{,}8\\cdot10^{-7}$', 'k8 / k4 - 1 = +5,8e-7', 1217), ('(każdą wielkość p-Ps liczono przy jednym $U_0$)', 'P1_k4 (+1/2, -1/2) to samo', 1217),
 ('(każdą wielkość p-Ps liczono przy jednym $U_0$)', "('AP_k2', 'k2', .5, -.5)", 'J1214'),
 ('w oknie $[2\\cdot10^{-6};8\\cdot10^{-6}]$ Ha, w którym leżą jego biegi 1325 i 1335 ($4\\cdot10^{-6}$ Ha)', 'KAPPA=-4e-06', 'J1325'),
 ('w oknie $[2\\cdot10^{-6};8\\cdot10^{-6}]$ Ha, w którym leżą jego biegi 1325 i 1335 ($4\\cdot10^{-6}$ Ha)', 'KAPPA=-4e-06', 'J1335'),
]
SRC = {n: pre(n) for n in (1158, 1163, 1204, 1205, 1207, 1214, 1217)}
SRC['J1335'] = rd(os.path.join(sec(1335), 'runs', 'jobs1335.py'))
SRC['J1214'] = rd(os.path.join(sec(1214), 'runs', 'jobs1214.py')); SRC['J1325'] = rd(os.path.join(sec(1325), 'runs', 'jobs1325.py'))
ok1 = True
for d, s, n in CHK:
    a = d in MOD + MET; b = s in SRC[n]; ok1 &= a and b
    P(f'  {"TAK" if a and b else "NIE"}  szkic:{a} zrodlo[{n}]:{b}  {d[:70]!r}')
# differences printed in the draft = differences of the source numbers; MHz -> ueV
ARI = [('$-0{,}346$ MHz', -2.179 - -1.833), ('$-0{,}365$ MHz', -1.847 - -1.482), ('$-0{,}076$ MHz', -0.109 - -0.033),
       ('$+0{,}163$ MHz', -6.825 - -6.988), ('$+0{,}070$ MHz', 3655.221 - 3655.151)]
for d, v in ARI:
    txt = f'{v:+.3f}'.replace('.', '{,}'); a = d in MET and d == f'${txt}$ MHz'; ok1 &= a
    P(f'  {"TAK" if a else "NIE"}  roznica {v:+.4f} MHz = {v * MHZ_UEV:+.3e} ueV  {d!r}')
for d, v in [('$-1{,}43\\cdot10^{-3}$', -0.346), ('$-1{,}51\\cdot10^{-3}$', -0.365), ('$-3{,}1\\cdot10^{-4}$', -0.076),
             ('$+6{,}7\\cdot10^{-4}$', 0.163), ('$+2{,}9\\cdot10^{-4}$', 0.070)]:
    m, e = f'{v * MHZ_UEV:+.2e}'.split('e'); k = len(d.split('{,}')[1].split('\\')[0])
    want = f'${float(m):+.{k}f}'.replace('.', '{,}') + f'\\cdot10^{{{int(e)}}}$'
    a = ('$=' + d[1:]) in MET and d == want; ok1 &= a; P(f'  {"TAK" if a else "NIE"}  {v:+.3f} MHz -> ueV {want!r} szkic {d!r}')
P(f'R1 (GLOWNA) {"TAK" if ok1 else "NIE"} ({len(CHK)} cytatow + {len(ARI)} roznic + 5 przeliczen)')

# ---- R2: old wording gone; new table row: programs exist and are named in the audits' own files ----
ok2 = 'poza oknem niezależności od $U_0$ sprawdzonym dla wodoru' not in DRAFT
P(f'  stare sformulowanie usuniete: {ok2}')
def evidence(n):
    fs = []
    for pat in ('runs/*.sh', 'runs/*.py', '*.sh', 'prereg*.txt', 'PROVENANCE.txt', 'ana*.py', '*.cpp'): fs += glob.glob(os.path.join(sec(n), pat))
    return ''.join(rd(f) for f in fs)
rows = [l for l in MET.splitlines() if l.startswith('| 2 |')]
ok2 &= len(rows) == 1
for l in rows:
    c = [x.strip() for x in l.strip('|').split('|')]
    for ag, pg in zip([g.strip() for g in c[2].split(';')], [g.strip() for g in c[3].split(';')]):
        for nm in re.findall(r'`([a-z]+\d+\.cpp)`', pg):
            ex = bool(glob.glob(os.path.join(DATA, 'section-*', nm)))
            for n in [t.strip() for t in ag.split(',')]:
                hit = nm[:-4] in evidence(n); ok2 &= ex and hit
                P(f'  {n} / {nm}: plik {"jest" if ex else "BRAK"}, wymieniony {hit}')
refs = set(x.strip() for g in re.findall(r'\[([0-9][0-9, ]*)\]', MOD + MET) for x in g.split(','))
P(f'  odwolania w 2 i 2.1: {sorted(refs)}')
P(f'R2 {"TAK" if ok2 else "NIE"}')

# ---- R3: earlier checkers of the draft still pass ----
ok3 = True
for n, pats in ((1332, ['R1 (GLOWNA): 52 / 52 -> TAK']), (1334, ['R1 TAK', 'R2 TAK (48 / 48)', 'R3 TAK'])):
    f = os.path.join(sec(n), 'out', f'doc{n}.txt'); keep = rd(f)
    subprocess.run(['python3', '-B', os.path.join(sec(n), f'doc{n}.py')], capture_output=True, text=True, cwd=sec(n))
    new = rd(f); io.open(os.path.join(H, 'out', f'doc{n}_po1336.txt'), 'w', encoding='utf-8').write(new)
    io.open(f, 'w', encoding='utf-8').write(keep)
    for p in pats: a = p in new; ok3 &= a; P(f'  doc{n}: {p!r} {a}')
P(f'R3 {"TAK" if ok3 else "NIE"}')
io.open(os.path.join(H, 'out', 'doc1336.txt'), 'w', encoding='utf-8').write('\n'.join(OUT) + '\n')
