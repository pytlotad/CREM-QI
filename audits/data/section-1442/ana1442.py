# Audit 1442: loop-sector scan. P0 = functions whose body has magneticDipoleRadius or identifier softening; P1 = one call level.
import os, re
ROOT = '/home/teddy/Projekty/CREM-QI'
PAT = {
 'S1': re.compile(r'\b(bohrRadius|positroniumBohrRadius|classicalElectronRadius|comptonBarrierRadius|chargeCloudRestRadius|'
                  r'reducedComptonWavelength|bohrMagneton|electronGFactor|electronMass|positronMass|nuclearCutoff|pairNuclearCutoffRadius)\b'),
 'S2': re.compile(r'(?<![\w.])\d+(\.\d*)?[eE]-(9|[12]\d|30)\b'),
 'S3': re.compile(r'\b(separationFloor|isPositronium|defaultPair)\b|activePair\s*=='),
 'S4': re.compile(r'\b(firstMagneticMoment|firstCharge|firstMass|firstGyromagneticRatioOf)\b'),
}
FN = re.compile(r'^\s*(?:inline|static|constexpr|template|[\w:<>,\s\*&]+)\b[^;=(]*?\b(\w+)\s*\([^;]*$')
SKIP = {'if', 'for', 'while', 'switch', 'return', 'sizeof'}
files = [os.path.join('modules', f) for f in sorted(os.listdir(ROOT + '/modules')) if f.endswith('.hpp')]
funcs = []   # (file, name, start, end, [(lineno, code)])
for rel in files:
    cur = None; depth = 0
    for i, line in enumerate(open(os.path.join(ROOT, rel), errors='replace'), 1):
        code = line.split('//')[0]
        if depth == 0:
            m = FN.match(code)
            if m and m.group(1) not in SKIP:
                if cur: funcs.append(cur)
                cur = [rel, m.group(1), i, i, []]
        if cur is not None:
            cur[4].append((i, code)); cur[3] = i
        depth += code.count('{') - code.count('}')
        if depth < 0: depth = 0
    if cur: funcs.append(cur)
names = {}
for f in funcs: names.setdefault(f[1], []).append(f)
P0 = [f for f in funcs if any('magneticDipoleRadius' in c or re.search(r'\bsoftening\b', c) for _, c in f[4])]
p0keys = {(f[0], f[1], f[2]) for f in P0}
called = set()
for f in P0:
    for _, c in f[4]:
        for mm in re.finditer(r'\b(\w+)\s*\(', c):
            if mm.group(1) in names and mm.group(1) not in SKIP: called.add(mm.group(1))
P1 = [g for n in sorted(called) for g in names[n] if (g[0], g[1], g[2]) not in p0keys]
def hits(f):
    out = []
    for i, c in f[4]:
        for k, p in PAT.items():
            for mm in p.finditer(c): out.append((i, k, mm.group(0).strip()))
    return out
for lab, L in (('P0', P0), ('P1', P1)):
    print('== %s: %d funkcji' % (lab, len(L)))
    for f in L:
        h = hits(f)
        print('  %s [%s] %d-%d: %s' % (f[0], f[1], f[2], f[3], ', '.join('%s %s@%d' % (k, v, i) for i, k, v in h) if h else '-'))
tot = [(lab, f[0], f[1]) + x for lab, L in (('P0', P0), ('P1', P1)) for f in L for x in hits(f)]
print('trafienia: %d (S1 %d, S2 %d, S3 %d, S4 %d)' % (len(tot), *[sum(t[4] == k for t in tot) for k in ('S1', 'S2', 'S3', 'S4')]))
