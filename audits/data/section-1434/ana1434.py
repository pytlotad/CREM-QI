# Audit 1434: scan for single-particle / absolute constants (S1) and SI-like literals (S2) per file, line, function.
import os, re
ROOT = '/home/teddy/Projekty/CREM-QI'
S1 = re.compile(r'\b(bohrRadius|positroniumBohrRadius|classicalElectronRadius|comptonBarrierRadius|chargeCloudRestRadius|'
                r'reducedComptonWavelength|bohrMagneton|electronGFactor|electronMass|positronMass|nuclearCutoff)\b')
S2 = re.compile(r'(?<![\w.])\d+(\.\d*)?[eE]-(9|[12]\d|30)\b')
FN = re.compile(r'^\s*(?:inline|static|constexpr|template|[\w:<>,\s\*&]+)\b[^;=(]*?\b(\w+)\s*\([^;]*$')
files = [os.path.join('modules', f) for f in sorted(os.listdir(ROOT + '/modules')) if f.endswith('.hpp')] + ['crem_interactions.cpp']
hits = []
for rel in files:
    fn = '[plik]'; depth = 0
    for i, line in enumerate(open(os.path.join(ROOT, rel), errors='replace'), 1):
        code = line.split('//')[0]
        if depth == 0:
            m = FN.match(code)
            if m and m.group(1) not in ('if', 'for', 'while', 'switch', 'return', 'sizeof'): fn = m.group(1)
        for mm in S1.finditer(code): hits.append((rel, i, fn, 'S1', mm.group(1)))
        for mm in S2.finditer(code): hits.append((rel, i, fn, 'S2', mm.group(0)))
        depth += code.count('{') - code.count('}')
        if depth < 0: depth = 0
print('trafienia: %d (S1 %d, S2 %d)' % (len(hits), sum(h[3] == 'S1' for h in hits), sum(h[3] == 'S2' for h in hits)))
byfn = {}
for h in hits: byfn.setdefault((h[0], h[2]), []).append(h)
for k in sorted(byfn):
    print('%s [%s]: %s' % (k[0], k[1], ', '.join('%s %s@%d' % (h[3], h[4], h[1]) for h in byfn[k])))
