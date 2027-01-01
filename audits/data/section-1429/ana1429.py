# Audit 1429: species gates in the whole engine (U1 scan, U2 probe table, U3 switches in the import table, R = L3 report).
import glob, os, re, sys
ROOT = '/home/teddy/Projekty/CREM-QI'
OUT = os.path.join(ROOT, 'audits/data/section-1429/out')
files = sorted(glob.glob(ROOT + '/modules/*.hpp')) + [ROOT + '/crem_interactions.cpp']
skip = ('particle_species.hpp', 'physical_constants.hpp')
files = [f for f in files if not os.path.basename(f).startswith('maxwell_validation') and os.path.basename(f) not in skip]

LIT = [r'9\.1093837139e-31', r'1\.883531627e-28', r'1\.67262192595e-27', r'3\.16766544728e-27',
       r'0\.84087e-15', r'(?<![\d.])1\.045(?![\d])', r'206\.768277', r'4463302872']
L1 = re.compile('|'.join(LIT))
L2 = re.compile(r'abs\(\s*\w+\s*-\s*(electronMass|' + '|'.join(LIT[:4]) + r')\s*\)'
                r'|\w+\s*-\s*(muon|antimuon|proton|antiproton|tau|antitau|electron|positron)\.mass\b')
L3 = re.compile(r'\b(bohrRadius|positroniumBohrRadius|classicalElectronRadius|comptonBarrierRadius|chargeCloudRestRadius|'
                r'reducedComptonWavelength|bohrMagneton|electronGFactor|electronMass|positronMass)\b')
F = {'positroniumAlpha6Active', 'hydrogenZemachKHz1330', 'hydrogenHyperfineTheoryFactor', 'positroniumLambShift',
     'qedNucleusGate', 'hydrogenQedAlpha6', 'hydrogenLambShift', 'muonicVacuumPolarization', 'leptonPairFlavourRatio'}
FN = re.compile(r'^inline\b[^(]*?\b(\w+)\s*\(')

hits12, hits3 = [], []
for f in files:
    fn = 'plik'
    for i, line in enumerate(open(f, encoding='utf-8', errors='replace'), 1):
        m = FN.match(line)
        if m: fn = m.group(1)
        s = line.strip()
        if s.startswith('//'): continue
        code = line.split('//')[0]
        rel = os.path.relpath(f, ROOT)
        c1, c2 = bool(L1.search(code)), bool(L2.search(code))
        if c1 or c2: hits12.append((rel, i, fn, ('L1' if c1 else '') + ('L2' if c2 else ''), s[:150]))
        for mm in L3.finditer(code): hits3.append((rel, i, fn, mm.group(1)))

print('== U1: trafienia L1 / L2 (%d)' % len(hits12))
bad = []
for h in hits12:
    ok = h[2] in F
    if not ok: bad.append(h)
    print('  %s:%d [%s] %s %s | %s' % (h[0], h[1], h[2], h[3], 'F' if ok else 'POZA F', h[4]))
print('U1 (GLOWNA):', 'TAK' if not bad else 'NIE (%d poza F)' % len(bad))

print('== U2: sonda')
pred = {'A6': {'Ps'}, 'PL': {'Ps'}, 'HL': {'H', 'Mu'}, 'HF': {'H', 'Mu'}, 'NG': {'H', 'Mu'}, 'VP': {'muH', 'MuMu'},
        'LP': {'MuMu', 'ppbar', 'tautau'}}
cols = ['A6', 'PL', 'HL', 'HF', 'NG', 'point', 'VP', 'LP']
rows = {}
pf = os.path.join(OUT, 'p1429.txt')
for line in open(pf):
    if line.startswith('#') or not line.strip(): continue
    left = line.split('|')[0].split()
    rows[left[0]] = dict(zip(cols, map(int, left[1:])))
    print('  ' + line.rstrip())
miss = []
for c, s in pred.items():
    for p in ['H', 'Ps', 'Mu', 'muH', 'MuMu', 'ppbar', 'tautau']:
        exp = 1 if p in s else 0
        if rows.get(p, {}).get(c) != exp: miss.append((p, c, rows.get(p, {}).get(c), exp))
ptok = rows.get('H', {}).get('point') == 0 and rows.get('Mu', {}).get('point') == 1
print('  komorki niezgodne:', miss, '; punkt NG (H 0, Mu 1):', 'TAK' if ptok else 'NIE')
print('U2:', 'TAK' if (not miss and ptok and len(rows) == 7) else 'NIE')

print('== U3: przelaczniki w tabeli importow Model.md')
SW = ['CREM_NO_PS_LAMB6', 'CREM_NO_PS_LAMB', 'CREM_H_ZEMACH_EIDES', 'CREM_H_ZEMACH_RZ_FM', 'CREM_NO_H_HFS_QED',
      'CREM_NO_MU_HFS_QED', 'CREM_NO_MU_LAMB', 'CREM_NO_H_LAMB', 'CREM_NO_MU_VP', 'CREM_NO_MUMU_VP', 'CREM_NO_MUMU_EE',
      'CREM_NO_LEPTON_GENERAL']
imp = [(i, l) for i, l in enumerate(open(ROOT + '/Model.md', encoding='utf-8'), 1) if re.match(r'^\| \d+ \|', l)]
u3bad = []
for sw in SW:
    where = [i for i, l in imp if re.search(re.escape(sw) + r'(?![A-Z0-9_])', l)]
    print('  %-24s %s' % (sw, where if where else 'BRAK'))
    if not where: u3bad.append(sw)
print('U3:', 'TAK' if not u3bad else 'NIE (brak: %s)' % u3bad)

print('== R (raport): L3 stale skali elektronu wg funkcji (%d trafien)' % len(hits3))
agg = {}
for rel, i, fn, name in hits3:
    agg.setdefault((rel, fn), []).append('%s@%d' % (name, i))
for (rel, fn), v in sorted(agg.items()):
    print('  %s [%s]%s: %s' % (rel, fn, ' (F)' if fn in F else '', ', '.join(v)))
