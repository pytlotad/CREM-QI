# Audit 1418 analysis (prereg1418.txt).  CREM_REACH columns counted from 1 with the name: tokens 0-14 = columns 1-15, token 15 = column 16 (shift).  Usage: LC_ALL=C python3 -B ana1418.py
import os, math, subprocess
D = os.path.dirname(os.path.abspath(__file__))
X = '/tmp/claude-1000/s/069245006898/scratchpad/x1418'
H = 6.62607015e-34; EV = 1.602176634e-19; C = 299792458.0
COEF = 2810.287; G = 6.266714e8; DL = 2 * math.pi * 1057.8341e6; DF = 2 * math.pi * (-9911.2102e6)
DEN = (1 / 3) / (DL ** 2 + G * G / 4) + (2 / 3) / (DF ** 2 + G * G / 4)
NUM = (1 / 3) * DL / (DL ** 2 + G * G / 4) + (2 / 3) * DF / (DF ** 2 + G * G / 4)
def expect_hz(E): return COEF * E * E * NUM / (G * DEN) / (2 * math.pi)
QM3 = {50: 9.029, 100: 34.998, 200: 125.827}   # MHz, theory (3 levels, measured spacings), not a reference
KAPPA = 3.6e-3   # MHz/(V/cm)^2, 1S-2S (Parthey), theory, not a reference
CELLS = [('S50_p1', 50, 1, 'B_p1_0'), ('S50_p2', 50, 2, 'B_p2_0'), ('S100_p1', 100, 1, 'A100_p1'), ('S100_p2', 100, 2, 'A100_p2'),
         ('S200_p1', 200, 1, 'A200_p1'), ('S200_p2', 200, 2, 'A200_p2')]
CH = {1: 'F = 0', 2: 'F = 1'}
yn = lambda b: 'TAK' if b else 'NIE'

def blocks(path):
    out = {}
    for b in open(path).read().split('RUNIDX ')[1:]:
        ls = b.splitlines(); i = int(ls[0].split()[0])
        out[i] = {'reach': [l.split() for l in ls if l.startswith('CREM_REACH')],
                  'lab': [l.split() for l in ls if l.startswith('LABPH')], 'ss': [l.split() for l in ls if l.startswith('SSHIFT')]}
    return out
def ends(path):
    return {int(l.split()[2]): l.split()[3:] for l in open(path) if l.startswith('END')}

def main():
    print('Audyt 1418 -- przesuniecie Starka fotonu S (regula S, czesc rzeczywista rezolwenty).')
    # regression
    reg = open(os.path.join(D, 'out', 'regression1418.txt')).read().split('\n')
    reg = [l for l in reg if l.strip()]
    for l in reg: print('  ' + l)
    hr = len(reg) == 6 and all(l.endswith('SAME') for l in reg)
    print('H1418r: %s' % yn(hr))
    # validation
    vp = os.path.join(D, 'out', 'validation1418.txt')
    if os.path.exists(vp):
        v = open(vp).read().splitlines(); v0 = open(os.path.join(D, '..', 'section-1413', 'out', 'validation1413.txt')).read().splitlines()
        npass = sum(1 for l in v if 'PASS' in l); npass0 = sum(1 for l in v0 if 'PASS' in l)
        print('walidacja: %s; PASS %d (1413: %d); linii %d (1413: %d)' % (v[-1], npass, npass0, len(v), len(v0)))
        if len(v) == len(v0):
            for a, b in zip(v0, v):
                if a != b: print('  rozne:\n    1413: %s\n    1418: %s' % (a[:200], b[:200]))
        print('H1418v: ocena wg preregu po przejrzeniu roznic powyzej (EXIT 0, PASS jak 1413, roznice tylko czas / koszt)')
    else:
        print('H1418v: brak pliku walidacji (uruchamia autor)')
    # runs
    os.makedirs(X, exist_ok=True)
    mem = sorted({'runs/%s.%s' % (c[3], e) for c in CELLS for e in ('out', 'err')})
    subprocess.run(['tar', '-xJf', os.path.join(D, '..', 'section-1414', 'runs', 'runs1414.tar.xz'), '-C', X] + mem, check=True)
    hb_all = True; hs_all = True; nb = 0
    for tag, E, p, old in CELLS:
        new = blocks(os.path.join(D, 'out', 'runs', tag + '.out')); newe = ends(os.path.join(D, 'out', 'runs', tag + '.err'))
        oldb = blocks(os.path.join(X, 'runs', old + '.out')); olde = ends(os.path.join(X, 'runs', old + '.err'))
        same = 0; worst = 0.0; worstf = 0.0; ss = []; nph = 0; lab_ok = True; freqs = []; betas = 0
        for i in range(16):
            nb += 1
            a, b = new.get(i), oldb.get(i)
            ok = a is not None and b is not None and newe.get(i) == olde.get(i) and len(a['reach']) == len(b['reach']) \
                and all(x[0:15] == y[0:15] for x, y in zip(a['reach'], b['reach']))
            same += ok
            if a is None: continue
            for r in a['reach']:
                if len(r) < 16: hs_all = False; continue
                nph += 1; sh = float(r[15]); ss.append(sh); ex = expect_hz(E) * H
                worstf = max(worstf, abs(sh / ex - 1))
                tot = float(a['ss'][0][2]) if a['ss'] else float('nan')
                lab = [l for l in a['lab'] if l[2] == '0']
                if lab:
                    if float(lab[0][4]) != 0.0: betas += 1
                    else: worst = max(worst, abs((float(lab[0][3]) - float(r[5])) / sh - 1))
                else: lab_ok = False
                worst = max(worst, abs(tot / sh - 1))
                freqs.append((float(r[5]) + sh) / H / 1e6)
        hb = same == 16; hb_all &= hb
        hs = nph > 0 and lab_ok and worst <= 1e-9 and worstf <= 1e-5; hs_all &= hs
        m = sum(ss) / len(ss) / H / 1e6 if ss else float('nan'); f = sum(freqs) / len(freqs) if freqs else float('nan')
        print('%s (%d V/cm, %s): H1418b %d/16 identycznych -> %s; fotony S %d, shift %.6f MHz = %.5f ueV (oczekiwane %.6f MHz), '
              'max |shift/oczek - 1| %.2e, max |SSHIFT, E_lab - E_REACH vs kolumna 16| %.2e, foton z Dopplerem %d -> H1418s %s' %
              (tag, E, CH[p], same, yn(hb), nph, m, m * 1e6 * H / EV * 1e6, expect_hz(E) / 1e6, worstf, worst, betas, yn(hs)))
        if freqs:
            print('    foton S %.3f MHz = %.6f nm = %.6f eV; teoria (nie odniesienie): QM 3 poziomy %+.3f MHz (shift / QM %.4f), '
                  'kappa %.3f MHz (shift / kappa %.4f)' % (f, C / (f * 1e6) * 1e9, f * 1e6 * H / EV, QM3[E], m / QM3[E], KAPPA * E * E, m / (KAPPA * E * E)))
    print('H1418b: %s (%d biegow)' % (yn(hb_all), nb))
    print('H1418s (GLOWNA): %s' % yn(hs_all))

if __name__ == '__main__':
    main()
