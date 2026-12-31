# Audit 1420: verdicts H1420e, q, a, k from out/p1420.txt and a scripted code census of the rate functions.
import re
R = '/home/teddy/Projekty/CREM-QI/'
O = R + 'audits/data/section-1420/out/'
rows = [l.split() for l in open(O + 'p1420.txt') if not l.startswith('#') and l.strip()]
C = 'k pair mu qdip qQ RE1 tau2p AE1 RE2 AE2 paa Gp Go rLepEng rLepGen M1'.split()
D = [{c: (x if c == 'pair' else float(x)) for c, x in zip(C, r)} for r in rows]
out = []
out.append('%-7s %-14s %-9s %-9s %-19s %-12s %-12s %-3s %-12s %-12s %-12s %-12s' % ('para', 'mu/m_e', 'q_dip/e', 'q_Q/e', 'R_E1', 'tau(2p) s', 'R_E2', 'cz', 'G_p 1/s', 'G_o 1/s', 'r_ee silnik', 'r_ee wzor'))
ME = 9.1093837139e-31
for d in D:
    out.append('%-7s %-14.8f %-+9.5f %-+9.5f %-19.15f %-12.6e %-12.6e %-3d %-12.6e %-12.6e %-12.6e %-12.6e' % (
        d['pair'], d['mu'] / ME, d['qdip'], d['qQ'], d['RE1'], d['tau2p'], d['RE2'], d['paa'], d['Gp'], d['Go'], d['rLepEng'], d['rLepGen']))
# H1420e
r = [d['RE1'] for d in D]; se = max(r) / min(r) - 1; ok_e = se <= 1e-9
out.append('H1420e: R_E1 max/min - 1 = %.3e (prog 1e-9) -> %s; R_E1 = %.12f' % (se, 'TAK' if ok_e else 'NIE', r[0]))
# H1420q
q = [d['RE2'] for d in D if d['qQ'] != 0]; z = [d['pair'] + ' ' + ('%.3e' % d['AE2']) for d in D if d['qQ'] == 0]
sq = max(q) / min(q) - 1; zero_ok = all(d['AE2'] == 0 for d in D if d['qQ'] == 0)
ok_q = sq <= 1e-9 and zero_ok
out.append('H1420q: R_E2 max/min - 1 = %.3e (%d par z qQ != 0); A_E2 przy qQ = 0: %s -> %s' % (sq, len(q), ', '.join(z), 'TAK' if ok_q else 'NIE'))
# H1420a
ps = [d for d in D if d['pair'] == 'Ps'][0]
zp = (ps['Gp'] / 1e6 - 7990.9) / 1.7; so = (1.0 ** 2 + 0.8 ** 2) ** 0.5 * 1e-3; zo = (ps['Go'] / 1e6 - 7.0404) / so
ok_a = abs(zp) <= 3 and abs(zo) <= 3
out.append('H1420a: p-Ps %.4f us^-1 (%.4f ps) wobec 7990,9(1,7): z %+.2f; o-Ps %.6f us^-1 (%.4f ns) wobec 7,0404(13): z %+.2f -> %s' % (
    ps['Gp'] / 1e6, 1e12 / ps['Gp'], zp, ps['Go'] / 1e6, 1e9 / ps['Go'], zo, 'TAK' if ok_a else 'NIE'))
for d in D:
    if d['pair'] != 'Ps': out.append('   %-7s G_singlet %.6e 1/s, G_triplet %.6e 1/s' % (d['pair'], d['Gp'], d['Go']))
# M1 report
HZ = {'H': 1420.405751768e6, 'Ps': 203.3915e9, 'Mu': 4463.302765e6}
for d in D:
    if d['pair'] in HZ:
        f = HZ[d['pair']]; lam = 299792458.0 / f * 1e9; ev = 4.135667696e-15 * f
        out.append('M1 %-3s HFS %.9g MHz = %.6g nm = %.6g ueV: A %.5e 1/s, tau %.4e s = %.4e lat' % (d['pair'], f / 1e6, lam, ev * 1e6, d['M1'], 1 / d['M1'], 1 / d['M1'] / 3.15576e7))
h = [d for d in D if d['pair'] == 'H'][0]
out.append('tau(2p) H %.6f ns wobec 1,600(4) ns: z %+.2f (raport)' % (h['tau2p'] * 1e9, (h['tau2p'] * 1e9 - 1.600) / 0.004))
# r_ee test (1)
mm = [d for d in D if d['pair'] == 'MuMu'][0]
out.append('r_ee: Ps silnik %.3e wzor %.3e; MuMu silnik %.15e wzor %.15e (rel %.1e); ppbar silnik %.3e wzor %.6f; tautau silnik %.3e wzor %.6f' % (
    ps['rLepEng'], ps['rLepGen'], mm['rLepEng'], mm['rLepGen'], mm['rLepEng'] / mm['rLepGen'] - 1,
    [d for d in D if d['pair'] == 'ppbar'][0]['rLepEng'], [d for d in D if d['pair'] == 'ppbar'][0]['rLepGen'],
    [d for d in D if d['pair'] == 'tautau'][0]['rLepEng'], [d for d in D if d['pair'] == 'tautau'][0]['rLepGen']))
# H1420k: census of the rate functions
src = {f: open(R + 'modules/' + f).read() for f in ('crem_trajectory.hpp', 'pair_configuration.hpp', 'physical_constants.hpp')}
FN = ['ebkE1Rate', 'ebkE2Rate', 'spinWaveM1Rate', 'counterRotatingModeAmplitude', 'sStateChannelRates', 'sStateQuadrupoleChannelRates',
      'pairAnnihilationRadius', 'geometricAnnihilationRateCoefficient', 'contactTwoPhotonWeight', 'tripletRateRatio', 'threePhotonRateRatio',
      'leptonPairRateRatio', 'paraRateQedFactor', 'orthoRateQedFactor', 'orePowellSuppression']
def body(name):
    for f, s in src.items():
        m = re.search(r'\ninline [\w:<>]+ ' + name + r'\(', s)
        if m:
            i = s.index('{', m.end()); dep = 0
            for j in range(i, len(s)):
                dep += (s[j] == '{') - (s[j] == '}')
                if dep == 0: return f, s[i:j + 1]
    return None, ''
SPEC = re.compile(r'\d\.\d+e-(?:27|28|30|31)|electronMass|isPositronium|muonMass|protonMass')
PRED = re.compile(r'particleAntiparticlePair|std::abs\(firstMass-secondMass\)')
exc = []; miss = []
for n in FN:
    f, b = body(n)
    if not b: miss.append(n); continue
    sp = sorted(set(SPEC.findall(b))); pr = bool(PRED.search(b))
    out.append('  %-37s %-24s predykat cz-ac %-3s stale gatunku: %s' % (n, f, 'tak' if pr else 'nie', sp if sp else '-'))
    if sp: exc.append((n, sp))
# exception (2): QED factors without any mass reference, used for every particle-antiparticle pair
_, bp = body('paraRateQedFactor'); _, bo = body('orthoRateQedFactor')
qed_all = not re.search(r'[Mm]ass', bp + bo)
exp1 = [('leptonPairRateRatio', ['1.883531627e-28', 'electronMass'])]
ok_k = not miss and sorted(exc) == sorted(exp1) and qed_all
out.append('H1420k: funkcje nieznalezione %s; stale gatunku w %s; czynniki QED p / o bez masy (stosowane do kazdej pary cz-ac): %s -> %s' % (
    miss, exc, qed_all, 'TAK' if ok_k else 'NIE'))
out.append('H1420e: %s; H1420q: %s; H1420a: %s; H1420k (GLOWNA): %s' % tuple('TAK' if x else 'NIE' for x in (ok_e, ok_q, ok_a, ok_k)))
print('\n'.join(out))
