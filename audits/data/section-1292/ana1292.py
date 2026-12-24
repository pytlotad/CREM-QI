"""Audit 1292: protonium (p pbar) -- engine forecast (probe p1286 on "proton,antiproton") against LEAR (PS207) measurements.
Channels separately: 1S0 (singlet, 'para', engine U_F0, 2 photons) and 3S1 (triplet, 'ortho', engine U_F1, 3 photons).
Measurements (Augsburger et al., NPA 658, 149 (1999); Gotta et al., NPA 660, 283 (1999); via Richard, Front. Phys. 8, 6 (2020)):
1S shift (repulsive) 712.5(20.3) eV, width 1054(65) eV; 3S1 785(35) / 940(80) eV; 1S0 440(75) / 1200(250) eV;
2P: (3P2, 1P1, 3P1) shift ~0, width 38(9) meV; 3P0 shift -139(28) meV, width 489(30) meV.
Usage: python3 -B ana1292.py"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
EV_PER_MHZ = 4.135667696e-9; HBAR_EVS = 6.582119569e-16; HC_EVNM = 1239.84198
R = 1836.15267343
d = {}
for line in open(os.path.join(HERE, 'out', 'p1292_pp.txt')):
    p = line.split()
    for i in range(0, len(p) - 1, 2):
        try: d[p[i]] = float(p[i + 1])
        except ValueError: pass
B = d['binding_MHz']*EV_PER_MHZ
out = ['protonium engine (probe p1286 "proton,antiproton"):']
out.append('  binding 1S %.6f eV (predicted 12491.065; rel %.1e)' % (B, B/12491.064883854537 - 1))
tp, to = d['tau_para_s'], d['tau_ortho_s']
out.append('  tau para %.9e s (pred 6.8165029e-14, rel %.1e), tau ortho %.9e s (pred 7.7360506e-11, rel %.1e)'
           % (tp, tp/6.816502887322215e-14 - 1, to, to/7.736050604912578e-11 - 1))
F1, F2P = d['F_1S']*EV_PER_MHZ, d['F_2P1/2']*EV_PER_MHZ
U1, U0 = d['U_1S_F1']*EV_PER_MHZ, d['U_1S_F0']*EV_PER_MHZ
out.append('  F_1S %.6f eV, F_2P %.6f eV (2P1/2 = 2P3/2 in the probe), U_1S triplet %+.6f eV, singlet %+.6f eV, HFS 1S %.6f eV (no measurement)'
           % (F1, F2P, U1, U0, U1 - U0))
for name, U in (('3S1 (orto)', U1), ('1S0 (para)', U0)):
    ka = 0.75*B + F2P - (F1 + U)
    out.append('  K alpha 2P -> %s: %.4f eV = %.6f nm = %.6e MHz' % (name, ka, HC_EVNM/ka, ka/EV_PER_MHZ))
kav = 0.75*B + F2P - (F1 + 0.75*U1 + 0.25*U0)
out.append('  K alpha spin-averaged (3/4 triplet + 1/4 singlet): %.4f eV; measured line "around 8.7 keV" (Indelicato 2004): engine - 8.7 keV = %+.0f eV (approximate)' % (kav, kav - 8700))
Gp, Go = HBAR_EVS/tp, HBAR_EVS/to
Gavg = 0.25*Gp + 0.75*Go
out.append('widths 1S (engine: annihilation to photons only, contact rule):')
rows = [('1S0 (para)', Gp, 1200.0, 250.0, 440.0, 75.0), ('3S1 (orto)', Go, 940.0, 80.0, 785.0, 35.0),
        ('srednia', Gavg, 1054.0, 65.0, 712.5, 20.3)]
for name, G, gm, gs, em, es in rows:
    out.append('  %-10s engine Gamma %.6e eV vs %.0f(%.0f) eV: ratio %.2e; strong shift (repulsive, level up) engine 0 vs %.1f(%.1f) eV: '
               'engine level %+.1f eV = %+.1f sigma (engine K alpha higher by %.1f eV)'
               % (name, G, gm, gs, G/gm, em, es, -em, -em/es, em))
out.append('  (srednia z niepewnoscia Indelicato 25,3 eV: %+.1f sigma)' % (-712.5/25.3))
out.append('2P: engine annihilation width 0 (contact S only) vs (3P2,1P1,3P1) 38(9) meV and 3P0 489(30) meV; 3P0 shift -139(28) meV missing (%.1f sigma)' % (139/28.0))
v = [abs(Gp/1200.0) < 1e-3, abs(Go/940.0) < 1e-3, abs(Gavg/1054.0) < 1e-3, 712.5/20.3 > 10, 785/35.0 > 10]
out.append('R1: binding and tau within 1e-6: %s' % (abs(B/12491.064883854537 - 1) < 1e-6 and abs(tp/6.816502887322215e-14 - 1) < 1e-6 and abs(to/7.736050604912578e-11 - 1) < 1e-6))
out.append('R2: widths < 1e-3 (para, orto, srednia) and shift residual > 10 sigma (srednia, 3S1): %s' % all(v))
out.append('R3: 2P annihilation width 0 in the engine (by construction of the contact rule): TAK')
print('\n'.join(out))
