# Audit 876 POST HOC (after ana876.py results): (1) kernel smoothing factor exp(-(w/a)^2) for locked runs, (2) seam hypothesis for n = 1
# off-integer runs (R - R_p vs w), (3) residual line of the locked states in MHz, nm, eV.  -> out/ana876b.txt
import os, math, importlib.util, contextlib, io
D = os.path.dirname(os.path.abspath(__file__)); spec = importlib.util.spec_from_file_location('a', os.path.join(D, 'ana876.py'))
a = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(a)
pr = print; AUT = 2.4188843265857e-17; HEV = 4.135667696e-15; CL = 299792458.0
pr("(1) zablokowane: R / R_p wobec wygladzenia jadra exp(-(w / a)^2), a = J^2 / mu")
for k, r in a.R.items():
    if r['g'] != 'L': continue
    mu = 1836.15267343 / 1837.15267343 if r['sp'] == 'H' else 0.5; aa = r['m']['Jw'] ** 2 / mu
    pr(f"  {k:10s} R/R_p {r['m']['R'] / r['m']['Rp']:.4f}  exp(-(0,25/a)^2) {math.exp(-(0.25 / aa) ** 2):.4f}")
pr("(2) szew fazowy (n = 1, J ~ 1,25, kappa 0): nadwyzka R - R_p exp(-(w/a)^2) wobec w")
for nm, w in (('K_H1', 0.25), ('PH_K_H1_w125', 0.125), ('PH_K_H1_w0625', 0.0625)):
    p = os.path.join(a.O, nm + '.txt')
    if not os.path.exists(p): pr(f"  {nm}: brak"); continue
    hdr, cyc, dip, stop = a.load(p); m = [x for x in a.windows(hdr, cyc, dip) if abs(x['t0'] - 3e4) < 1e3][0]
    aa = m['Jw'] ** 2 / (1836.15267343 / 1837.15267343); ex = m['R'] - m['Rp'] * math.exp(-(w / aa) ** 2)
    pr(f"  {nm:14s} w {w:.4f}  J_w {m['Jw']:.4f}  R {m['R']:.4e}  R_p {m['Rp']:.4e}  nadwyzka {ex:.4e}  nadwyzka / (w/a)^2 {ex / (w / aa) ** 2:.4e}")
pr("(3) linia resztkowa stanu zablokowanego (czestosc obiegu), moc = R x Larmor")
for k in ('L_H1_F0', 'L_H2_F0', 'L_P1_pPs', 'L_P2_pPs'):
    m = a.R[k]['m']; f = 1 / (m['Tw'] * AUT)
    pr(f"  {k:10s} f {f / 1e6:.6e} MHz = {CL / f * 1e9:.3f} nm = {HEV * f:.4f} eV;  R {m['R']:.3e}")
