# Audit 1102: force1102.cpp = mem1101.cpp + env FORM: 0 old force (KAPPA grad Re[psi e^{-i phi}]), 1 = P: KAPPA grad cos(arg psi - phi), 2 = N: KAPPA grad Re[psi e^{-i phi}] / <|psi|>_cycle;
#   the same for chi (KAPR).  Prints "COS c_psi c_chi" = cycle means of cos (P) or Re / <|.|> (N).   python3 -B mk1102.py OUT.cpp
import os, sys, subprocess
D = os.path.dirname(os.path.abspath(__file__)); subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1101', 'runs', 'mk1101.py'), sys.argv[1]], check=True); s = open(sys.argv[1]).read()
def rep(a, b):
    global s; assert s.count(a) == 1, (a, s.count(a)); s = s.replace(a, b)
rep('static bool dipOut', 'static const int FORM = std::getenv("FORM") ? std::atoi(std::getenv("FORM")) : 0; static double gA = 0, gC = 0, cP_ = 0, cX_ = 0;\nstatic bool dipOut')
rep('a += dx[i] * wy[j] * z; b += wx[i] * dy[j] * z; } const double ax = (a * q).real(), ay = (b * q).real();',
    'a += dx[i] * wy[j] * z; b += wx[i] * dy[j] * z; v += wx[i] * wy[j] * z; } a *= q; b *= q; v *= q * DX; const double m = std::abs(v); gA = m; gC = FORM == 1 ? v.real() / m : v.real(); double ax = a.real(), ay = b.real();\n    if (FORM == 1) { const Cx u = v / m; ax = (a.real() - u.real() * (std::conj(u) * a).real()) / m; ay = (b.real() - u.real() * (std::conj(u) * b).real()) / m; }')
rep('Cx a = 0, b = 0; for', 'Cx a = 0, b = 0, v = 0; for')
rep('double I0 = 0, G0 = 0;', 'double I0 = 0, G0 = 0, mP = 0, mX = 0, sP = 0, sX = 0;')
rep('-s.fp), Pr, Pt);', '-s.fp), Pr, Pt); mP += gA / NT; sP += gC / NT;'); rep('-s.fx), Cr, Ct);', '-s.fx), Cr, Ct); mX += gA / NT; sX += gC / NT;')
rep('  const double Cb = I0 / G0;', '  if (FORM == 2) { z.Wp /= mP; z.Np /= mP; I0 /= mX; sP /= mP; sX /= mX; for (int i = 0; i < NT; ++i) { cr_[i] /= mX; ct_[i] /= mX; z.fr[i] /= mP; z.ft[i] /= mP; } }\n  cP_ = sP; cX_ = sX;\n  const double Cb = I0 / G0;')
rep('if (std::getenv("DIPO"))', 'std::printf("COS %.12e %.12e\\n", cP_, cX_);\n  if (std::getenv("DIPO"))')
open(sys.argv[1], 'w').write(s)
