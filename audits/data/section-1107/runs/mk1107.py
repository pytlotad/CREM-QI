# Audit 1107: force1107.cpp = force1102.cpp + env BETA (overwritten trace, see local1107.cpp).  The steady field is closed per grid point: one cycle maps f -> a f + b, so before the last cycle
#   f = b q^2 / (1 - a q), q = e^{-GAM T - i P0} (P0: phase advance per cycle); BETA 0 gives a = 1 and the old geometric sum.   python3 -B mk1107.py OUT.cpp
import os, sys, subprocess
D = os.path.dirname(os.path.abspath(__file__)); subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1102', 'runs', 'mk1102.py'), sys.argv[1]], check=True); s = open(sys.argv[1]).read()
def rep(a, b):
    global s; assert s.count(a) == 1, (a, s.count(a)); s = s.replace(a, b)
rep('static bool dipOut', 'static const double BETA = std::getenv("BETA") ? std::atof(std::getenv("BETA")) : 0;\nstatic bool dipOut')
rep('auto dep = [&](double px, double py, Cx am, std::vector<Cx>& Z) {', 'auto dep = [&](double px, double py, Cx am, std::vector<Cx>& Z, double w0, Vd* AA) {')
rep('const Cx A = am * ex[q + K]; Cx* f = &Z[(size_t)i * NG]; for (int j = ja; j <= jb; ++j) f[j] += A * ey[j - j0 + K]; }',
    'const Cx A = am * ex[q + K]; const double bw = BETA * w0 * ex[q + K]; Cx* f = &Z[(size_t)i * NG]; for (int j = ja; j <= jb; ++j) f[j] = f[j] * (1 - bw * ey[j - j0 + K]) + A * ey[j - j0 + K]; if (AA) { double* a = &(*AA)[(size_t)i * NG]; for (int j = ja; j <= jb; ++j) a[j] *= 1 - bw * ey[j - j0 + K]; } }')
rep('auto put = [&](int c, int j) { const S& s = o[j]; const double w = gn * std::sqrt(s.vr * s.vr + s.vt * s.vt) * std::exp', 'Vd AA((size_t)NG * NG, 1.0); auto put = [&](int c, int j, bool first = false) { const S& s = o[j]; const double w0 = gn * std::sqrt(s.vr * s.vr + s.vt * s.vt), w = w0 * std::exp')
rep('dep(x, y, w * std::polar(1.0, s.fp - c * P0), F); dep(x, y, w * std::polar(1.0, s.fx - c * X0), X); };', 'dep(x, y, w * std::polar(1.0, s.fp - c * P0), F, w0, first ? &AA : nullptr); dep(x, y, w * std::polar(1.0, s.fx - c * X0), X, w0, nullptr); };')
rep('for (int j = 0; j < NT; ++j) put(0, j);', 'for (int j = 0; j < NT; ++j) put(0, j, true);')
rep('{ const Cx a = tail(P0), b = tail(X0); for (Cx& v : F) v *= a; for (Cx& v : X) v *= b; }',
    '''if (BETA == 0) { const Cx a = tail(P0), b = tail(X0); for (Cx& v : F) v *= a; for (Cx& v : X) v *= b; }
  else { auto fix = [&](std::vector<Cx>& Z, double f) { const Cx q = std::exp(ea) * std::polar(1.0, -f); for (size_t i = 0; i < Z.size(); ++i) if (Z[i] != Cx(0)) { const double a = AA[i], g = a * std::exp(ea), s2 = std::sin(f / 2);
      Z[i] *= q * q / Cx((1 - a) - a * std::expm1(ea) + 2 * g * s2 * s2, g * std::sin(f)); } }; fix(F, P0); fix(X, X0); }''')
open(sys.argv[1], 'w').write(s)
