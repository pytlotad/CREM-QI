# Audit 1100: builds mem1100.cpp from ../../section-1096/runs/orb1096.cpp.  fields(): the sum over all past cycles is closed (geometric series; exact for XROT 2, where the orbit is closed
# in the apsis frame), so any GAM costs the same.  Newton step ~ GAM.  Env FREE 1: no field forces on the orbit (numerical floor of D).  Env DIPO 1: dipole of |psi|^2 over one cycle.
import sys, os
D = os.path.dirname(os.path.abspath(__file__)); s = open(os.path.join(D, '..', '..', 'section-1096', 'runs', 'orb1096.cpp')).read()
def rep(a, b, n=1):
    global s; assert s.count(a) == n, (a, s.count(a)); s = s.replace(a, b)
a = s.index('  const long n1 = (long)NC * NT'); b = s.index('    if (n < n0) continue; const int i = (int)(n % NT);')
s = s[:a] + '''  (void)NC; R z; z.Wp = z.Np = z.Nc = 0; z.fr.assign(NT, 0); z.ft.assign(NT, 0); Vd cr_(NT), ct_(NT); double I0 = 0, G0 = 0;
  if (XR != 2) { std::fprintf(stderr, "XROT 2 only\\n"); std::exit(1); }
  auto red = [](double x) { return std::remainder(x, 2 * M_PI); }; const double P0 = red(cp_), X0 = red(cx_), ea = -GAM * T_;
  auto put = [&](int c, int j) { const S& s = o[j]; const double w = gn * std::sqrt(s.vr * s.vr + s.vt * s.vt) * std::exp(GAM * H * (j + ND - (double)c * NT)), x = s.r * std::cos(s.th * fX), y = s.r * std::sin(s.th * fX);
    dep(x, y, w * std::polar(1.0, s.fp - c * P0), F); dep(x, y, w * std::polar(1.0, s.fx - c * X0), X); };
  auto tail = [&](double f) { const Cx q = std::exp(ea) * std::polar(1.0, -f), d(-std::expm1(ea) + std::exp(ea) * 2 * std::pow(std::sin(f / 2), 2), std::exp(ea) * std::sin(f)); return q * q / d; };   // sum_{c >= 2} q^c
  for (int j = 0; j < NT; ++j) put(0, j);
  { const Cx a = tail(P0), b = tail(X0); for (Cx& v : F) v *= a; for (Cx& v : X) v *= b; }
  for (int j = 0; j < NT - ND; ++j) put(1, j);
  static const bool DP = std::getenv("DIPO") != nullptr; const double decE = 0; (void)decE;
  for (int n = 0; n < NT; ++n) { const int m = n - ND; if (m < 0) put(1, NT + m); else put(0, m);
    if (DP && dipOut && n % (NT / 64) == 0) { double s0 = 0, sx = 0, sy = 0; for (int i = 0; i < NG; ++i) for (int j = 0; j < NG; ++j) { const double v = std::norm(F[(size_t)i * NG + j]); s0 += v; sx += v * (-BOX + i * DX); sy += v * (-BOX + j * DX); }
      std::printf("DIP %.6f %.12e %.12e %.12e %.12e\\n", n * H, sx / s0, sy / s0, o[n].r * std::cos(o[n].th * fX), o[n].r * std::sin(o[n].th * fX)); }
''' + s[b:]
rep('    if (n < n0) continue; const int i = (int)(n % NT); const S& s = o[i]; const double dec = std::exp(-GAM * H * (n - n1)) / DX,', '    const int i = n; const S& s = o[i]; const double dec = std::exp(-GAM * H * n) / DX,')
rep('-(s.fp - std::fmod(cp_, 2 * M_PI))', '-s.fp'); rep('-(s.fx - std::fmod(cx_, 2 * M_PI))', '-s.fx')
rep('struct R { double Wp', 'static bool dipOut = false;\nstruct R { double Wp'); rep('const double d = 2e-5;', 'const double d = 2e-5 * GAM / 5e-4; const bool FREE = std::getenv("FREE") != nullptr;')
rep('if (DEF) {', 'if (DEF && !FREE) {'); rep('D %.6e next', 'D %.9e next'); rep('J %.10f L %.10f', 'J %.15f L %.15f')
rep('break; }\n  return 0; }', 'break; }\n  if (std::getenv("DIPO")) { dipOut = true; fields(); }\n  return 0; }')
open(sys.argv[1], 'w').write(s)
