// Audit 1397 (= p1396 + PH azimuth of the field; PH 0 reproduces p1396): full classical response of the hydrogen 1S torus to a static field.  One body (mu = 1, nucleus fixed), 3D, a.u.,
// H = c^2 (sqrt(1 + p^2/c^2) - 1) - 1/r + f(t) F . r  (electron, charge -1: V = +F . r), relativistic kinetic energy -> Sommerfeld
// apsidal precession.  Start at pericentre of the Kepler ellipse a = 1, L = L0 (orbit plane xy, L along +z, pericentre along +x).
// Field F = FX (sin TH, 0, cos TH): TH 90 deg = in the plane, 0 = along L.  sin^2 ramp T0 -> T1, hold to TEND.
// RK4, step H0 * min(1, r^1.5).  Output per orbit (pericentre to pericentre): t, mean r (3), L vector (3), energy at pericentre.
#include <cstdio>
#include <cstdlib>
#include <cmath>
static double envd(const char* k, double d) { const char* v = std::getenv(k); return v ? std::atof(v) : d; }
struct S { double x[3], p[3]; };
int main() {
  const double C = envd("C", 137.035999), L0 = envd("L0", 0.5), FX = envd("FX", 0.0), TH = envd("TH", 90.0) * M_PI / 180, PH = envd("PH", 0.0) * M_PI / 180;
  const double T0 = envd("T0", 0.0), T1 = envd("T1", 1.0), TEND = envd("TEND", 1e4), H0 = envd("H0", 0.002);
  const double Fv[3] = {FX * std::sin(TH) * std::cos(PH), FX * std::sin(TH) * std::sin(PH), FX * std::cos(TH)};
  auto ramp = [&](double t) { if (t <= T0) return 0.0; if (t >= T1) return 1.0; const double s = std::sin(0.5 * M_PI * (t - T0) / (T1 - T0)); return s * s; };
  const double e = std::sqrt(1 - L0 * L0), rp = 1 - e, vp = L0 / rp;   // a = 1, nonrelativistic start
  S s = {{rp, 0, 0}, {0, vp / std::sqrt(1 - vp * vp / (C * C)), 0}};   // p = gamma v
  auto der = [&](const S& q, double t, S& d) {
    const double p2 = q.p[0] * q.p[0] + q.p[1] * q.p[1] + q.p[2] * q.p[2], g = std::sqrt(1 + p2 / (C * C));
    const double r = std::sqrt(q.x[0] * q.x[0] + q.x[1] * q.x[1] + q.x[2] * q.x[2]), r3 = r * r * r, f = ramp(t);
    for (int i = 0; i < 3; ++i) { d.x[i] = q.p[i] / g; d.p[i] = -q.x[i] / r3 - f * Fv[i]; } };
  auto energy = [&](const S& q, double t) { const double p2 = q.p[0] * q.p[0] + q.p[1] * q.p[1] + q.p[2] * q.p[2], r = std::sqrt(q.x[0] * q.x[0] + q.x[1] * q.x[1] + q.x[2] * q.x[2]);
    return C * C * (std::sqrt(1 + p2 / (C * C)) - 1) - 1 / r + ramp(t) * (Fv[0] * q.x[0] + Fv[1] * q.x[1] + Fv[2] * q.x[2]); };
  std::printf("# 1397 PH %.3f C %.6f L0 %.6f FX %.6e TH %.3f T0 %.1f T1 %.1f TEND %.1f H0 %.5f\n# k t rx ry rz Lx Ly Lz E\n", PH * 180 / M_PI, C, L0, FX, TH * 180 / M_PI, T0, T1, TEND, H0);
  double t = 0, acc[3] = {0, 0, 0}, tc = 0, r1 = -1, r2 = -1; long k = 0;
  while (t < TEND) {
    const double r = std::sqrt(s.x[0] * s.x[0] + s.x[1] * s.x[1] + s.x[2] * s.x[2]), h = H0 * std::min(1.0, std::pow(r, 1.5));
    S k1, k2, k3, k4, a;
    der(s, t, k1); for (int i = 0; i < 3; ++i) { a.x[i] = s.x[i] + 0.5 * h * k1.x[i]; a.p[i] = s.p[i] + 0.5 * h * k1.p[i]; }
    der(a, t + 0.5 * h, k2); for (int i = 0; i < 3; ++i) { a.x[i] = s.x[i] + 0.5 * h * k2.x[i]; a.p[i] = s.p[i] + 0.5 * h * k2.p[i]; }
    der(a, t + 0.5 * h, k3); for (int i = 0; i < 3; ++i) { a.x[i] = s.x[i] + h * k3.x[i]; a.p[i] = s.p[i] + h * k3.p[i]; }
    der(a, t + h, k4);
    for (int i = 0; i < 3; ++i) { acc[i] += 0.5 * h * s.x[i]; s.x[i] += h / 6 * (k1.x[i] + 2 * k2.x[i] + 2 * k3.x[i] + k4.x[i]); s.p[i] += h / 6 * (k1.p[i] + 2 * k2.p[i] + 2 * k3.p[i] + k4.p[i]); acc[i] += 0.5 * h * s.x[i]; }
    t += h; tc += h;
    const double rn = std::sqrt(s.x[0] * s.x[0] + s.x[1] * s.x[1] + s.x[2] * s.x[2]);
    if (r2 >= 0 && r1 < r2 && r1 <= rn) {   // pericentre one step ago (cycle boundary at the step, resolution h ~ 1e-4 at pericentre)
      const double Lx = s.x[1] * s.p[2] - s.x[2] * s.p[1], Ly = s.x[2] * s.p[0] - s.x[0] * s.p[2], Lz = s.x[0] * s.p[1] - s.x[1] * s.p[0];
      ++k; std::printf("%ld %.6f %.9e %.9e %.9e %.12f %.12f %.12f %.14e\n", k, t, acc[0] / tc, acc[1] / tc, acc[2] / tc, Lx, Ly, Lz, energy(s, t));
      acc[0] = acc[1] = acc[2] = 0; tc = 0; }
    r2 = r1; r1 = rn; }
  std::printf("# END t %.4f\n", t); return 0; }
