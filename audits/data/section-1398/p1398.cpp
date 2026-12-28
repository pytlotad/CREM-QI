// Audit 1398: fast part of the classical polarizability of the 1S torus, Kustaanheimo-Stiefel regularized (collision orbits at m = 0).
// Nonrelativistic one body (mu = 1, nucleus fixed), a.u.: H = p^2/2 - 1/r + f(t) F.r (electron, force P = -f F).  Same start and field
// convention as p1397 (pericentre +x, a = 1, L = L0 along +z; F = FX (sin TH cos PH, sin TH sin PH, cos TH); sin^2 ramp T0 -> T1).
// KS: x = L(u) u, fictitious time s, dt/ds = r = |u|^2;  u'' = (E/2) u + (r/2) L^T(u) P;  E' = 2 u'.L^T(u) P;  t' = r  (E = Kepler energy).
// RK4 in s with fixed step DS.  Output: time-weighted <r> over the window [T1, T1 + N P_S], P_S = 2 pi / (1.5 F), N = floor((TEND - T1)/P_S)
// (F = 0: [T1, TEND]), both ends moved to the next pericentre (dr/ds = 2 u.w: - -> +), so the window holds whole orbits
// (fallback for a circle without a pericentre: start at the first t >= T1 + 2 pi, stop at tA + k 2 pi, k = ceil((TB - tA)/2 pi)); min |L| in the window; total energy E + f F.x at the window start and end; step counts.
#include <cstdio>
#include <cstdlib>
#include <cmath>
static double envd(const char* k, double d) { const char* v = std::getenv(k); return v ? std::atof(v) : d; }
struct St { double u[4], w[4], E, t; };
static void Lmul(const double* u, const double* a, double* x) {   // x = L(u) a
  x[0] = u[0] * a[0] - u[1] * a[1] - u[2] * a[2] + u[3] * a[3]; x[1] = u[1] * a[0] + u[0] * a[1] - u[3] * a[2] - u[2] * a[3];
  x[2] = u[2] * a[0] + u[3] * a[1] + u[0] * a[2] + u[1] * a[3]; x[3] = u[3] * a[0] - u[2] * a[1] + u[1] * a[2] - u[0] * a[3]; }
static void LTmul(const double* u, const double* P, double* y) {  // y = L(u)^T (P, 0)
  y[0] = u[0] * P[0] + u[1] * P[1] + u[2] * P[2]; y[1] = -u[1] * P[0] + u[0] * P[1] + u[3] * P[2];
  y[2] = -u[2] * P[0] - u[3] * P[1] + u[0] * P[2]; y[3] = u[3] * P[0] - u[2] * P[1] + u[1] * P[2]; }
int main() {
  const double L0 = envd("L0", 0.5), FX = envd("FX", 0.0), TH = envd("TH", 90.0) * M_PI / 180, PH = envd("PH", 0.0) * M_PI / 180;
  const double T0 = envd("T0", 0.0), T1 = envd("T1", 1e5), TEND = envd("TEND", 4.4e5), DS = envd("DS", 4 * M_PI / 4000);
  const double Fv[3] = {FX * std::sin(TH) * std::cos(PH), FX * std::sin(TH) * std::sin(PH), FX * std::cos(TH)};
  auto ramp = [&](double t) { if (t <= T0) return 0.0; if (t >= T1) return 1.0; const double s = std::sin(0.5 * M_PI * (t - T0) / (T1 - T0)); return s * s; };
  double TB = TEND; long NS = 0;
  if (FX != 0) { const double PS = 2 * M_PI / (1.5 * std::fabs(FX)); NS = (long)std::floor((TEND - T1) / PS); TB = T1 + NS * PS; }
  const double e = std::sqrt(std::max(0.0, 1 - L0 * L0)), rp = 1 - e, vp = L0 / rp;
  St s; s.u[0] = std::sqrt(rp); s.u[1] = s.u[2] = s.u[3] = 0;               // x = (rp, 0, 0)
  { const double v[3] = {0, vp, 0}; LTmul(s.u, v, s.w); for (int i = 0; i < 4; ++i) s.w[i] *= 0.5; }
  s.E = 0.5 * vp * vp - 1 / rp; s.t = 0;
  auto der = [&](const St& q, St& d) {
    double x[4]; Lmul(q.u, q.u, x); const double r = q.u[0] * q.u[0] + q.u[1] * q.u[1] + q.u[2] * q.u[2] + q.u[3] * q.u[3], f = ramp(q.t);
    const double P[3] = {-f * Fv[0], -f * Fv[1], -f * Fv[2]}; double y[4]; LTmul(q.u, P, y);
    for (int i = 0; i < 4; ++i) { d.u[i] = q.w[i]; d.w[i] = 0.5 * q.E * q.u[i] + 0.5 * r * y[i]; }
    d.E = 2 * (q.w[0] * y[0] + q.w[1] * y[1] + q.w[2] * y[2] + q.w[3] * y[3]); d.t = r; };
  auto pos = [&](const St& q, double* x) { double x4[4]; Lmul(q.u, q.u, x4); x[0] = x4[0]; x[1] = x4[1]; x[2] = x4[2]; };
  auto etot = [&](const St& q) { double x[3]; pos(q, x); return q.E + ramp(q.t) * (Fv[0] * x[0] + Fv[1] * x[1] + Fv[2] * x[2]); };
  auto angmom = [&](const St& q) { double x[3]; pos(q, x); double xv[4]; Lmul(q.u, q.w, xv); const double r = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    const double rr = std::sqrt(r), v[3] = {2 * xv[0] / rr, 2 * xv[1] / rr, 2 * xv[2] / rr};
    const double l[3] = {x[1] * v[2] - x[2] * v[1], x[2] * v[0] - x[0] * v[2], x[0] * v[1] - x[1] * v[0]}; return std::sqrt(l[0] * l[0] + l[1] * l[1] + l[2] * l[2]); };
  double acc[3] = {0, 0, 0}, tw = 0, minL = 1e9, EA = NAN, EB = NAN, bil = 0; long steps = 0, wsteps = 0;
  double xa[3]; pos(s, xa); int ph = 0; double tA = NAN, tBw = NAN;
  while (ph < 2) {
    St k1, k2, k3, k4, a; const double h = DS;
    der(s, k1);
    for (int i = 0; i < 4; ++i) { a.u[i] = s.u[i] + 0.5 * h * k1.u[i]; a.w[i] = s.w[i] + 0.5 * h * k1.w[i]; } a.E = s.E + 0.5 * h * k1.E; a.t = s.t + 0.5 * h * k1.t; der(a, k2);
    for (int i = 0; i < 4; ++i) { a.u[i] = s.u[i] + 0.5 * h * k2.u[i]; a.w[i] = s.w[i] + 0.5 * h * k2.w[i]; } a.E = s.E + 0.5 * h * k2.E; a.t = s.t + 0.5 * h * k2.t; der(a, k3);
    for (int i = 0; i < 4; ++i) { a.u[i] = s.u[i] + h * k3.u[i]; a.w[i] = s.w[i] + h * k3.w[i]; } a.E = s.E + h * k3.E; a.t = s.t + h * k3.t; der(a, k4);
    const double ta = s.t, rda = s.u[0] * s.w[0] + s.u[1] * s.w[1] + s.u[2] * s.w[2] + s.u[3] * s.w[3];
    for (int i = 0; i < 4; ++i) { s.u[i] += h / 6 * (k1.u[i] + 2 * k2.u[i] + 2 * k3.u[i] + k4.u[i]); s.w[i] += h / 6 * (k1.w[i] + 2 * k2.w[i] + 2 * k3.w[i] + k4.w[i]); }
    s.E += h / 6 * (k1.E + 2 * k2.E + 2 * k3.E + k4.E); s.t += h / 6 * (k1.t + 2 * k2.t + 2 * k3.t + k4.t); ++steps;
    double xb[3]; pos(s, xb);
    const double rdb = s.u[0] * s.w[0] + s.u[1] * s.w[1] + s.u[2] * s.w[2] + s.u[3] * s.w[3]; const bool peri = rda < 0 && rdb >= 0;
    if (ph == 0 && ((peri && s.t > T1) || s.t >= T1 + 2 * M_PI)) { ph = 1; tA = s.t; for (int i = 0; i < 3; ++i) xa[i] = xb[i]; continue; }
    if (ph == 1) {
      const double dt = s.t - ta; for (int i = 0; i < 3; ++i) acc[i] += 0.5 * dt * (xa[i] + xb[i]); tw += dt; ++wsteps;
      if (std::isnan(EA)) EA = etot(s);
      if (wsteps % 64 == 0) { const double l = angmom(s); if (l < minL) minL = l; }
      const double b = std::fabs(s.u[3] * s.w[0] - s.u[2] * s.w[1] + s.u[1] * s.w[2] - s.u[0] * s.w[3]); if (b > bil) bil = b;
      if ((peri && s.t > TB) || s.t >= tA + std::ceil((TB - tA) / (2 * M_PI)) * 2 * M_PI) { ph = 2; tBw = s.t; } }
    for (int i = 0; i < 3; ++i) xa[i] = xb[i]; }
  EB = etot(s);
  std::printf("# 1398 L0 %.6f FX %.6e TH %.3f PH %.3f T0 %.1f T1 %.1f TEND %.1f DS %.6e\n", L0, FX, TH * 180 / M_PI, PH * 180 / M_PI, T0, T1, TEND, DS);
  std::printf("window %.6f %.6f (TB %.6f) NS %ld tw %.6f\n", tA, tBw, TB, NS, tw);
  std::printf("meanr %.12e %.12e %.12e\n", acc[0] / tw, acc[1] / tw, acc[2] / tw);
  std::printf("minL %.6e Ewin %.15e %.15e dE %.3e bilinear %.3e steps %ld wsteps %ld\n", minL, EA, EB, EB - EA, bil, steps, wsteps);
  return 0; }
