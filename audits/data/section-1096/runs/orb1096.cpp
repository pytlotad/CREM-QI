// Audit 1096: posthoc_orb1094.cpp + XROT 2: psi grid also turns with the apsis; psi phase = action in that frame, p_r dr + L dtheta', theta' = theta / (1 + p)
//   (2 pi J per radial cycle; replaces PCOR).  Use with RCOR 0 (chi phase = J_r + spin term).
// Audit 1094 post hoc: orb1094.cpp with env RCOR (default 1 = orb1094; 0 = no -p * psi phase in the chi clock).
// Audit 1094: lock point (J, L) of the psi + chi fields with the orbit DEFORMED by the field forces (kin1090 / kin1093: prescribed Kepler ellipse).
// Cycle: Newton orbit in -1/r plus F(t) = KAPPA F_psi + KAPR F_chi (tables of the previous iteration, time scaled to the period), start at the pericentre;
// (r0, v0) chosen so that J = (1/2pi) oint mu v^2 dt - L_mean pF and L_mean (time mean) take the requested values; pF = (dtheta - 2 pi) / 2 pi of that orbit.
// p = pF + p_rel, p_rel = 1 / (2 C^2 L^2) (relativistic apsidal advance; other O(1/C^2) deformations omitted).  Fields, phases, CHIP, CHIR, MAS, XROT as kin1093.
// D = cycle-mean mechanical energy + mu / (2 J^2) of the Newton orbit (0 for an undeformed ellipse; level shift by the field forces at given J, L).
// Solve W_psi = 0 and KAPPA N_psi + KAPR N_chi = 0 by chord Newton while the force tables are iterated.  DEF 0: forces not fed back (prescribed ellipse).
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
using Cx = std::complex<double>; using Vd = std::vector<double>;
static double mu, C, MS2, kap2, W, DX, GAM, TAUEX, BOX, H0, OM, KP, KR; static int XR, DEF; static const double RC = std::getenv("RCOR") ? std::atof(std::getenv("RCOR")) : 1.0;
struct S { double r, th, vr, vt, fp, fx; }; static std::vector<S> o; static double EN_, DD_, T_, dth_, pF_, p_, cp_, cx_; static Vd Frt, Ftt;   // forces per step (physical)
static double Fi(const Vd& F, double u) { if (F.empty()) return 0; const int n = (int)F.size(); double x = u * n; int i = (int)std::floor(x); const double f = x - i; return F[((i % n) + n) % n] * (1 - f) + F[((i + 1) % n + n) % n] * f; }
// one radial cycle; returns actions
static void cyc(double r0, double v0, double& T, double& A, double& Lm, double& dth, std::vector<S>* out, double HH) {
  const double h = 0.0025; auto run = [&](double Tg, double step, long nmax, std::vector<S>* ou) { double r = r0, vr = 0, l = r0 * v0, th = 0, t = 0, a = 0, lm = 0, ar = 0, ig = 0; bool apo = false; double pvr = 0;
    for (long k = 0;; ++k) { if (ou) ou->push_back({r, th, vr, l / r, a, ar}), (*ou).back().fx = ar; if (ou && k + 1 == nmax) { T = t + step; A = a; Lm = lm / t; dth = th; return; }
      auto f = [&](double rr, double vv, double ll, double tt, double* d) { const double u = tt / Tg; d[0] = vv; d[1] = ll * ll / (rr * rr * rr) - 1 / (mu * rr * rr) + Fi(Frt, u) / mu; d[2] = rr * Fi(Ftt, u) / mu; d[3] = ll / (rr * rr); d[4] = mu * (vv * vv + ll * ll / (rr * rr)); d[5] = mu * vv * vv; d[6] = mu * ll; };
      double a1[7], a2[7], a3[7], a4[7]; f(r, vr, l, t, a1); f(r + step / 2 * a1[0], vr + step / 2 * a1[1], l + step / 2 * a1[2], t + step / 2, a2); f(r + step / 2 * a2[0], vr + step / 2 * a2[1], l + step / 2 * a2[2], t + step / 2, a3); f(r + step * a3[0], vr + step * a3[1], l + step * a3[2], t + step, a4);
      double d[7]; for (int z = 0; z < 7; ++z) d[z] = step / 6 * (a1[z] + 2 * a2[z] + 2 * a3[z] + a4[z]); pvr = vr; const double nv = vr + d[1];
      if (!ou && pvr < 0 && nv >= 0 && apo) { double x = -pvr / (nv - pvr); for (int it = 0; it < 3; ++it) { const double vx = pvr + step * (a1[1] * x + (4 * a2[1] - 3 * a1[1] - a4[1]) * x * x / 2 + (2 * a1[1] + 2 * a4[1] - 4 * a2[1]) * x * x * x / 3), ax = a1[1] + x * (a4[1] - a1[1]); x -= vx / (step * ax); }
        auto q = [&](int z) { return step * (a1[z] * x + (4 * a2[z] - 3 * a1[z] - a4[z]) * x * x / 2 + (2 * a1[z] + 2 * a4[z] - 4 * a2[z]) * x * x * x / 3); }; T = t + x * step; A = a + q(4); Lm = (lm + q(6)) / T; dth = th + q(3); return; }
      if (nv < 0) apo = true; r += d[0]; vr = nv; l += d[2]; th += d[3]; a += d[4]; ar += d[5]; lm += d[6]; ig += 0; t += step; } };
  if (!out) { double Tg = T; for (int z = 0; z < 3; ++z) { run(Tg, h, 0, nullptr); Tg = T; } } else { run(T, HH, std::lround(T / HH), out); } }
static void orbit(double J, double L) {   // builds o[], T_, p_ for given actions
  const double a = J * J / mu, e = std::sqrt(1 - L * L / (J * J)); double r0 = a * (1 - e), v0 = L / (mu * r0); double T = 2 * M_PI * J * J * J / mu, A, Lm, dt;
  auto g = [&](double r, double v, double& gJ, double& gL) { cyc(r, v, T, A, Lm, dt, nullptr, 0); const double pf = (dt - 2 * M_PI) / (2 * M_PI); gJ = A / (2 * M_PI) - Lm * pf - J; gL = Lm - L; };
  for (int it = 0; it < 12; ++it) { double f1, f2, x1, x2, y1, y2; g(r0, v0, f1, f2); if (std::fabs(f1) + std::fabs(f2) < 1e-11) break; const double hr = 1e-6 * r0, hv = 1e-6 * v0; g(r0 + hr, v0, x1, x2); g(r0, v0 + hv, y1, y2);
    const double a11 = (x1 - f1) / hr, a12 = (y1 - f1) / hv, a21 = (x2 - f2) / hr, a22 = (y2 - f2) / hv, D = a11 * a22 - a12 * a21; r0 -= (f1 * a22 - f2 * a12) / D; v0 -= (a11 * f2 - a21 * f1) / D; }
  cyc(r0, v0, T, A, Lm, dt, nullptr, 0); EN_ = mu * v0 * v0 / 2 - 1 / r0; const int NT = (int)std::lround(T / H0); const double H = T / NT; T_ = T; dth_ = dt; pF_ = (dt - 2 * M_PI) / (2 * M_PI); const double prel = 1 / (2 * C * C * L * L); p_ = pF_ + prel;
  o.clear(); o.reserve(NT + 1); double T2 = T, A2, L2, d2; { std::vector<S> tmp; tmp.reserve(NT + 1); cyc(r0, v0, T2, A2, L2, d2, &tmp, H); o = tmp; } while ((int)o.size() > NT) o.pop_back();
  double ig = 0; const double Ar = A; double Arr = 0; bool apo = false; { const S& z = o[NT - 1]; Arr = z.fx + H * mu * z.vr * z.vr / 2; }
  for (int k = 0; k < NT; ++k) { S& s = o[k]; if (k) { const S& q = o[k - 1]; ig += 0.5 * H * (q.vt / (q.r * q.r) + s.vt / (s.r * s.r)); } if (s.vr < 0) apo = true;
    const double aN = s.fp, arN = s.fx, thT = s.th * (1 + 2 * M_PI * prel / dt); s.fp = XR == 2 ? arN + (aN - arN) / (1 + pF_) : aN * (1 + prel) + pF_ * arN; s.fx = arN - RC * p_ * s.fp + MS2 * (thT - kap2 / (C * C) * ig) - (apo ? M_PI / 2 : 0) - (k > 0 ? M_PI / 2 : 0); s.th = thT; }
  { double w = 0, wm = 0; auto P = [&](int k) { const S& z = o[k % NT]; const double u = double(k) / NT; return Fi(Frt, u) * z.vr + Fi(Ftt, u) * z.vt; }; for (int k = 0; k < NT; ++k) { wm += w / NT; w += 0.5 * H * (P(k) + P(k + 1)); } DD_ = EN_ + wm + mu / (2 * J * J); }   // mean mechanical energy + mu / 2J^2
  const double igc = ig + 0.5 * H * (o[NT - 1].vt / (o[NT - 1].r * o[NT - 1].r) + o[0].vt / (o[0].r * o[0].r)); cp_ = XR == 2 ? Arr + (Ar - Arr) / (1 + pF_) : Ar * (1 + prel) + pF_ * Arr; cx_ = Arr - RC * p_ * cp_ + MS2 * (2 * M_PI * (1 + p_) - kap2 / (C * C) * igc) - M_PI; }
struct R { double Wp, Np, Nc; Vd fr, ft; };
static R fields() {
  const int NT = (int)o.size(); const double H = T_ / NT; const int ND = (int)std::lround(TAUEX / H), NC = (int)std::ceil(10 / (GAM * T_)), NG = (int)std::lround(2 * BOX / DX) + 1; std::vector<Cx> F((size_t)NG * NG), X((size_t)NG * NG);
  const double gn = H / (std::sqrt(2 * M_PI) * W); const int K = (int)std::ceil(3 * W / DX) + 1; Vd ex(2 * K + 2), ey(2 * K + 2); const double fX = 1 / (1 + p_);
  auto cr = [](double t, double w[4], double d[4]) { const double t2 = t * t, t3 = t2 * t; w[0] = (-t3 + 2 * t2 - t) / 2; w[1] = (3 * t3 - 5 * t2 + 2) / 2; w[2] = (-3 * t3 + 4 * t2 + t) / 2; w[3] = (t3 - t2) / 2;
    d[0] = (-3 * t2 + 4 * t - 1) / 2; d[1] = (9 * t2 - 10 * t) / 2; d[2] = (-9 * t2 + 8 * t + 1) / 2; d[3] = (3 * t2 - 2 * t) / 2; };
  auto dep = [&](double px, double py, Cx am, std::vector<Cx>& Z) { const int i0 = (int)std::lround((px + BOX) / DX), j0 = (int)std::lround((py + BOX) / DX);
    for (int q = -K; q <= K; ++q) { const double dx = -BOX + (i0 + q) * DX - px, dy = -BOX + (j0 + q) * DX - py; ex[q + K] = std::exp(-dx * dx / (2 * W * W)); ey[q + K] = std::exp(-dy * dy / (2 * W * W)); }
    for (int q = -K; q <= K; ++q) { const int i = i0 + q; if (i < 0 || i >= NG) continue; const double dx = -BOX + i * DX - px, rem = 9 * W * W - dx * dx; if (rem < 0) continue; const double hy = std::sqrt(rem);
      int ja = std::max(0, (int)std::ceil((py - hy + BOX) / DX - 1e-12)), jb = std::min(NG - 1, (int)std::floor((py + hy + BOX) / DX + 1e-12)); ja = std::max(ja, j0 - K); jb = std::min(jb, j0 + K);
      const Cx A = am * ex[q + K]; Cx* f = &Z[(size_t)i * NG]; for (int j = ja; j <= jb; ++j) f[j] += A * ey[j - j0 + K]; } };
  auto grad = [&](const std::vector<Cx>& Z, double th, double r, Cx q, double& Fr, double& Ft) { const double ct = std::cos(th), st = std::sin(th), gx = (r * ct + BOX) / DX, gy = (r * st + BOX) / DX; const int ix = (int)std::floor(gx), iy = (int)std::floor(gy); double wx[4], dx[4], wy[4], dy[4]; cr(gx - ix, wx, dx); cr(gy - iy, wy, dy);
    Cx a = 0, b = 0; for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) { const Cx z = Z[(size_t)(ix - 1 + i) * NG + (iy - 1 + j)]; a += dx[i] * wy[j] * z; b += wx[i] * dy[j] * z; } const double ax = (a * q).real(), ay = (b * q).real(); Fr = ax * ct + ay * st; Ft = -ax * st + ay * ct; };
  const long n1 = (long)NC * NT, n0 = n1 - NT; R z; z.Wp = z.Np = z.Nc = 0; z.fr.assign(NT, 0); z.ft.assign(NT, 0); Vd cr_(NT), ct_(NT); double I0 = 0, G0 = 0;
  for (long n = 0; n < n1; ++n) { const long m = n - ND;
    if (m >= 0) { const S& s = o[m % NT]; const long k = m / NT; const double th = OM + s.th + 2 * M_PI * p_ * (k - (NC - 1)), w = gn * std::sqrt(s.vr * s.vr + s.vt * s.vt) * std::exp(GAM * H * (n - n1));
      const Cx ep = w * std::polar(1.0, s.fp + std::fmod(cp_, 2 * M_PI) * (k - NC)), ec = w * std::polar(1.0, s.fx + std::fmod(cx_, 2 * M_PI) * (k - NC)); if (XR == 2) dep(s.r * std::cos(s.th * fX), s.r * std::sin(s.th * fX), ep, F); else dep(s.r * std::cos(th), s.r * std::sin(th), ep, F);
      if (XR) dep(s.r * std::cos(s.th * fX), s.r * std::sin(s.th * fX), ec, X); else dep(s.r * std::cos(th), s.r * std::sin(th), ec, X); }
    if (n < n0) continue; const int i = (int)(n % NT); const S& s = o[i]; const double dec = std::exp(-GAM * H * (n - n1)) / DX, vv = s.vr * s.vr + s.vt * s.vt; double Pr, Pt, Cr, Ct;
    grad(F, XR == 2 ? s.th * fX : OM + s.th, s.r, std::polar(dec, -(s.fp - std::fmod(cp_, 2 * M_PI))), Pr, Pt); grad(X, XR ? s.th * fX : OM + s.th, s.r, std::polar(dec, -(s.fx - std::fmod(cx_, 2 * M_PI))), Cr, Ct);
    z.Wp += H * (Pr * s.vr + Pt * s.vt); z.Np += H * s.r * Pt; const double wv = (Cr * s.vr + Ct * s.vt) / vv; Cr -= wv * s.vr; Ct -= wv * s.vt; cr_[i] = Cr; ct_[i] = Ct; I0 += H * Cr; G0 += H * (1 - s.vr * s.vr / vv); z.fr[i] = KP * Pr; z.ft[i] = KP * Pt; }
  const double Cb = I0 / G0; for (int i = 0; i < NT; ++i) { const S& s = o[i]; const double vv = s.vr * s.vr + s.vt * s.vt, a = cr_[i] - Cb * (1 - s.vr * s.vr / vv), b = ct_[i] + Cb * s.vr * s.vt / vv; z.Nc += H * s.r * b; z.fr[i] += KR * a; z.ft[i] += KR * b; }
  return z; }
int main(int c, char** v) {
  if (c < 20) { std::fprintf(stderr, "J L mu C MS2 kap2 W DX GAM TAUEX BOX H OM KAPPA KAPR XROT DEF NIT TOL\n"); return 1; }
  double J = std::atof(v[1]), L = std::atof(v[2]); double* g[] = {&mu, &C, &MS2, &kap2, &W, &DX, &GAM, &TAUEX, &BOX, &H0, &OM, &KP, &KR}; for (int i = 0; i < 13; ++i) *g[i] = std::atof(v[3 + i]); XR = std::atoi(v[16]); DEF = std::atoi(v[17]); const int NIT = std::atoi(v[18]); const double TOL = std::atof(v[19]);
  auto ev = [&](double j, double l) { orbit(j, l); return fields(); }; auto G = [&](const R& r, double f[2]) { f[0] = r.Wp; f[1] = KP / KR * r.Np + r.Nc; };
  R b = ev(J, L); double f0[2], f1[2], f2[2]; G(b, f0); const double d = 2e-5; { R q = ev(J + d, L); G(q, f1); q = ev(J, L + d); G(q, f2); } const double a11 = (f1[0] - f0[0]) / d, a12 = (f2[0] - f0[0]) / d, a21 = (f1[1] - f0[1]) / d, a22 = (f2[1] - f0[1]) / d, D = a11 * a22 - a12 * a21;
  std::printf("# start Wp %.4e Np %.4e Nc %.4e pF %.3e | dWp/dJ %.4e dNc/dL %.4e\n", b.Wp, b.Np, b.Nc, pF_, a11, a22);
  for (int it = 1; it <= NIT; ++it) { const double dj = -(f0[0] * a22 - f0[1] * a12) / D, dl = -(a11 * f0[1] - a21 * f0[0]) / D; J += dj; L += dl; if (DEF) { Frt = b.fr; Ftt = b.ft; } b = ev(J, L); G(b, f0);
    const double ej = -(f0[0] * a22 - f0[1] * a12) / D, el = -(a11 * f0[1] - a21 * f0[0]) / D; std::printf("%d J %.10f L %.10f p %.6e D %.6e next %+.1e %+.1e\n", it, J, L, p_, DD_, ej, el); std::fflush(stdout); if (it > 1 && std::fabs(ej) < TOL && std::fabs(el) < 5 * TOL) break; }
  return 0; }
