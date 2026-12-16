// Audit 1093: kin1090.cpp + arg 16 XROT: 1 = chi written and read in the frame turning with the precession (chi azimuth nu, fixed ellipse); 0 = kin1090.
// Audit 1090: kinematic model of the psi and chi fields of local1065 on a PRESCRIBED precessing Kepler orbit (no dynamics, no CREM run).
// Orbit: actions J, L (a = J^2/mu, e = sqrt(1-L^2/J^2)), angle theta = om0 + (1+p) nu, om0 set so that the sampled cycle starts at OM.
// psi phase rate (1+p) mu v^2 (clock + PCOR: 2 pi J (1+p) per cycle).  chi phase rate (SPHI, RCOR, MAS): p_r v_r - p * psi rate
//   + MS2 (theta_dot - Om2), Om2 = kap2 L / (mu C^2 r^3) [cycle integral 2 pi kap2 mu^0 / (C L)^2], and -pi/2 at every turning point.
// Field: writes every H at r(t) with weight |v| H/(sqrt(2 pi) W), Gaussian kernel cut at 3W on the DX grid, arrival after TAUEX, decay GAM.
// Output (cycle integrals for KAPPA = KAPR = 1, last cycle): Wpsi Npsi Apsi Nchi Achi Wchi(check)
//   N = torque impulse (dL), W = work (dE), A = apsidal angle change (Gauss) ; chi after CHIP (power-free) and CHIR (zero mean radial impulse).
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <vector>
using Cx = std::complex<double>;
int main(int c, char** v) {
  if (c < 16) { std::fprintf(stderr, "J L p mu C MS2 kap2 W DX GAM TAUEX BOX H OM NCYC\n"); return 1; }
  auto a_ = [&](int i) { return std::atof(v[i]); };
  const double J = a_(1), L = a_(2), p = a_(3), mu = a_(4), C = a_(5), MS2 = a_(6), kap2 = a_(7), W = a_(8), DX = a_(9), GAM = a_(10), TAUEX = a_(11), BOX = a_(12), H0 = a_(13), OM = a_(14);
  const int NC = std::atoi(v[15]); const bool XR = c > 16 && std::atoi(v[16]);
  const double a = J * J / mu, e = std::sqrt(std::max(0.0, 1 - L * L / (J * J))), om = mu / (J * J * J), T = 2 * M_PI / om, pl = L * L / mu;
  const int NT = (int)std::lround(T / H0); const double H = T / NT; const int ND = (int)std::lround(TAUEX / H);
  const int NG = (int)std::lround(2 * BOX / DX) + 1; std::vector<Cx> F((size_t)NG * NG), X((size_t)NG * NG);
  struct S { double r, nu, vr, vt, fp, fx, vv; }; std::vector<S> o(NT);   // one cycle; phases relative to the cycle start
  const double b = std::sqrt(1 - e * e); double nup = 0; (void)nup;
  // integral of dt/r^3 = (mu/L) * integral (1+e cos nu)/pl dnu = (mu/(L pl)) (nu + e sin nu)
  for (int k = 0; k < NT; ++k) { const double M = om * H * k; double E = M + e * std::sin(M); for (int it = 0; it < 100; ++it) { const double d = (E - e * std::sin(E) - M) / (1 - e * std::cos(E)); E -= d; if (std::fabs(d) < 1e-15) break; }
    const double ce = std::cos(E), se = std::sin(E), Ed = om / (1 - e * ce); S& s = o[k]; s.r = a * (1 - e * ce); s.nu = std::atan2(b * se, ce - e); if (s.nu < 0 && k > 0) s.nu += 2 * M_PI;
    if (k == 0) s.nu = 0; s.vr = a * e * se * Ed; s.vt = L / (mu * s.r); s.vv = s.vr * s.vr + s.vt * s.vt;
    const double full = J * (E + e * se), ang = L * s.nu; s.fp = (1 + p) * full;   // int p_r v_r dt = full - L nu
    const double g3 = (mu / (L * pl)) * (s.nu + e * std::sin(s.nu)), iO = kap2 * L / (mu * C * C) * g3;
    s.fx = (full - ang) - p * s.fp + MS2 * ((1 + p) * s.nu - iO) - ((e > 1e-9 && 2 * k > NT) ? M_PI / 2 : 0.0) - ((e > 1e-9 && k > 0) ? M_PI / 2 : 0.0); }   // -pi/2 just after pericentre (k=0 still before) and apocentre
  const double cp = (1 + p) * 2 * M_PI * J, iOc = kap2 * L / (mu * C * C) * (mu / (L * pl)) * 2 * M_PI;
  const double cx = 2 * M_PI * (J - L) - p * cp + MS2 * ((1 + p) * 2 * M_PI - iOc) - (e > 1e-9 ? M_PI : 0.0);
  const double gn = H / (std::sqrt(2 * M_PI) * W); const int KR = (int)std::ceil(3 * W / DX) + 1; std::vector<double> ex(2 * KR + 2), ey(2 * KR + 2);
  auto cr = [](double t, double w[4], double d[4]) { const double t2 = t * t, t3 = t2 * t;
    w[0] = (-t3 + 2 * t2 - t) / 2; w[1] = (3 * t3 - 5 * t2 + 2) / 2; w[2] = (-3 * t3 + 4 * t2 + t) / 2; w[3] = (t3 - t2) / 2;
    d[0] = (-3 * t2 + 4 * t - 1) / 2; d[1] = (9 * t2 - 10 * t) / 2; d[2] = (-9 * t2 + 8 * t + 1) / 2; d[3] = (3 * t2 - 2 * t) / 2; };
  const long n1 = (long)NC * NT, n0 = n1 - NT;   // sampled cycle: [n0, n1); orientation of its pericentre = OM
  double Wp = 0, Np = 0, Ap = 0, I0 = 0, G0 = 0, Nc = 0, Ac = 0, Wc = 0, Ne = 0, Ae = 0;
  auto apsis = [&](const S& s, double Fr, double Ft) { return e > 1e-9 ? std::sqrt(pl * mu) / e * (-std::cos(s.nu) * Fr + (1 + s.r / pl) * std::sin(s.nu) * Ft) / mu : 0.0; };
  for (long n = 0; n < n1; ++n) {
    const long m = n - ND;   // write of time index m arrives now (before the force evaluation)
    if (m >= 0) { const S& s = o[m % NT]; const long k = m / NT; const double th = OM + (1 + p) * s.nu + 2 * M_PI * p * (k - (NC - 1)), x = s.r * std::cos(th), y = s.r * std::sin(th);
      const double w = gn * std::sqrt(s.vv) * std::exp(GAM * H * (n - n1)); const Cx ep = w * std::polar(1.0, s.fp + std::fmod(cp, 2 * M_PI) * (k - NC)), ec = w * std::polar(1.0, s.fx + std::fmod(cx, 2 * M_PI) * (k - NC));
      auto dep = [&](double px, double py, Cx am, std::vector<Cx>& Z) { const int i0 = (int)std::lround((px + BOX) / DX), j0 = (int)std::lround((py + BOX) / DX);
        for (int q = -KR; q <= KR; ++q) { const double dx = -BOX + (i0 + q) * DX - px, dy = -BOX + (j0 + q) * DX - py; ex[q + KR] = std::exp(-dx * dx / (2 * W * W)); ey[q + KR] = std::exp(-dy * dy / (2 * W * W)); }
        for (int q = -KR; q <= KR; ++q) { const int i = i0 + q; if (i < 0 || i >= NG) continue; const double dx = -BOX + i * DX - px, rem = 9 * W * W - dx * dx; if (rem < 0) continue; const double hy = std::sqrt(rem);
          int ja = std::max(0, (int)std::ceil((py - hy + BOX) / DX - 1e-12)), jb = std::min(NG - 1, (int)std::floor((py + hy + BOX) / DX + 1e-12)); ja = std::max(ja, j0 - KR); jb = std::min(jb, j0 + KR);
          const Cx A = am * ex[q + KR]; Cx* f = &Z[(size_t)i * NG]; for (int j = ja; j <= jb; ++j) f[j] += A * ey[j - j0 + KR]; } };
      dep(x, y, ep, F); if (XR) dep(s.r * std::cos(s.nu), s.r * std::sin(s.nu), ec, X); else dep(x, y, ec, X); }
    if (n < n0) continue;
    const S& s = o[n % NT]; const double th = OM + (1 + p) * s.nu, ct = std::cos(th), st = std::sin(th), x = s.r * ct, y = s.r * st, gx = (x + BOX) / DX, gy = (y + BOX) / DX; const int ix = (int)std::floor(gx), iy = (int)std::floor(gy);
    double wx[4], dx[4], wy[4], dy[4]; cr(gx - ix, wx, dx); cr(gy - iy, wy, dy); Cx fx = 0, fy = 0, hx = 0, hy = 0;
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) { const size_t id = (size_t)(ix - 1 + i) * NG + (iy - 1 + j); fx += dx[i] * wy[j] * F[id]; fy += wx[i] * dy[j] * F[id]; }
    const double cq = XR ? std::cos(s.nu) : ct, sq = XR ? std::sin(s.nu) : st, hgx = (s.r * cq + BOX) / DX, hgy = (s.r * sq + BOX) / DX; const int jx = (int)std::floor(hgx), jy = (int)std::floor(hgy); cr(hgx - jx, wx, dx); cr(hgy - jy, wy, dy);
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) { const size_t id = (size_t)(jx - 1 + i) * NG + (jy - 1 + j); hx += dx[i] * wy[j] * X[id]; hy += wx[i] * dy[j] * X[id]; }
    const double dec = std::exp(-GAM * H * (n - n1)) / DX; const Cx qp = std::polar(dec, -(s.fp - std::fmod(cp, 2 * M_PI))), qc = std::polar(dec, -(s.fx - std::fmod(cx, 2 * M_PI)));
    const double ax = (fx * qp).real(), ay = (fy * qp).real(), bx = (hx * qc).real(), by = (hy * qc).real();
    const double Fr = ax * ct + ay * st, Ft = -ax * st + ay * ct; Wp += H * (Fr * s.vr + Ft * s.vt); Np += H * s.r * Ft; Ap += H * apsis(s, Fr, Ft);
    double Cr = bx * cq + by * sq, Ct = -bx * sq + by * cq; const double wv = (Cr * s.vr + Ct * s.vt) / s.vv; Cr -= wv * s.vr; Ct -= wv * s.vt;
    const double er = 1 - s.vr * s.vr / s.vv, et = -s.vr * s.vt / s.vv; I0 += H * Cr; G0 += H * er; Nc += H * s.r * Ct; Ac += H * apsis(s, Cr, Ct); Ne += H * s.r * et; Ae += H * apsis(s, er, et); Wc += H * (Cr * s.vr + Ct * s.vt); }
  const double Cb = I0 / G0; Nc -= Cb * Ne; Ac -= Cb * Ae;
  std::printf("%.12e %.12e %.12e %.12e %.12e %.2e\n", Wp, Np, Ap, Nc, Ac, Wc); }
