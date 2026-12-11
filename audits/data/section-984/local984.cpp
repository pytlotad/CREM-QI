// Audit 984: local982.cpp + RADRAD (1: copy write amplitude x cos(S - pi/4), S = radial action from the last periapsis, own counter S_acc += dt max(0,
//   (p_rel . n)(v_rel . n)) at the writes; outbound S = S_acc - S0, inbound 2 S_h - (S_acc - S0); 1 before the first periapsis).  Unset: identical to local982.
// Audit 982: local981.cpp + RADSYM (1: every seed -> P_0, the upper copy in the RD dipoles -> P_0 when l_u = sgn(L) nint(|L| - 1/2) = 0;
//   2: also P_{l_u} for l_u != 0; P_l F(x) = (1 / 72) sum_a e^{i l alpha_a} F(R_{-alpha_a} x), alpha_a = 5 a degrees, nearest node of the copy grid).
//   Unset: output identical to local981.
// Audit 981: local979.cpp + RADANG (1: copy write phase l_w theta_w, theta_w = atan2 of the relative position, l_w = sgn(L) nint(|L| - 1/2) from the
//   system angular momentum at the write (Langer); no E t term, no radial phase; read unchanged e^{-i E t}).  Unset: output identical to local979.
// Audit 979: local977.cpp + RADCUT (k > 0: cut of the copy kernel on the fine grid at k RADWC (or k W) instead of min(5 RADWC, 3 W); only with
//   RADSUB > 1).  Unset: output identical to local977.
// Audit 977: local976.cpp + RADSUB (integer, default 1 = local976 bytewise; > 1: the radiating copy FC -- write, dumps, seeds, RD dipoles -- on its own
//   grid with the same BOX and step DXC = DX / RADSUB, written once per sample at t_w + TAUEX with kernel RADWC (or W), cut at min(5 RADWC, 3 W);
//   needs WDELAY 0; the guiding field F unchanged).
// Audit 976: local975.cpp + RADWC (kernel width of the radiating copy only, 0 < RADWC <= W; weight w (W / RADWC) exp(-d^2 / (2 RADWC^2) + GAM t_arr);
//   the guiding field F keeps W).  Unset: output identical to local975.
// Audit 975: local974.cpp + RADW (1: the radiating copy is written e^{i pc_w} like the guiding field F, without the E_w t_w term, which under
//   CLOCK 3 double-counts the energy; read unchanged e^{-i E t}).  Unset: output identical to local974.
// Audit 974: local972.cpp + RADOUTS (copy dumps to RADOUT.k at the listed times) + RADINS (several dump files as multi seeds: file x angle x size,
//   with RADPM also '-').  Unset: output identical to local972.
// Audit 972: local971.cpp + P2REL (p2 of RR 6 from the relativistic energy at the step start between the model energies E1, E2 of the seed) + OMACT
//   (Omega of the RR 6 torque = 2 pi / last full cycle period instead of Kepler).  Both 0: output identical to local971.
// Audit 971: local970.cpp + RR 6: after the multi seeds, in [TSEED, TSEED + ADW] the orientation-averaged |d12|^2 = |Z|^2 / (n1 n2) (Z = sum (r - d0) a1 conj(a2))
//   gives A_dyn = 4 w^3 <|d12|^2> / (3 C^3) ('# 971 ADYN'); from TSEED + ADW a drag P = FACC w A_dyn p1 p2 on the relative motion (p2 from the Newtonian energy
//   between E1N and E2N, p1 = max(1 - p2, DELTA)) applied as an azimuthal force (N / r) phi^, N = -P / Omega (J_r conserved on average); '# 971 HALF' at p2 <= 1/2.  Use with GBAL 1, TDRAG = TSEED + ADW.  RR != 6: output identical to local970.
// Audit 970: local969.cpp + RADORB (copy written with the orbital phase phi + MS1 Phi1 + MS2 Phi2, Phi_k the running integrals of Omega_k) + RADPM
//   (each multi seed also with the opposite sign; RD triples: K '+' then K '-').  Both 0: output identical to local969.  Print only.
// Audit 969: local968.cpp + RADROTS / RADS0S (comma lists; unset -> output identical to local968): at TSEED the dumped 1s copy is rotated by each angle
//   (degrees, nearest cell) and scaled to each size (norm as 968), giving K seeds; each RD sample adds '# 969 RD t E' + (dx dy p1) per seed.  Print only.
// Audit 968: local965.cpp + RAD (default 0; RAD 0 -> output identical to local965; RAD 1 -> lines without '# 968' identical): a radiating copy FC of the
//   field (same writes, kernel, GAM, TAUEX) carrying the own frequency e^{i (phi_w + E_w t_w)} (E_w mechanical energy at the write; read e^{-i E t});
//   RADOUT: dump of the copy at the end; RADIN / TSEED / RADS0: the dumped 1s copy injected as seed F1 (energy E1) with sum|F1|^2 = RADS0^2 sum|FC|^2;
//   RDDT / RDW: '# 968 RD t dx dy p1 E' (dipole of |FC e^{-iEt} + F1 e^{-iE1 t}|^2) from TSEED - RDW to TSEED + RDW.  Print only; guidance untouched.
// Audit 965: local964.cpp + SOF 2 (as local961: plane rotation without the in-plane velocity term and force) + in the D3 branch: clock factor
//   0 (SPS, S state) / fSO (SOQ, non-S) / 1 on S . Omega, and SSD with the 3D partner dipole field B_1 = [3 (mu2 . R^) R^ - mu2] / r^3 (mu_k vectors
//   g_k q_k S_k / (2 m_k C)); clock -= SSD (1/2) fSO sum S_k . Omega_k^dip (phase only; spins do not precess in the dipole field).  D3 0: as local964.
// Audit 964: local962.cpp + SOQ (as local957: in non-S states the Thomas-BMT clock term x (l + 1/2)^2 / (l (l + 1))) + SSD (default 0; DIP was taken): in the planar
//   spin branch, in non-S states, the partner's magnetic dipole field B_1 = -mu_2 / r^3, B_2 = -mu_1 / r^3 (mu_k = g_k q_k MS_k / (2 m_k C) along n,
//   r in the plane) enters Thomas-BMT; clock -= SSD (1/2) (MS1 Omega_1^dip + MS2 Omega_2^dip) x fSO (if SOQ) -- the mutual dipole energy
//   U = mu_1 mu_2 / r^3 counted once.  Phi columns unchanged.  Header "# 964 ..." when SOQ or SSD != 0.  SOQ 0 SSD 0: output identical to local962.
// Audit 962: local955.cpp + ANN (default 0; ANN 0 -> output identical to local955): at a contact event (same branch as DARW / HFC, DSEL 1 -> |Lc| < LTH)
//   s.phi -= ANN 2 pi dJa PT, dJa = 2 mu^2 / (M1 M2 C^2) (one-photon virtual annihilation, dE = 2 pi |psi(0)|^2 / (m^2 C^2)), PT = 1 for MS1 MS2 > 0
//   (triplet, o-Ps), else 0.  Header line "# 962 ANN x PT x dJa x" only when ANN != 0.  For particle-antiparticle systems only (Ps).
// Audit 955: local947.cpp + HFC / SPS (default 0 / 0; both 0 -> output identical to local947).  HFC: at a contact event (same branch as DARW,
//   DSEL 1 -> |Lc| < LTH) s.phi -= HFC 2 pi (2/3) G1 G2 mu^2 / (M1 M2 C^2) SS, SS = +1/4 (MS1 MS2 > 0, F=1 / o-Ps), -3/4 (MS1 MS2 < 0, F=0 / p-Ps),
//   0 without spin (Fermi contact as a phase per pericentre: dJ = (2/3) g1 g2 mu^2 / (m1 m2 C^2) <S1.S2>).  SPS 1: in an S state (inS = |Lc| < LTH
//   of the last completed cycle; at start |N0 sqrt(1 - E0^2)| < LTH) the psi clock gets no MS Omega (Thomas-BMT) term.  Headers "# 955 ..." only when set.
// Audit 947: local946.cpp + DSEL / LTH (default 0 / 1; DSEL 0 -> as 946): with DARW != 0 and DSEL 1 the contact phase only at events whose
//   completed-cycle mean orbital action |Lc| < LTH (classical l = L - 1/2 = 0); lines "# 947 ..." (header, final contact / event counts) only when DSEL != 0.
// Audit 946: local923.cpp + DARW (default 0; DARW 0 -> output identical to local923): at every cycle event (pericentre) the psi source phase
//   s.phi -= DARW * pi / C^2 (contact of S states as a phase per pericentre passage; lock 2 pi J + delta = 2 pi n -> dJ = +DARW / (2 C^2),
//   dE = +DARW mu / (2 C^2 n^3) = Darwin + orbit-orbit contact, import 17).  Acts in every state.  Header line "# 946 DARW x" only when DARW != 0.
// Audit 923: local922.cpp + RCOR (default 0; RCOR 0 -> output identical to local922; needs RCLK and PCOR): RCOR 1 adds -Pc * (psi source-phase
//   rate after PCOR) to the chi-clock rate, Pc = p_{k-1} as in PCOR; chi reading per radial cycle = Jr - 1/2 - p J (1 + p) (radial phase in the frame
//   turning with the periapsis precession, like the psi clock).  Header line "# 923 RCOR 1".  Columns unchanged (dpr = corrected reading; Jr = raw
//   radial action, accumulated from rrate + Pc * psi rate).
// Audit 922: local921.cpp + CHIR (default 0; CHIR 0 -> output identical to local921; with RCLK and CHIP): CHIR 1 adds -C_b e to the chi force after
//   CHIP, e = n - (n.v^) v^ (perpendicular to v_rel, so still power-free), C_b = I_0 / G of the previous cycle (I_0 = cycle integral of F_chi.n before the
//   return, G = of e.n); the cycle-mean radial impulse of chi vanishes.  Columns Cb Ir0 appended; Nch / FEM chi columns include the return.
// Audit 921: local920.cpp + FEM (print only, default 0; FEM 0 -> output identical to local920; MODE 1 only): FEM 1 appends to each cycle row the cycle
//   integrals of work F1.u1 + F2.u2, torque x1 x F1 + x2 x F2 and radial impulse F_rel.n (F_rel = (M1 F2 - M2 F1) / MT) per force component
//   E (LW electric), B (LW magnetic), X (XRET), L (LL), S (SAVG / SRET return), p (psi), c (chi after CHIP), o (spin-orbit, print only, spin along z),
//   the cycle means of muL = (x1 x u1 - x2 x u2) / 2c and h_so = K_n L_n / r^3, and L = Sum x x p, K = Sum (gamma - 1) m c^2 at the event.
// Audit 920: local919.cpp + PCOR (default 0; PCOR 0 -> output identical to local919): PCOR 1 adds Pc (p_rel.n)(v_rel.n) to the psi source-phase rate,
//   Pc = (|dtheta| - 2 pi) / 2 pi of the previous cycle (0 in cycle 0), so the source phase per angular revolution is 2 pi (Jr + L) = 2 pi J.
// Audit 919: local918.cpp + PHD (print only, default 0): PHD 1 appends to each cycle row "dps dpr thps cps thch cch Nps Nch": source-phase and radial-
//   clock increments per cycle / 2 pi (dpr with the Maslov steps), arg and modulus of the cycle mean of psi(r) e^{-i phi_s} / |psi| and of chi(r) e^{-i phi_r} / |chi|
//   (sampled at the start of each step like Rread), and the cycle integrals of the psi and chi (after CHIP) torques (r x F)_z on the relative motion.
//   PHD 0: output identical to local918.
// Audit 918: local915.cpp + PSTART (initial condition only, default 0): PSTART 1 sets p_i = m_i v_i at the pericentre (v_i Keplerian), so the
//   Sommerfeld angular momentum Sum x_i x p_i = mu r_p v_p = N0 sqrt(1 - E0^2) exactly (PSTART 0: p_i = m_i gamma(v_i) v_i, L gamma_p).  Header
//   "# 918 PSTART 1" only when PSTART != 0.  PSTART 0: output identical to local915.
// Audit 915: local904.cpp + EEV (print only, default 0): EEV 1 appends to each cycle row Eev (2nd-degree Lagrange through the EJ value at the
//   ends of the last three steps, evaluated at the event time t - tfrac) and Eev1 (linear between the two bracketing step ends).  Motion untouched.
// Audit 904: local903.cpp + D3 / SOF / TILT (MODE 0, quasi-3D, stage L2).  D3 1: the planar state lives in the orbital-plane frame (e1, e2, n),
//   integrated with RK4 (de/dt = omega_perp x e, omega_perp = (K - K_n n) / r^3, K = sum k_i S_i); spins are 3D vectors, dS_i/dt = Omega_i x S_i
//   with the full Thomas-BMT Omega_i from 3D Coulomb E and Biot-Savart B (inertial velocities); clock -= sum S_i . Omega_i.  SOF 1: spin-orbit
//   force from H_SO = sum k_i (L . S_i) / r^3, k_i = [(g_i - 1) / (2 m_i^2) + g_i / (2 m_1 m_2)] / c^2 (leading order): in-plane terms with
//   K_n and the plane rotation omega_perp.  TILT: initial spin angle to n (deg).  Frame re-orthonormalised and |S_i| restored after each step.
//   Extra columns "nx ny nz S1x S1y S1z S2x S2y S2z Ln EH r3m".  D3 0: output identical to local903.
// Audit 903: local902.cpp + KRAMP (> 0: the chi force is multiplied by min(1, t / KRAMP), a linear ramp from 0 to KAPR, before the CHIP
//   projection; header "# 903 KRAMP").  KRAMP 0: output identical to local902.
// Audit 902: local901.cpp + WDG (diagnostic only): work of the psi force (KAPPA grad Re[psi e^{-i phi}]) and of the chi force (after CHIP)
//   on the relative motion, w = F . v_rel, integrated with the RK4 weights from t = 0; header "# 902 WDG 1 E0", extra columns "E12 Wps Wch"
//   (energy at full precision, W_psi, W_chi).  WDG 0: output identical to local901.
// Audit 901: local900.cpp + CHIP (with RCLK != 0): power-free chi guidance, KAPR grad Re[chi e^{-i phi_r}] replaced by its component
//   perpendicular to v_rel (zero power at every instant; in MODE 0 the Kepler energy and J are untouched, chi can move only L).  CHIP 0: output
//   identical to local900.  Base program MODE 1 from 901: EFIX 1 CANON 1 XRET 1 LL 1 SRET 1 SAVG 1 (declared, defaults unchanged).
// Audit 900: local899.cpp + SAVG (with LL 1, SRET != 0): orbit-averaged return instead of the instantaneous one, F_s = a v_rel + c phi^ on the
//   relative motion (particle 2 +F_s, 1 -F_s; phi^ = z x r^), a, c constant within a cycle, solved at each cycle end from that cycle's integrals:
//   a <v^2> + c <v_phi> = -SRET <P_LL>, a <(r x v)_z> + c <r> = -SRET <N_LL> (N_LL = sum (x_i - X_cm) x F_rr,i); first cycle a = c = 0.
//   Per cycle "# 900 k a c IP IPr IN INr" (cycle integrals of LL power, return power, LL torque, return torque).  SAVG 0: output identical to local899.
// Audit 899: local897.cpp + SRET (with LL 1): return of the self-reaction power along v_rel, F_s = (-SRET P_LL / |v_rel|^2) v_rel on the relative motion
//   (particle 2 +F_s, 1 -F_s), P_LL = F_rr,1 . u1 + F_rr,2 . u2; net power (1 - SRET) P_LL.  SRET 0: output identical to local897.
// Audit 897 (L1): local895.cpp + RCLK / MAS / KAPR: a second source phase phi_r written into a second local field chi (same grid, kernel, GAM, TAUEX);
//   guidance += KAPR grad Re[chi e^{-i phi_r}].  RCLK 1: d phi_r/dt = (p_rel.r^)(v_rel.r^) (radial action), RCLK 2: (r x p_rel)(r x v_rel)/r^2 (angular action);
//   MAS 1: phi_r -= pi/2 at every radial turning point (sign change of rdot, hysteresis |r - r_last turn| > MTOL).  OMEGA 0 only.  RCLK 0: output identical to local895.
// Audit 888: local887.cpp + E1L / E2L (reference energies of the 882 drag law p2 = (E - E1L) / (E2L - E1L); default -MU/2, -MU/8) + PSUM (sums from TDRAG, "# 888 SUM" line).  Unset: output identical to local887.
// Audit 895: local894.cpp + XRET (MODE 1): adds XRET x the opposite of the mutual 1/c^3 LW force (F1 = -(2/(3c^3)) a2dot, F2 = -(2/(3c^3)) a1dot,
//   adot from the Coulomb force), i.e. time-symmetric mutual fields to order 1/c^3.  XRET 0: output identical to local894.
// Audit 887: local886.cpp + GRET 3 / 4: the account relaxes to zero both ways, 2 GAM E (signed) to radiation (3) or to the particle (4).  GRET 0-2: output identical to local886.
// Audit 886: local885.cpp + EDEB: the guidance clip acts only when the account (E_f, or E_bar under GCYC) is <= -EDEB (885: <= 0).  EDEB 0: output identical to local885.
// Audit 883: local882.cpp + RR=5: drag power P = 4 PFIX a1 a2 for t >= TDRAG, a_n = |c_n|^2 / Z_n, c_m = sum_cells psi e^{-i m theta} dx^2
//   (psi = F e^{-GAM t}), updated every PDT; Z_n = |c_n|^2 of a synthetic pure ring n (radius n^2 / mu, line density g / (1 - e^{-GAM T_n}),
//   T_n = 2 pi n^3 / mu, same kernel and grid, 4096 points).  RR != 5: output identical to local882.  RR=5 adds columns a1 a2.
// Audit 885: local884.cpp + EF0 (initial field account) + GCYC=1 (clip and return judged by E_bar = mean E_f over the last completed
//   cycle instead of the instantaneous E_f; column Ebar).  EF0 0, GCYC 0: output identical to local884.
// Audit 884: local883.cpp + GRET: after TDRAG the field account E_f (GBAL) leaks at 2 GAM E_f (E_f > 0); GRET=1: the leak goes to radiation
//   (column Lret, counted into the photon), GRET=2: back to the particle (drag power P - 2 GAM E_f along v_rel).  GRET=0: output identical to local883.
// Audit 882: local881.cpp + GBAL (field energy account E_f, opened at TDRAG with 0: when E_f <= 0 and the guidance power w = F_g . v_rel > 0,
//   the component of F_g along v_rel is removed; dE_f/dt = -w; decision once per RK4 step) + RR=4 (drag power P = 4 PFIX p1 p2,
//   p2 = (E - E1) / (E2 - E1) clamped to [0, 1], E_n = -mu / (2 n^2), E from the RK4 stage state, for t >= TDRAG).
//   GBAL=0 and RR != 4: output identical to local881.  GBAL=1 adds the column E_f at the end of cycle lines.
// Audit 881: local878.cpp + RR=3: drag F = -P v_rel / |v_rel|^2 on the relative motion with constant power P = PFIX for t >= TDRAG (0 before),
//   no dipole fit.  RR=0: output identical to local878.
// Audit 878: local877.cpp + OMEGA=1 (own frequency = write energy: field = sum of energy bins F_b, a write carries e^{i(phi_w + E_b t_w)} (bin energy),
//   psi = sum_b F_b e^{-i E_b t}), JUMP (TJ, NJ: at t >= TJ the relative orbit is set to the circle a = NJ^2 / mu, MODE 0 only), DIPDT
//   (DIP sampling step, default T0 / 64; with OMEGA=1 the DIP line adds the bin shares), BOX = ceil(A0 (1 + E0) + max(3, 3 W + 1)).
//   OMEGA=0, no JUMP, default DIPDT: output identical to local877.
// Audit 877: local876.cpp + spin phase in MODE 0 (Thomas-BMT from the partner's instantaneous Coulomb E and Biot-Savart B) and RR:
//   RR=1/2: drag on the relative motion F = -P v_rel / |v_rel|^2 (2: +F, 1: -F), P = 2 |d''|^2 / (3 c^3), d'' from a least-squares fit
//   (c0 + 3 harmonics of omega = 2 pi / last cycle) to the last 64 samples of d taken every T0 / 64; RR=1: d = r, RR=2: d = <r>_psi.
//   RR=0 and no spin in MODE 0: output identical to local876.
// Audit 876: local875.cpp + DIP (print only): from t >= DIPT0, in windows of DIPW T0 every DIPP time units, a sample every T0 / 64:
//   '# DIP t X Y rx ry', (X, Y) = sum r |F|^2 / sum |F|^2 over the grid (dipole of the field density), (rx, ry) = r of the particles.
//   DIP=0: output identical to local875; DIP=1: lines without '# DIP' identical to DIP=0.
// Audit 875: local871.cpp + LL (Landau-Lifshitz radiation reaction, non-relativistic first order, from the instantaneous Coulomb force:
//   F_rr,i = tau_i dF_C,i/dt, tau_i = 2 q_i^2 / (3 m_i c^3)) and RCUT (STOP fall when r < RCUT).  LL=0, RCUT=0: output identical to local871.
// Audit 871: local-field prototype (no mode basis, no potential in the field).  Two charges (1: +1, 2: -1), centre-of-mass frame, hbar = e^2 = 1,
// masses in m_e.  Local field psi on a grid in the configuration space of r = x2 - x1 (no propagation, own frequency 0, damping GAM); the source
// at r(t) writes |v_rel| h/(sqrt(2 pi) W) G_W(x - r) e^{i phi_s}; a write reaches the field after TAUEX (+ |x - r_w|/C per cell with WDELAY).
// Source phase: CLOCK 3 (default) d phi/dt = sum p_i.v_i; CLOCK 1 = sum T_i - V (only MODE 0); minus sum m_i Omega_z,i (Thomas-BMT) when MS1/MS2 != 0.
// Guidance: F = KAPPA grad Re[psi(r) e^{-i phi_s}] on the relative motion (particle 2 +F, particle 1 -F).
// MODE 0: non-relativistic, instantaneous Coulomb.  MODE 1: relativistic momenta, Lienard-Wiechert fields of the partner at the retarded time.
// Output: one line per cycle (pericentre if E0 >= 0.1, else angular revolution of r).
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <deque>
#include <complex>
#include <algorithm>
#include <string>
typedef std::complex<double> Cx;
static double envd(const char* k, double d) { const char* v = std::getenv(k); return v ? std::atof(v) : d; }
struct V { double x, y; };
static inline V operator+(V a, V b) { return {a.x + b.x, a.y + b.y}; }
static inline V operator-(V a, V b) { return {a.x - b.x, a.y - b.y}; }
static inline V operator*(double s, V a) { return {s * a.x, s * a.y}; }
static inline double dot(V a, V b) { return a.x * b.x + a.y * b.y; }
static inline double crs(V a, V b) { return a.x * b.y - a.y * b.x; }
static inline double nrm(V a) { return std::sqrt(dot(a, a)); }
struct V3 { double x, y, z; };   // 904
static inline V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static inline V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static inline V3 operator*(double s, V3 a) { return {s * a.x, s * a.y, s * a.z}; }
static inline double dot3(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline V3 cr3(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
struct St { V x1, x2, p1, p2; double phi, phr; V3 e1, e2, nn, S1, S2; };
struct Hist { double t; V x, v, a; };
int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  const int MODE = (int)envd("MODE", 0), CLOCK = (int)envd("CLOCK", 3), WDELAY = (int)envd("WDELAY", 0);
  const double M1 = envd("M1", 1836.15267343), M2 = envd("M2", 1.0), C = envd("C", 10.0), G1 = envd("G1", 5.5856946893), G2 = envd("G2", 2.00231930436);
  const double MS1 = envd("MS1", 0.0), MS2 = envd("MS2", 0.0), N0 = envd("N0", 1.3), E0 = envd("E0", 0.0), TEND = envd("TEND", 3e4), H = envd("H", 0.005);
  const int LL = (int)envd("LL", 0); const double RCUT = envd("RCUT", 0.0);
  const int RR = (int)envd("RR", 0); double Prr = 0; const double PFIX = envd("PFIX", 0.0), TDRAG = envd("TDRAG", 0.0);
  const int GBAL = (int)envd("GBAL", 0); double Ef = envd("EF0", 0.0); bool gclip = false;
  const double EDEB = envd("EDEB", 0.0);   // 886: clip only once the account is below -EDEB (bounded debit)
  const int GCYC = (int)envd("GCYC", 0); double Ebar = 0, EfAcc = 0; bool haveBar = false;   // 885: account judged by its mean over the last cycle
  const int GRET = (int)envd("GRET", 0); double Lret = 0, Pret = 0;   // 884: field account returns 2 GAM E_f (1: to radiation, 2: to the particle)
  const double PDT = envd("PDT", 1.0); double a1h = 0, a2h = 0, Z1 = 1, Z2 = 1, pNext = 0;
  const int OMEGA = (int)envd("OMEGA", 0); const double TJ = envd("TJ", -1.0), NJ = envd("NJ", 1.0); bool jumped = false;
  const int DIP = (int)envd("DIP", 0); const double DIPT0 = envd("DIPT0", 2e4), DIPP = envd("DIPP", 1e4), DIPW = envd("DIPW", 8.0);
  const double W = envd("W", 0.25), DX = envd("DX", 0.05), GAM = envd("GAM", 1e-3), TAUF = envd("TAUF", 0.3);
  const double MT = M1 + M2, MU = M1 * M2 / MT, KAPPA = envd("KAPPA", -0.2 * GAM * GAM / MU);
  const double E1L = envd("E1L", -MU / 2), E2L = envd("E2L", -MU / 8); const int PSUM = (int)envd("PSUM", 0); double WrrTD = 0, WgTD = 0;   // 888
  const int DIAG = (int)envd("DIAG", 0);
  const int EFIX = (int)envd("EFIX", 0), CANON = (int)envd("CANON", 0); const double XRET = envd("XRET", 0.0);
  const int RCLK = (int)envd("RCLK", 0), MAS = (int)envd("MAS", 0); const double KAPR = envd("KAPR", KAPPA);   // 897   // 895   // 894: Darwin term with the Jackson sign in energy(); canonical action (sum q A.v / c) in J_tot and the S3 clock (MODE 1)   // 893: diagnostic columns EJ dJ sEc sEj
  const double A0 = N0 * N0 / MU, T0 = 2 * M_PI * N0 * N0 * N0 / MU, TAUEX = TAUF * T0, BOX = std::ceil(A0 * (1 + E0) + std::max(3.0, 3 * W + 1));
  const double SRET = envd("SRET", 0.0);   // 899
  const int CHIP = (int)envd("CHIP", 0);   // 901
  const int EEV = (int)envd("EEV", 0);   // 915
  const int PSTART = (int)envd("PSTART", 0);   // 918
  const int PCOR = (int)envd("PCOR", 0); double Pc = 0;   // 920
  const double DARW = envd("DARW", 0.0);   // 946
  const int DSEL = (int)envd("DSEL", 0); const double LTH = envd("LTH", 1.0); long NCON = 0, NEV = 0;   // 947
  const double HFC = envd("HFC", 0.0); const int SPS = (int)envd("SPS", 0); bool inS = std::fabs(N0 * std::sqrt(std::max(0.0, 1 - E0 * E0))) < LTH;   // 955
  const int SOQ = (int)envd("SOQ", 0); auto fsoq = [](double Lx) { const double l = std::max(1.0, std::round(std::fabs(Lx) - 0.5)); return (l + 0.5) * (l + 0.5) / (l * (l + 1)); };   // 957
  double fSO = fsoq(N0 * std::sqrt(std::max(0.0, 1 - E0 * E0)));   // 957
  const double SSD = envd("SSD", 0.0), MU1 = G1 * MS1 / (2 * M1 * C), MU2 = -G2 * MS2 / (2 * M2 * C);   // 964: magnetic moments along n (charges +1 / -1)
  const double SS955 = (MS1 * MS2 > 0) ? 0.25 : ((MS1 * MS2 < 0) ? -0.75 : 0.0), DJ955 = (2.0 / 3.0) * G1 * G2 * std::pow(M1 * M2 / (M1 + M2), 2) / (M1 * M2 * C * C);   // 955
  const double ANN = envd("ANN", 0.0), PT962 = (MS1 * MS2 > 0) ? 1.0 : 0.0, DJA962 = 2.0 * std::pow(M1 * M2 / (M1 + M2), 2) / (M1 * M2 * C * C);   // 962
  const int RCOR = (int)envd("RCOR", 0); if (RCOR && !(RCLK && PCOR)) { std::fprintf(stderr, "RCOR needs RCLK and PCOR\n"); return 4; }   // 923
  const int FEM = (int)envd("FEM", 0); double FMacc[26] = {0};   // 921
  const int CHIR = (int)envd("CHIR", 0); double Cb = 0, IR0 = 0, GCH = 0;   // 922
  const int PHD = (int)envd("PHD", 0); double PhAcc = 0, NpAcc = 0, NcAcc = 0, phrStart = 0; Cx Zps = 0, Zch = 0;   // 919
  const int D3 = (int)envd("D3", 0), SOF = (int)envd("SOF", 0); const double TILT = envd("TILT", 0.0) * M_PI / 180;   // 904: quasi-3D, spin-orbit force, spin tilt
  const double KS1 = ((G1 - 1) / (2 * M1 * M1) + G1 / (2 * M1 * M2)) / (C * C), KS2 = ((G2 - 1) / (2 * M2 * M2) + G2 / (2 * M1 * M2)) / (C * C);   // 904: H_SO = sum k_i L.S_i / r^3
  double R3acc = 0;   // 904
  const double KRAMP = envd("KRAMP", 0.0);   // 903: linear ramp of the chi force over KRAMP
  const int WDG = (int)envd("WDG", 0); double WPS = 0, WCH = 0;   // 902: work of the psi and chi forces on the relative motion
  const int SAVG = (int)envd("SAVG", 0); double Sa = 0, Sc = 0; double IA[7] = {0, 0, 0, 0, 0, 0, 0};   // 900: a, c; cycle integrals P_LL P_ret N_LL N_ret v^2 v_phi (r x v)  (+ r below)
  double IR = 0;   // 900
  const double MTOL = envd("MTOL", 1e-4 * A0); if (RCLK && OMEGA) { std::fprintf(stderr, "RCLK needs OMEGA 0\n"); return 4; }   // 897
  const bool spin = (MS1 != 0.0 || MS2 != 0.0), peri = E0 >= 0.1;
  const int NG = (int)std::lround(2 * BOX / DX) + 1;
  const double RCUT9 = envd("RADCUT", 0.0);   // 979
  const int RADANG = (int)envd("RADANG", 0);   // 981
  const int RSUB = (int)envd("RADSUB", 1); const double DXC = DX / RSUB; const int NGC = (NG - 1) * RSUB + 1;   // 977
  if (RSUB < 1 || (RSUB > 1 && WDELAY)) { std::fprintf(stderr, "RADSUB needs >= 1 and WDELAY 0\n"); return 7; }
  const int RADRAD = (int)envd("RADRAD", 0); double Sacc = 0, S0r = 0, Shr = 0, tlw = 0, rdl = 0; bool peri984 = false;   // 984
  const int RADSYM = (int)envd("RADSYM", 0); const int NAS = 72; std::vector<std::vector<int>> rmap;   // 982
  if (RADSYM) { rmap.assign(NAS, std::vector<int>((size_t)NGC * NGC, -1));
    for (int a = 0; a < NAS; ++a) { const double al = 2 * M_PI * a / NAS, c = std::cos(al), sn = std::sin(al);
      for (int i = 0; i < NGC; ++i) for (int j = 0; j < NGC; ++j) { const double x = -BOX + i * DXC, y = -BOX + j * DXC, xs = c * x + sn * y, ys = -sn * x + c * y;
        const int is = (int)std::lround((xs + BOX) / DXC), js = (int)std::lround((ys + BOX) / DXC); if (is >= 0 && js >= 0 && is < NGC && js < NGC) rmap[a][(size_t)i * NGC + j] = is * NGC + js; } } }
  auto proj = [&](const std::vector<Cx>& G, int l) { std::vector<Cx> H(G.size(), Cx(0.0));   // 982: P_l
    for (int a = 0; a < NAS; ++a) { const Cx e = std::exp(Cx(0, l * 2 * M_PI * a / NAS)); const std::vector<int>& m = rmap[a]; for (size_t id = 0; id < G.size(); ++id) if (m[id] >= 0) H[id] += e * G[(size_t)m[id]]; }
    for (Cx& z : H) z /= (double)NAS; return H; };
  std::vector<Cx> FR(RCLK ? (size_t)NG * NG : 0, Cx(0.0));   // 897: chi
  std::vector<Cx> F((size_t)NG * NG, Cx(0.0)); std::vector<std::vector<Cx>> FB; std::vector<double> EB;
  const int RAD = (int)envd("RAD", 0); const double TSEED = envd("TSEED", 3e4), RADS0 = envd("RADS0", 0.3), RDDT = envd("RDDT", 0.5), RDW = envd("RDW", 2000.0);   // 968
  const char* RADOUT = std::getenv("RADOUT"); const char* RADIN = std::getenv("RADIN"); std::vector<Cx> FC(RAD ? (size_t)NGC * NGC : 0, Cx(0.0)), FS; double ES = 0, Elast = 0; bool seeded = false; double rdNext = TSEED - RDW;   // 968: radiating copy, seed
  auto plist = [](const char* e) { std::vector<double> v; if (!e) return v; std::string z(e); size_t a = 0; while (a < z.size()) { size_t b = z.find(',', a); if (b == std::string::npos) b = z.size(); v.push_back(std::atof(z.substr(a, b - a).c_str())); a = b + 1; } return v; };
  const std::vector<double> ROTS = plist(std::getenv("RADROTS")), S0S = plist(std::getenv("RADS0S")); const bool MULTI = RAD && !ROTS.empty() && !S0S.empty(); std::vector<std::vector<Cx>> FSK;   // 969
  const int RADORB = (int)envd("RADORB", 0), RADPM = (int)envd("RADPM", 0); double SPH1 = 0, SPH2 = 0;   // 970: orbital-phase copy, +/- seeds
  const double FACC = envd("FACC", 1.0), DELTA = envd("DELTA", 1e-3), ADW = envd("ADW", 1000.0); double A6 = 0, W6 = 0, E1N = 0, E2N = 0, AD6 = 0; long ND6 = 0; bool half6 = false, adDone = false; double adNext = TSEED;   // 971
  const int P2REL = (int)envd("P2REL", 0), OMACT = (int)envd("OMACT", 0); double EST = 0, OMC = 0, E1R = 0, E2R = 0;   // 972
  const std::vector<double> OUTS = plist(std::getenv("RADOUTS")); size_t kOut = 0;   // 974
  const int RADW = (int)envd("RADW", 0);   // 975
  const double RWC = envd("RADWC", 0.0); if (RWC < 0 || RWC > W) { std::fprintf(stderr, "RADWC must be in (0, W]\n"); return 6; }   // 976
  auto dens = [&](size_t id, double t) { if (!OMEGA) return std::norm(F[id]); Cx z = 0; for (size_t q = 0; q < FB.size(); ++q) z += FB[q][id] * std::exp(Cx(0, -EB[q] * t)); return std::norm(z); };
  const double DIPDT = envd("DIPDT", T0 / 64);
  // kernel offsets sorted by distance
  const int KR = (int)std::ceil(3 * W / DX) + 1; std::vector<std::pair<int, int>> off;
  for (int i = -KR; i <= KR; ++i) for (int j = -KR; j <= KR; ++j) if ((i * i + j * j) * DX * DX <= (3 * W + DX) * (3 * W + DX)) off.push_back({i, j});
  std::sort(off.begin(), off.end(), [](auto a, auto b) { return a.first * a.first + a.second * a.second < b.first * b.first + b.second * b.second; });
  // initial state: relative orbit at pericentre
  const double rp = A0 * (1 - E0), vp = std::sqrt((2 / rp - 1 / A0) / MU);
  V r0 = {rp, 0}, v0 = {0, vp};
  St s; s.x1 = (-M2 / MT) * r0; s.x2 = (M1 / MT) * r0; V v1 = (-M2 / MT) * v0, v2 = (M1 / MT) * v0;
  auto gam = [&](V v) { return MODE ? 1 / std::sqrt(1 - dot(v, v) / (C * C)) : 1.0; };
  s.p1 = (M1 * (PSTART ? 1.0 : gam(v1))) * v1; s.p2 = (M2 * (PSTART ? 1.0 : gam(v2))) * v2; s.phi = 0; s.phr = 0;   // 918
  s.e1 = {1, 0, 0}; s.e2 = {0, 1, 0}; s.nn = {0, 0, 1}; s.S1 = MS1 * V3{std::sin(TILT), 0, std::cos(TILT)}; s.S2 = MS2 * V3{std::sin(TILT), 0, std::cos(TILT)};   // 904
  auto vel = [&](V p, double m) { if (!MODE) return (1 / m) * p; const double g = std::sqrt(1 + dot(p, p) / (m * m * C * C)); return (1 / (g * m)) * p; };
  // history for retarded fields
  const size_t HR = 1 << 17; std::vector<Hist> h1(HR), h2(HR); size_t hn = 0;
  auto hget = [&](std::vector<Hist>& hh, double tr, V& x, V& v, V& a) {
    const size_t n = std::min(hn, HR); const Hist& last = hh[(hn - 1) % HR];
    if (tr >= last.t) { const double d = tr - last.t; x = last.x + d * last.v + (0.5 * d * d) * last.a; v = last.v + d * last.a; a = last.a; return; }
    size_t lo = hn - n, hi = hn - 1;   // absolute indices
    if (tr < hh[lo % HR].t) { std::fprintf(stderr, "history too short\n"); std::exit(2); }
    while (hi - lo > 1) { const size_t m = (lo + hi) / 2; if (hh[m % HR].t <= tr) lo = m; else hi = m; }
    const Hist &A = hh[lo % HR], &B = hh[hi % HR]; const double dt = B.t - A.t, u = (tr - A.t) / dt;
    const double h00 = 2 * u * u * u - 3 * u * u + 1, h10 = u * u * u - 2 * u * u + u, h01 = -2 * u * u * u + 3 * u * u, h11 = u * u * u - u * u;
    x = h00 * A.x + (h10 * dt) * A.v + h01 * B.x + (h11 * dt) * B.v; v = (1 - u) * A.v + u * B.v; a = (1 - u) * A.a + u * B.a; };
  // LW field of particle j (charge q) at point xo, time to
  auto lw = [&](std::vector<Hist>& hh, double q, V xo, double to, V& E, double& Bz) {
    V xj, vj, aj; double tr = to - nrm(xo - hh[(hn - 1) % HR].x) / C;
    for (int it = 0; it < 60; ++it) { hget(hh, tr, xj, vj, aj); const double tn = to - nrm(xo - xj) / C; if (std::fabs(tn - tr) < 1e-14) { tr = tn; break; } tr = tn; }
    hget(hh, tr, xj, vj, aj);
    const V Rv = xo - xj; const double R = nrm(Rv); const V n = (1 / R) * Rv, b = (1 / C) * vj, bd = (1 / C) * aj;
    const double k = 1 - dot(n, b), k3 = k * k * k; const V nb = n - b;
    // n x (nb x bd) = nb (n.bd) - bd (n.nb)
    const V acc = dot(n, bd) * nb - dot(n, nb) * bd;
    E = (q * (1 - dot(b, b)) / (k3 * R * R)) * nb + (q / (C * k3 * R)) * acc;   // (q/c) n x ((n - b) x bdot), bdot = a/c
    Bz = crs(n, E); };
  // field sampling: Catmull-Rom value and gradient of Re[psi e^{-i phi}] (stored psi' = psi e^{GAM t})
  auto cr = [](double t, double w[4], double d[4]) {
    const double t2 = t * t, t3 = t2 * t;
    w[0] = (-t3 + 2 * t2 - t) / 2; w[1] = (3 * t3 - 5 * t2 + 2) / 2; w[2] = (-3 * t3 + 4 * t2 + t) / 2; w[3] = (t3 - t2) / 2;
    d[0] = (-3 * t2 + 4 * t - 1) / 2; d[1] = (9 * t2 - 10 * t) / 2; d[2] = (-9 * t2 + 8 * t + 1) / 2; d[3] = (3 * t2 - 2 * t) / 2; };
  auto sample = [&](V r, double phi, double t, double& val, V& grad, double& amp) {
    const double gx = (r.x + BOX) / DX, gy = (r.y + BOX) / DX; const int ix = (int)std::floor(gx), iy = (int)std::floor(gy);
    val = 0; grad = {0, 0}; amp = 0; if (ix < 1 || iy < 1 || ix + 2 >= NG || iy + 2 >= NG) return;
    double wx[4], dx[4], wy[4], dy[4]; cr(gx - ix, wx, dx); cr(gy - iy, wy, dy);
    Cx f = 0, fx = 0, fy = 0;
    Cx eb[64]; const size_t nb = std::min<size_t>(FB.size(), 64); if (OMEGA) for (size_t q = 0; q < nb; ++q) eb[q] = std::exp(Cx(0, -EB[q] * t));
    for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) { const size_t id = (size_t)(ix - 1 + a) * NG + (iy - 1 + b); Cx z;
      if (OMEGA) { z = 0; for (size_t q = 0; q < nb; ++q) z += FB[q][id] * eb[q]; } else z = F[id];
      f += wx[a] * wy[b] * z; fx += dx[a] * wy[b] * z; fy += wx[a] * dy[b] * z; }
    const Cx ph = std::exp(Cx(-GAM * t, -phi)); val = (f * ph).real(); grad = {(fx * ph).real() / DX, (fy * ph).real() / DX}; amp = std::abs(f) * std::exp(-GAM * t); };
  auto sampleR = [&](V r, double phi, double t, V& grad) {   // 897: gradient of Re[chi e^{-i phi_r}]
    const double gx = (r.x + BOX) / DX, gy = (r.y + BOX) / DX; const int ix = (int)std::floor(gx), iy = (int)std::floor(gy);
    grad = {0, 0}; if (ix < 1 || iy < 1 || ix + 2 >= NG || iy + 2 >= NG) return;
    double wx[4], dx[4], wy[4], dy[4]; cr(gx - ix, wx, dx); cr(gy - iy, wy, dy); Cx fx = 0, fy = 0;
    for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) { const Cx z = FR[(size_t)(ix - 1 + a) * NG + (iy - 1 + b)]; fx += dx[a] * wy[b] * z; fy += wx[a] * dy[b] * z; }
    const Cx ph = std::exp(Cx(-GAM * t, -phi)); grad = {(fx * ph).real() / DX, (fy * ph).real() / DX}; };
  auto zAt = [&](const std::vector<Cx>& FF, V r, double phi, double t) {   // 919: field value times e^{-i phi} (Catmull-Rom, as sample)
    const double gx = (r.x + BOX) / DX, gy = (r.y + BOX) / DX; const int ix = (int)std::floor(gx), iy = (int)std::floor(gy);
    if (ix < 1 || iy < 1 || ix + 2 >= NG || iy + 2 >= NG) return Cx(0.0); double wx[4], dx[4], wy[4], dy[4]; cr(gx - ix, wx, dx); cr(gy - iy, wy, dy); Cx f = 0;
    for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) f += wx[a] * wy[b] * FF[(size_t)(ix - 1 + a) * NG + (iy - 1 + b)];
    return f * std::exp(Cx(-GAM * t, -phi)); };
  // derivatives
  struct D { V dx1, dx2, dp1, dp2; double dphi, om1, om2, act, wg, wrr, dphr; double sv[7], srr; double wps, wch; double nps, nch; double fm[26]; double ir0, gch; V3 de1, de2, dnn, dS1, dS2; };   // 900: sv = P_LL P_ret N_LL N_ret v^2 v_phi (r x v), srr = r
  double tcur = 0;
  auto deriv = [&](const St& q, double t) {
    D d; V u1 = vel(q.p1, M1), u2 = vel(q.p2, M2); d.dx1 = u1; d.dx2 = u2; d.de1 = d.de2 = d.dnn = d.dS1 = d.dS2 = V3{0, 0, 0}; d.om1 = d.om2 = 0; d.wg = d.wrr = 0; d.dphr = 0; for (double& z : d.sv) z = 0; d.srr = 0; d.wps = d.wch = 0; d.nps = d.nch = 0; for (double& z : d.fm) z = 0; d.ir0 = d.gch = 0;
    const V r = q.x2 - q.x1; const double rr = nrm(r);
    V3 KK = {0, 0, 0}; double Kn = 0;   // 904: K = sum k_i S_i, K_n = K . n; SOF: in-plane velocity term w = (K_n / r^3) n x r
    if (D3 && SOF && spin) { KK = KS1 * q.S1 + KS2 * q.S2; Kn = dot3(KK, q.nn); const double r3 = rr * rr * rr; const V w = (Kn / r3) * V{-r.y, r.x};
      if (SOF == 1) { u2 = u2 + (M1 / MT) * w; u1 = u1 - (M2 / MT) * w; d.dx1 = u1; d.dx2 = u2; } }   // 961: SOF 2 without the in-plane velocity term
    V F1, F2; double E1x = 0, E1y = 0, B1 = 0, E2x = 0, E2y = 0, B2 = 0;
    if (!MODE) { F2 = (-1 / (rr * rr * rr)) * r; F1 = (-1.0) * F2;
      if (spin) { const double r3 = rr * rr * rr; E1x = r.x / r3; E1y = r.y / r3; E2x = E1x; E2y = E1y;   // E at 1 from 2 (-1), at 2 from 1 (+1): both r / r^3
        B1 = (-1 / C) * crs(u2, (-1.0) * r) / r3; B2 = (1 / C) * crs(u1, r) / r3; } }
    else { V E1, E2; lw(h2, -1.0, q.x1, t, E1, B1); lw(h1, +1.0, q.x2, t, E2, B2);   // field at 1 from 2 (charge -1) and at 2 from 1 (+1)
      F1 = (+1.0) * (E1 + (1 / C) * V{u1.y * B1, -u1.x * B1}); F2 = (-1.0) * (E2 + (1 / C) * V{u2.y * B2, -u2.x * B2});
      E1x = E1.x; E1y = E1.y; E2x = E2.x; E2y = E2.y; }
    const V nhf = (1 / rr) * r;   // 921
    auto fem = [&](int c, V Fa, V Fb) { d.fm[3 * c] += dot(Fa, u1) + dot(Fb, u2); d.fm[3 * c + 1] += crs(q.x1, Fa) + crs(q.x2, Fb); d.fm[3 * c + 2] += dot((1 / MT) * (M1 * Fb - M2 * Fa), nhf); };   // 921
    if (FEM && MODE) { fem(0, V{E1x, E1y}, (-1.0) * V{E2x, E2y}); fem(1, (1 / C) * V{u1.y * B1, -u1.x * B1}, (-1 / C) * V{u2.y * B2, -u2.x * B2}); }   // 921
    double val, amp; V g; sample(r, q.phi, t, val, g, amp); V Fg = KAPPA * g; if (WDG) d.wps = dot(Fg, u2 - u1);   // 902
    d.nps = crs(r, Fg);   // 919
    if (FEM) fem(5, (-1.0) * Fg, Fg);   // 921
    if (RCLK) { V gr; sampleR(r, q.phr, t, gr); const V vr = u2 - u1; V Fc = (KRAMP > 0 ? KAPR * std::min(1.0, t / KRAMP) : KAPR) * gr;   // 897
      if (CHIP) { const double v2r = dot(vr, vr); if (v2r > 0) Fc = Fc - (dot(Fc, vr) / v2r) * vr; }   // 901: power-free chi
      if (CHIR) { const double v2r = dot(vr, vr); const V nh = (1 / rr) * r; d.ir0 = dot(Fc, nh);   // 922: return of the cycle-mean radial impulse
        if (v2r > 0) { const V e = nh - (dot(nh, vr) / v2r) * vr; d.gch = dot(e, nh); Fc = Fc - Cb * e; } }
      if (WDG) d.wch = dot(Fc, vr);   // 902
      d.nch = crs(r, Fc);   // 919
      if (FEM) fem(6, (-1.0) * Fc, Fc);   // 921
      Fg = Fg + Fc; const V nh = (1 / rr) * r, pr = (1 / MT) * (M1 * q.p2 - M2 * q.p1);
      d.dphr = RCLK == 1 ? dot(pr, nh) * dot(vr, nh) : crs(r, pr) * crs(r, vr) / (rr * rr); }
    if (GBAL && gclip) { const V vr = u2 - u1; const double w = dot(Fg, vr), v2r = dot(vr, vr); if (w > 0 && v2r > 0) Fg = Fg - (w / v2r) * vr; }
    double Pd = Prr;
    if (RR == 6) { Pd = 0; if (adDone && t >= TSEED + ADW) { const double Eq = 0.5 * M1 * dot(u1, u1) + 0.5 * M2 * dot(u2, u2) - 1 / rr;   // 971: Crisp-Jaynes power with A_dyn from the copy
        const double p2 = P2REL ? std::min(1.0, std::max(0.0, (EST - E1R) / (E2R - E1R))) : std::min(1.0, std::max(0.0, (Eq - E1N) / (E2N - E1N))), p1 = std::max(1 - p2, DELTA); Pd = FACC * W6 * A6 * p1 * p2; } }   // 972: P2REL
    if (RR == 4) { Pd = 0; if (t >= TDRAG) { const double Eq = 0.5 * M1 * dot(u1, u1) + 0.5 * M2 * dot(u2, u2) - 1 / rr, E1 = E1L, E2 = E2L;
        const double p2 = std::min(1.0, std::max(0.0, (Eq - E1) / (E2 - E1))); Pd = 4 * PFIX * (1 - p2) * p2; } }
    Pd -= Pret;
    if (MODE && XRET != 0) { const V vr = u2 - u1; const double r3 = rr * rr * rr, r5 = r3 * rr * rr;   // 895: return of the mutual 1/c^3 LW term
      const V dF2 = (-1.0) * ((1 / r3) * vr - (3 * dot(r, vr) / r5) * r); const double c3 = C * C * C;
      F1 = F1 + (XRET * 2 / (3 * M2 * c3)) * dF2; F2 = F2 - (XRET * 2 / (3 * M1 * c3)) * dF2;
      if (FEM) fem(2, (XRET * 2 / (3 * M2 * c3)) * dF2, (-XRET * 2 / (3 * M1 * c3)) * dF2); }   // 921
    d.dp1 = F1 - Fg; d.dp2 = F2 + Fg;
    if (RR == 6) { const V vr = u2 - u1; const double Eq = 0.5 * M1 * dot(u1, u1) + 0.5 * M2 * dot(u2, u2) - 1 / rr, Om = (OMACT && OMC > 0) ? OMC : ((Eq < 0) ? std::pow(-2 * Eq, 1.5) / std::sqrt(MU) : 0.0);   // 971 DOPISEK: J_r-conserving torque; 972: OMACT
      const double N = (Om > 0) ? -Pd / Om : 0.0; const V Fd = (N / (rr * rr)) * V{-r.y, r.x};
      d.dp1 = d.dp1 - Fd; d.dp2 = d.dp2 + Fd; d.wg = dot(Fg, vr); d.wrr = dot(Fd, vr); }
    else if (RR) { const V vr = u2 - u1; const double v2r = dot(vr, vr); const V Fd = (v2r > 0 ? -Pd / v2r : 0.0) * vr;
      d.dp1 = d.dp1 - Fd; d.dp2 = d.dp2 + Fd; d.wg = dot(Fg, vr); d.wrr = dot(Fd, vr); }
    else if (GBAL) d.wg = dot(Fg, u2 - u1);
    if (LL) { const V vr = u2 - u1; const double r3 = rr * rr * rr, r5 = r3 * rr * rr;   // dF2/dt for F2 = -r / r^3; F1 = -F2
      const V dF2 = (-1.0) * ((1 / r3) * vr - (3 * dot(r, vr) / r5) * r); const double ta1 = 2 / (3 * M1 * C * C * C), ta2 = 2 / (3 * M2 * C * C * C);
      const V Fr1 = (-ta1) * dF2, Fr2 = ta2 * dF2; d.dp1 = d.dp1 + Fr1; d.dp2 = d.dp2 + Fr2; if (FEM) fem(3, Fr1, Fr2);   // 921
     
      d.wg = dot(Fg, vr); d.wrr = dot(Fr1, u1) + dot(Fr2, u2);
      if (SRET != 0 && !SAVG) { const double v2r = dot(vr, vr); if (v2r > 0) { const V Fs = (-SRET * d.wrr / v2r) * vr; d.dp1 = d.dp1 - Fs; d.dp2 = d.dp2 + Fs; if (FEM) fem(4, (-1.0) * Fs, Fs); } }   // 899   // 921
      if (SAVG) { const V X = (1 / MT) * (M1 * q.x1 + M2 * q.x2), ph = (1 / rr) * V{-r.y, r.x}; const V Fs = Sa * vr + Sc * ph;   // 900
        d.dp1 = d.dp1 - Fs; d.dp2 = d.dp2 + Fs; if (FEM) fem(4, (-1.0) * Fs, Fs);   // 921
        d.sv[0] = d.wrr; d.sv[1] = dot(Fs, vr); d.sv[2] = crs(q.x1 - X, Fr1) + crs(q.x2 - X, Fr2); d.sv[3] = crs(r, Fs);
        d.sv[4] = dot(vr, vr); d.sv[5] = dot(vr, ph); d.sv[6] = crs(r, vr); d.srr = rr; } }
    if (FEM) { const V prl = (1 / MT) * (M1 * q.p2 - M2 * q.p1); const double r3 = rr * rr * rr, Ln = crs(r, prl), Kz = KS1 * MS1 + KS2 * MS2;   // 921: spin-orbit, print only
      if (spin && !D3) { const V Fo = (3 * Ln * Kz / (r3 * rr * rr)) * r + (Kz / r3) * V{-prl.y, prl.x}; fem(7, (-1.0) * Fo, Fo); d.fm[25] = Kz * Ln / r3; }
      d.fm[24] = (crs(q.x1, u1) - crs(q.x2, u2)) / (2 * C); }
    d.act = dot(q.p1, u1) + dot(q.p2, u2);
    if (MODE && CANON) { const V n = (1 / rr) * r; d.act -= (1 / (C * C * rr)) * (dot(u1, u2) + dot(u1, n) * dot(u2, n)); }   // 894: + 2 L_D
    if (CLOCK == 3) d.dphi = d.act;
    else d.dphi = 0.5 * M1 * dot(u1, u1) + 0.5 * M2 * dot(u2, u2) + 1 / rr;
    if (PCOR) { const V nh = (1 / rr) * r, prl = (1 / MT) * (M1 * q.p2 - M2 * q.p1), vrl = u2 - u1; d.dphi += Pc * dot(prl, nh) * dot(vrl, nh); }   // 920
    if (RCOR) d.dphr -= Pc * d.dphi;   // 923
    if (D3 && spin) {   // 904: Thomas-BMT with 3D vectors; spin vectors precess, clock -= S . Omega; frame turns with omega_perp; SOF force in the plane
      const double r3 = rr * rr * rr; auto m3 = [&](V a) { return a.x * q.e1 + a.y * q.e2; };
      const V3 R3 = m3(r), X1 = m3(q.x1), X2 = m3(q.x2); const V3 wp = SOF ? (1 / r3) * (KK - Kn * q.nn) : V3{0, 0, 0};
      const V3 U1 = m3(u1) + cr3(wp, X1), U2 = m3(u2) + cr3(wp, X2), EE = (1 / r3) * R3, Bv1 = (1 / (C * r3)) * cr3(U2, R3), Bv2 = (1 / (C * r3)) * cr3(U1, R3);
      auto om3 = [&](double qq, double m, double g2, V3 u, V3 B) { const double b2 = dot3(u, u) / (C * C), ga = 1 / std::sqrt(1 - b2);
        const V3 bxE = (1 / C) * cr3(u, EE); return (-(qq / (m * C))) * ((g2 / 2 - 1 + 1 / ga) * B - (g2 / 2 - ga / (ga + 1)) * bxE); };
      const V3 O1 = om3(+1.0, M1, G1, U1, Bv1), O2 = om3(-1.0, M2, G2, U2, Bv2);
      d.om1 = dot3(O1, q.nn); d.om2 = dot3(O2, q.nn); { const double fac = (SPS && inS) ? 0.0 : ((SOQ && !inS) ? fSO : 1.0); d.dphi -= fac * (dot3(q.S1, O1) + dot3(q.S2, O2)); }   // 965: SPS / SOQ in D3
      if (SSD != 0 && !inS) { const V3 Rh = (1 / rr) * R3, m1v = (G1 / (2 * M1 * C)) * q.S1, m2v = (-G2 / (2 * M2 * C)) * q.S2;   // 965: 3D partner dipole field
        const V3 Bd1 = (1 / r3) * (3 * dot3(m2v, Rh) * Rh - m2v), Bd2 = (1 / r3) * (3 * dot3(m1v, Rh) * Rh - m1v);
        auto omd = [&](double qq, double m, double g2, V3 u, V3 B) { const double ga = 1 / std::sqrt(1 - dot3(u, u) / (C * C)); return (-(qq / (m * C)) * (g2 / 2 - 1 + 1 / ga)) * B; };
        d.dphi -= SSD * 0.5 * (SOQ ? fSO : 1.0) * (dot3(q.S1, omd(+1.0, M1, G1, U1, Bd1)) + dot3(q.S2, omd(-1.0, M2, G2, U2, Bd2))); }
      d.dS1 = cr3(O1, q.S1); d.dS2 = cr3(O2, q.S2); d.de1 = cr3(wp, q.e1); d.de2 = cr3(wp, q.e2); d.dnn = cr3(wp, q.nn);
      if (SOF == 1) { const V pr = (1 / MT) * (M1 * q.p2 - M2 * q.p1); const double Ln = crs(r, pr);   // 961: SOF 2 without the in-plane force
        const V Fs = (3 * Ln * Kn / (r3 * rr * rr)) * r + (Kn / r3) * V{-pr.y, pr.x}; d.dp2 = d.dp2 + Fs; d.dp1 = d.dp1 - Fs; } }
    else if (spin) {   // Thomas-BMT about z: Omega = -(q/(m c)) [ (g/2 - 1 + 1/gamma) B - (g/2 - gamma/(gamma+1)) (beta x E) ]
      auto om = [&](double qq, double m, double g2, V u, double Ex, double Ey, double Bz) { const double b2 = dot(u, u) / (C * C), ga = 1 / std::sqrt(1 - b2);
        const double bxE = (u.x * Ey - u.y * Ex) / C; return -(qq / (m * C)) * ((g2 / 2 - 1 + 1 / ga) * Bz - (g2 / 2 - ga / (ga + 1)) * bxE); };
      d.om1 = om(+1.0, M1, G1, u1, E1x, E1y, B1); d.om2 = om(-1.0, M2, G2, u2, E2x, E2y, B2); if (!(SPS && inS)) d.dphi -= ((SOQ && !inS) ? fSO : 1.0) * (MS1 * d.om1 + MS2 * d.om2);   // 955: SPS; 957: SOQ
      if (SSD != 0 && !inS) { const double r3 = rr * rr * rr; const double od1 = om(+1.0, M1, G1, u1, 0.0, 0.0, -MU2 / r3), od2 = om(-1.0, M2, G2, u2, 0.0, 0.0, -MU1 / r3);   // 964: partner dipole field
        d.dphi -= SSD * 0.5 * (SOQ ? fSO : 1.0) * (MS1 * od1 + MS2 * od2); } }   // 964: mutual energy counted once
    return d; };
  auto acc_of = [&](V p, V dp, double m) { if (!MODE) return (1 / m) * dp; const V u = vel(p, m); const double g = 1 / std::sqrt(1 - dot(u, u) / (C * C));
    return (1 / (g * m)) * (dp - (dot(dp, u) / (C * C)) * u); };
  auto push_hist = [&](const St& q, double t) { const D d = deriv(q, t);
    h1[hn % HR] = {t, q.x1, vel(q.p1, M1), acc_of(q.p1, d.dp1, M1)}; h2[hn % HR] = {t, q.x2, vel(q.p2, M2), acc_of(q.p2, d.dp2, M2)}; ++hn; };
  // seed history (static past: uniform motion backwards is not available; seed with constant state over a long past)
  if (MODE) {   // seed the past with the exact non-relativistic Kepler orbit (pericentre at t = 0)
    const double nm = std::sqrt(1 / (MU * A0 * A0 * A0)), tw = 2 * BOX / C + 1.0, sq = std::sqrt(1 - E0 * E0);
    for (double tp = -tw; tp < -1e-12; tp += 0.01) { double M = nm * tp, u = M; for (int it = 0; it < 80; ++it) u -= (u - E0 * std::sin(u) - M) / (1 - E0 * std::cos(u));
      const double ud = nm / (1 - E0 * std::cos(u)); const V r = {A0 * (std::cos(u) - E0), A0 * sq * std::sin(u)}, v = {-A0 * std::sin(u) * ud, A0 * sq * std::cos(u) * ud};
      const double rr = nrm(r); const V a = (-1 / (MU * rr * rr * rr)) * r;
      h1[hn % HR] = {tp, (-M2 / MT) * r, (-M2 / MT) * v, (-M2 / MT) * a}; h2[hn % HR] = {tp, (M1 / MT) * r, (M1 / MT) * v, (M1 / MT) * a}; ++hn; } }
  push_hist(s, 0.0);
  // writes FIFO
  struct Wr { V r; double phi, t, w; size_t k; int b; double E, phr, pc, ar; };   // 984: ar = radial amplitude   // 970: pc = copy phase
  std::deque<Wr> fifo; const double gnorm = 1 / (std::sqrt(2 * M_PI) * W);
  std::vector<Cx> eth((size_t)NG * NG, Cx(0.0));   // e^{-i theta} per cell (0 at the origin)
  for (int i = 0; i < NG; ++i) for (int j = 0; j < NG; ++j) { const double cx = -BOX + i * DX, cy = -BOX + j * DX, rc = std::hypot(cx, cy);
      if (rc > 1e-12) eth[(size_t)i * NG + j] = Cx(cx / rc, -cy / rc); }
  auto harm = [&](const std::vector<Cx>& G, double sc, Cx& c1, Cx& c2) { c1 = c2 = 0;
    for (size_t id = 0; id < G.size(); ++id) { const Cx e = eth[id]; c1 += G[id] * e; c2 += G[id] * e * e; } c1 *= sc * DX * DX; c2 *= sc * DX * DX; };
  if (RR == 5) { for (int nn = 1; nn <= 2; ++nn) { const double an = nn * nn / MU, Tn = 2 * M_PI * nn * nn * nn / MU, lam = gnorm / (1 - std::exp(-GAM * Tn));
      std::vector<Cx> G((size_t)NG * NG, Cx(0.0)); const int NP = 4096; const double ds = 2 * M_PI * an / NP;
      for (int k = 0; k < NP; ++k) { const double th = 2 * M_PI * k / NP, px = an * std::cos(th), py = an * std::sin(th); const Cx e = std::exp(Cx(0, nn * th));
        for (int i = 0; i < NG; ++i) { const double ddx = -BOX + i * DX - px; if (ddx * ddx > 9 * W * W) continue;
          for (int j = 0; j < NG; ++j) { const double ddy = -BOX + j * DX - py, d2 = ddx * ddx + ddy * ddy; if (d2 <= 9 * W * W) G[(size_t)i * NG + j] += (lam * ds * std::exp(-d2 / (2 * W * W))) * e; } } }
      Cx c1, c2; harm(G, 1.0, c1, c2); if (nn == 1) Z1 = std::norm(c1); else Z2 = std::norm(c2); } }
  auto deposit = [&](double t) {
    for (auto it = fifo.begin(); it != fifo.end();) {
      if (t < it->t + TAUEX) break;
      const int i0 = (int)std::lround((it->r.x + BOX) / DX), j0 = (int)std::lround((it->r.y + BOX) / DX); const Cx e = OMEGA ? std::exp(Cx(0, it->phi + EB[it->b] * it->t)) : std::exp(Cx(0, it->phi)); std::vector<Cx>& FT = OMEGA ? FB[it->b] : F; const Cx er = RCLK ? std::exp(Cx(0, it->phr)) : Cx(0.0);   // 897
      const Cx ec = RAD ? (RADRAD ? it->ar : 1.0) * std::exp(Cx(0, (RADW || RADANG) ? it->pc : it->pc + it->E * it->t)) : Cx(0.0);   // 984
      if (RAD && RSUB > 1 && it->k == 0) { const double wce = RWC > 0 ? RWC : W, tarc = it->t + TAUEX, wc0 = it->w * (W / wce) * std::exp(GAM * tarc); const double rc2 = RCUT9 > 0 ? RCUT9 * RCUT9 * wce * wce : std::min(25 * wce * wce, 9 * W * W);   // 979: RADCUT
        const int KC = (int)std::ceil(std::sqrt(rc2) / DXC) + 1;   // 977: copy on its own grid
        const int ic = (int)std::lround((it->r.x + BOX) / DXC), jc = (int)std::lround((it->r.y + BOX) / DXC);
        for (int a = -KC; a <= KC; ++a) { const int i = ic + a; if (i < 0 || i >= NGC) continue; const double ddx = -BOX + i * DXC - it->r.x;
          for (int b = -KC; b <= KC; ++b) { const int j = jc + b; if (j < 0 || j >= NGC) continue; const double ddy = -BOX + j * DXC - it->r.y, d2 = ddx * ddx + ddy * ddy;
            if (d2 <= rc2) FC[(size_t)i * NGC + j] += (wc0 * std::exp(-d2 / (2 * wce * wce))) * ec; } } }   // 975: RADW   // 970: pc (= phi unless RADORB)   // 968: copy write carries the own frequency e^{i (phi_w + E_w t_w)}
      while (it->k < off.size()) { const int i = i0 + off[it->k].first, j = j0 + off[it->k].second;
        const double cx = -BOX + i * DX, cy = -BOX + j * DX, ddx = cx - it->r.x, ddy = cy - it->r.y, d2 = ddx * ddx + ddy * ddy;
        const double tarr = it->t + TAUEX + (WDELAY ? std::sqrt(d2) / C : 0.0); if (tarr > t) break;
        if (d2 <= 9 * W * W && i >= 0 && j >= 0 && i < NG && j < NG) { const double wq = it->w * std::exp(-d2 / (2 * W * W) + GAM * tarr); FT[(size_t)i * NG + j] += wq * e;
          if (RCLK) FR[(size_t)i * NG + j] += wq * er; if (RAD && RSUB == 1) FC[(size_t)i * NG + j] += (RWC > 0 ? it->w * (W / RWC) * std::exp(-d2 / (2 * RWC * RWC) + GAM * tarr) : wq) * ec; }   // 976: RADWC
        ++it->k; }
      if (it->k >= off.size()) it = fifo.erase(it); else ++it; } };
  std::printf("# 871 MODE %d CLOCK %d WDELAY %d M1 %.8f M2 %.8f C %.3f G1 %.10f G2 %.11f MS1 %+.1f MS2 %+.1f N0 %.4f E0 %.3f KAPPA %.6e GAM %.2e W %.3f DX %.3f TAUEX %.4f BOX %.1f TEND %.0f H %.4f\n",
              MODE, CLOCK, WDELAY, M1, M2, C, G1, G2, MS1, MS2, N0, E0, KAPPA, GAM, W, DX, TAUEX, BOX, TEND, H);
  if (LL || RCUT > 0) std::printf("# 875 LL %d RCUT %.4f\n", LL, RCUT);
  if (RR) std::printf("# 877 RR %d\n", RR);
  if (RR == 3) std::printf("# 881 PFIX %.6e TDRAG %.1f\n", PFIX, TDRAG);
  if (RR == 5) std::printf("# 883 Z1 %.10e Z2 %.10e PDT %.3f\n", Z1, Z2, PDT);
  if (RR == 4 || GBAL) std::printf("# 882 RR %d GBAL %d PFIX %.6e TDRAG %.1f TJ %.1f NJ %.6f\n", RR, GBAL, PFIX, TDRAG, TJ, NJ);
  double rrNext = 0, rrT = T0, tLastCyc = 0; std::vector<double> rbt, rbx, rby;
  if (DIP) std::printf("# 876 DIPT0 %.1f DIPP %.1f DIPW %.2f\n", DIPT0, DIPP, DIPW);
  double dipW0 = DIPT0, dipNext = DIPT0;
  if (GRET) std::printf("# 884 GRET %d\n", GRET);
  if (GCYC || envd("EF0", 0.0) != 0) std::printf("# 885 EF0 %.6e GCYC %d\n", envd("EF0", 0.0), GCYC);
  if (EDEB != 0) std::printf("# 886 EDEB %.6e\n", EDEB);
  std::printf("# k t J_tot A L dtheta-2pi E Phi1 Phi2 rmin rmax Rread amp%s%s%s%s%s%s%s%s%s%s%s%s%s\n", (LL || RR) ? " Wg Wrr" : "", GBAL ? " Ef" : "", RR == 5 ? " a1 a2" : "", GRET ? " Lret" : "", GCYC ? " Ebar" : "", DIAG ? " EJ dJ sEc sEj" : "", RCLK ? " Jr nT phr" : "", WDG ? " E12 Wps Wch" : "", D3 ? " nx ny nz S1x S1y S1z S2x S2y S2z Ln EH r3m" : "", EEV ? " Eev Eev1" : "", PHD ? " dps dpr thps cps thch cch Nps Nch" : "", FEM ? " WE NE IE WB NB IB WX NX IX WL NL IL WS NS IS Wp Np Ip Wc Nc Ic Wo No Io muL hso Lev Kev" : "", CHIR ? " Cb Ir0" : "");   // 919: header   // 921   // 922
  // cycle bookkeeping
  auto energy = [&](const St& q) { const V u1 = vel(q.p1, M1), u2 = vel(q.p2, M2), r = q.x2 - q.x1; const double rr = nrm(r);
    if (!MODE) return 0.5 * M1 * dot(u1, u1) + 0.5 * M2 * dot(u2, u2) - 1 / rr;
    const double g1 = 1 / std::sqrt(1 - dot(u1, u1) / (C * C)), g2 = 1 / std::sqrt(1 - dot(u2, u2) / (C * C)); const V n = (1 / rr) * r;
    return (g1 - 1) * M1 * C * C + (g2 - 1) * M2 * C * C - 1 / rr + ((EFIX ? -1.0 : 1.0) / (2 * C * C * rr)) * (dot(u1, u2) + dot(u1, n) * dot(u2, n)); };
  auto tdar = [&](const St& q) { if (!MODE) return 0.0; const V u1 = vel(q.p1, M1), u2 = vel(q.p2, M2), r = q.x2 - q.x1; const double rr = nrm(r); const V n = (1 / rr) * r;
    return (1 / (2 * C * C * rr)) * (dot(u1, u2) + dot(u1, n) * dot(u2, n)); };   // 893: Darwin term as written in energy(); Jackson: E_J = energy - 2 tdar, sum q A.v / c = 2 L_D = -2 tdar
  auto angmom = [&](const St& q) { return crs(q.x1, q.p1) + crs(q.x2, q.p2); };
  double Wg = 0, Wr = 0; double Aacc = 0, P1 = 0, P2 = 0, Lacc = 0, Tacc = 0, rmin = 1e300, rmax = 0, rdlast = 0, Racc = 0, ampacc = 0; int kcyc = 0;
  double thUnw = 0, thPrev = std::atan2((s.x2 - s.x1).y, (s.x2 - s.x1).x), thCycStart = 0; double rpp = -1, rp1 = -1; St sp1 = s; double tp1 = 0;
  (void)rdlast;
  double t = 0; long step = 0; double Dacc = 0, EcMin = 1e300, EcMax = -1e300, EjMin = 1e300, EjMax = -1e300, tdPrev = tdar(s);
  if (DIAG) std::printf("# 893 DIAG %d\n", DIAG);
  if (EFIX || CANON) std::printf("# 894 EFIX %d CANON %d\n", EFIX, CANON);
  if (XRET != 0) std::printf("# 895 XRET %.3f\n", XRET);
  if (SRET != 0) std::printf("# 899 SRET %.3f\n", SRET);
  if (SAVG) std::printf("# 900 SAVG %d\n", SAVG);
  if (CHIP) std::printf("# 901 CHIP %d\n", CHIP);
  if (PSTART) std::printf("# 918 PSTART %d\n", PSTART);   // 918
  if (PCOR) std::printf("# 920 PCOR %d\n", PCOR);   // 920
  if (RCOR) std::printf("# 923 RCOR %d\n", RCOR);   // 923
  if (DARW != 0) std::printf("# 946 DARW %.3f\n", DARW);   // 946
  if (DSEL != 0) std::printf("# 947 DSEL %d LTH %.3f\n", DSEL, LTH);   // 947
  if (HFC != 0) std::printf("# 955 HFC %.3f SS %+.2f dJ %.9e\n", HFC, SS955, DJ955 * SS955);   // 955
  if (SPS != 0) std::printf("# 955 SPS %d inS0 %d\n", SPS, (int)inS);   // 955
  if (ANN != 0) std::printf("# 962 ANN %.3f PT %.0f dJa %.9e\n", ANN, PT962, DJA962 * PT962);   // 962
  if (SOQ != 0 || SSD != 0) std::printf("# 964 SOQ %d SSD %.3f inS0 %d f0 %.12f mu1 %.9e mu2 %.9e\n", SOQ, SSD, (int)inS, fSO, MU1, MU2);   // 964
  if (FEM) std::printf("# 921 FEM %d\n", FEM);   // 921
  if (CHIR) std::printf("# 922 CHIR %d\n", CHIR);   // 922
  if (KRAMP > 0) std::printf("# 903 KRAMP %.1f\n", KRAMP);
  if (D3) std::printf("# 904 D3 %d SOF %d TILT %.4f k1 %.9e k2 %.9e\n", D3, SOF, TILT * 180 / M_PI, KS1, KS2);
  if (WDG) std::printf("# 902 WDG %d E0 %.12e\n", WDG, energy(s));
  if (RCLK) std::printf("# 897 RCLK %d MAS %d KAPR %.6e MTOL %.3e\n", RCLK, MAS, KAPR, MTOL);
  int mSg = 1, nTc = 0; double rTurn = rp, ArAcc = 0;   // 897: radial turning points, radial-clock action per cycle
  double evT[3] = {0, 0, 0}, evE[3] = {0, 0, 0}; int evN = 0;   // 915: (t, EJ) at the ends of the last three steps (evT[2] newest)
  auto evPush = [&](double tt) { const double e = EFIX ? energy(s) : energy(s) - 2 * tdar(s); evT[0] = evT[1]; evE[0] = evE[1]; evT[1] = evT[2]; evE[1] = evE[2]; evT[2] = tt; evE[2] = e; if (evN < 3) ++evN; };
  if (EEV) evPush(0.0);
  while (t < TEND) {
    if (TJ >= 0 && !jumped && t >= TJ) {   // scripted jump to the circle a = NJ^2 / mu (MODE 0)
      const V r = s.x2 - s.x1, vr = vel(s.p2, M2) - vel(s.p1, M1); const double rr = nrm(r), sg = crs(r, vr) >= 0 ? 1.0 : -1.0, a = NJ * NJ / MU;
      const V rh = (1 / rr) * r, rn = a * rh, vn = (sg / std::sqrt(MU * a)) * V{-rh.y, rh.x};
      s.x1 = (-M2 / MT) * rn; s.x2 = (M1 / MT) * rn; s.p1 = (M1 * (-M2 / MT)) * vn; s.p2 = (M2 * (M1 / MT)) * vn; jumped = true;
      std::printf("# JUMP t %.6f a %.6f E %.12e\n", t, a, energy(s)); }
    const V rv = s.x2 - s.x1; const double rr = nrm(rv); const double he = H * std::min(1.0, std::pow(rr, 1.5));
    // RK4
    auto add = [&](const St& a, const D& d, double c) { St b = a; b.x1 = a.x1 + c * d.dx1; b.x2 = a.x2 + c * d.dx2; b.p1 = a.p1 + c * d.dp1; b.p2 = a.p2 + c * d.dp2; b.phi = a.phi + c * d.dphi; b.phr = a.phr + c * d.dphr; if (D3) { b.e1 = a.e1 + c * d.de1; b.e2 = a.e2 + c * d.de2; b.nn = a.nn + c * d.dnn; b.S1 = a.S1 + c * d.dS1; b.S2 = a.S2 + c * d.dS2; } return b; };
    if (RR == 3) Prr = (t >= TDRAG) ? PFIX : 0.0;
    const double Euse = (GCYC && haveBar) ? Ebar : Ef;
    gclip = GBAL && t >= TDRAG && Euse <= -EDEB;
    const double Lrate = (GRET && GBAL && t >= TDRAG) ? 2 * GAM * (GRET >= 3 ? Euse : std::max(Euse, 0.0)) : 0.0; Pret = (GRET == 2 || GRET == 4) ? Lrate : 0.0;   // 887: GRET 3 / 4 signed
    if (P2REL) EST = energy(s);   // 972
    const D k1 = deriv(s, t), k2 = deriv(add(s, k1, he / 2), t + he / 2), k3 = deriv(add(s, k2, he / 2), t + he / 2), k4 = deriv(add(s, k3, he), t + he);
    St sn = s; sn.x1 = s.x1 + (he / 6) * (k1.dx1 + 2 * k2.dx1 + 2 * k3.dx1 + k4.dx1); sn.x2 = s.x2 + (he / 6) * (k1.dx2 + 2 * k2.dx2 + 2 * k3.dx2 + k4.dx2);
    sn.p1 = s.p1 + (he / 6) * (k1.dp1 + 2 * k2.dp1 + 2 * k3.dp1 + k4.dp1); sn.p2 = s.p2 + (he / 6) * (k1.dp2 + 2 * k2.dp2 + 2 * k3.dp2 + k4.dp2);
    sn.phi = s.phi + (he / 6) * (k1.dphi + 2 * k2.dphi + 2 * k3.dphi + k4.dphi);
    if (D3) { auto c4 = [&](V3 a, V3 b1, V3 b2, V3 b3, V3 b4) { return a + (he / 6) * (b1 + 2 * b2 + 2 * b3 + b4); };   // 904: frame and spins, then re-orthonormalise
      sn.e1 = c4(s.e1, k1.de1, k2.de1, k3.de1, k4.de1); sn.nn = c4(s.nn, k1.dnn, k2.dnn, k3.dnn, k4.dnn);
      sn.S1 = c4(s.S1, k1.dS1, k2.dS1, k3.dS1, k4.dS1); sn.S2 = c4(s.S2, k1.dS2, k2.dS2, k3.dS2, k4.dS2);
      sn.nn = (1 / std::sqrt(dot3(sn.nn, sn.nn))) * sn.nn; sn.e1 = sn.e1 - dot3(sn.e1, sn.nn) * sn.nn; sn.e1 = (1 / std::sqrt(dot3(sn.e1, sn.e1))) * sn.e1; sn.e2 = cr3(sn.nn, sn.e1);
      if (MS1 != 0) sn.S1 = (std::fabs(MS1) / std::sqrt(dot3(sn.S1, sn.S1))) * sn.S1; if (MS2 != 0) sn.S2 = (std::fabs(MS2) / std::sqrt(dot3(sn.S2, sn.S2))) * sn.S2; }
    const double rrate = (k1.dphr + 2 * k2.dphr + 2 * k3.dphr + k4.dphr) / 6; sn.phr = s.phr + he * rrate;   // 897
    const double o1 = (k1.om1 + 2 * k2.om1 + 2 * k3.om1 + k4.om1) / 6, o2 = (k1.om2 + 2 * k2.om2 + 2 * k3.om2 + k4.om2) / 6;
    const double arate = (k1.act + 2 * k2.act + 2 * k3.act + k4.act) / 6;
    const double phrate = (k1.dphi + 2 * k2.dphi + 2 * k3.dphi + k4.dphi) / 6, npr = (k1.nps + 2 * k2.nps + 2 * k3.nps + k4.nps) / 6, ncr = (k1.nch + 2 * k2.nch + 2 * k3.nch + k4.nch) / 6;   // 919
    const double jrate = RCOR ? rrate + Pc * phrate : rrate;   // 923: raw radial action rate for the Jr column
    const double ir0r = (k1.ir0 + 2 * k2.ir0 + 2 * k3.ir0 + k4.ir0) / 6, gchr = (k1.gch + 2 * k2.gch + 2 * k3.gch + k4.gch) / 6;   // 922
    double fmr[26]; for (int z = 0; z < 26; ++z) fmr[z] = (k1.fm[z] + 2 * k2.fm[z] + 2 * k3.fm[z] + k4.fm[z]) / 6;   // 921
    const double wgr = (k1.wg + 2 * k2.wg + 2 * k3.wg + k4.wg) / 6, wrr = (k1.wrr + 2 * k2.wrr + 2 * k3.wrr + k4.wrr) / 6;
    double svr[7]; for (int z = 0; z < 7; ++z) svr[z] = (k1.sv[z] + 2 * k2.sv[z] + 2 * k3.sv[z] + k4.sv[z]) / 6; if (WDG) { WPS += he * (k1.wps + 2 * k2.wps + 2 * k3.wps + k4.wps) / 6; WCH += he * (k1.wch + 2 * k2.wch + 2 * k3.wch + k4.wch) / 6; }   // 902
    const double srr = (k1.srr + 2 * k2.srr + 2 * k3.srr + k4.srr) / 6;   // 900   // action rate sum p.v (any clock)
    // write (source at the start of the step)
    { const V u1 = vel(s.p1, M1), u2 = vel(s.p2, M2); int bb = 0; double Ew = 0;
      if (OMEGA) { Ew = energy(s); bb = -1; for (size_t q = 0; q < EB.size(); ++q) if (std::fabs(Ew - EB[q]) <= 1e-6) { bb = (int)q; break; }
        if (bb < 0) { if (EB.size() >= 64) { std::fprintf(stderr, "too many energy bins\n"); return 3; } EB.push_back(Ew); FB.emplace_back((size_t)NG * NG, Cx(0.0)); bb = (int)EB.size() - 1; } }
      if (RAD) { Ew = energy(s); Elast = Ew; }   // 968: write energy for the copy (OMEGA 0 here, so Ew unused by the guiding field)
      double ar984 = 1.0; if (RADRAD) { const V nh = (1 / rr) * rv, prl = (1 / MT) * (M1 * s.p2 - M2 * s.p1), vrl = u2 - u1; const double rd = dot(vrl, nh);   // 984
        Sacc += (t - tlw) * std::max(0.0, dot(prl, nh) * rd); tlw = t;
        if (rdl < 0 && rd >= 0) { S0r = Sacc; peri984 = true; } if (rdl > 0 && rd <= 0 && peri984) Shr = Sacc - S0r; rdl = rd;
        if (peri984) { const double u = Sacc - S0r, Sr = (rd >= 0) ? u : std::max(0.0, 2 * Shr - u); ar984 = std::cos(Sr - M_PI / 4); } }
      fifo.push_back({rv, s.phi, t, nrm(u2 - u1) * he * gnorm, 0, bb, Ew, s.phr, RADANG ? [&]() { const double Lw = angmom(s); return (Lw < 0 ? -1.0 : 1.0) * std::nearbyint(std::fabs(Lw) - 0.5) * std::atan2(rv.y, rv.x); }() : (RADORB ? s.phi + MS1 * SPH1 + MS2 * SPH2 : s.phi), ar984}); }   // 970; 981: RADANG
    double val, amp; V g; sample(rv, s.phi, t, val, g, amp); Racc += val * he; ampacc += amp * he;
    if (PHD) { const Cx a = zAt(F, rv, s.phi, t); if (std::abs(a) > 0) Zps += (he / std::abs(a)) * a;   // 919
      if (RCLK) { const Cx b = zAt(FR, rv, s.phr, t); if (std::abs(b) > 0) Zch += (he / std::abs(b)) * b; }
      PhAcc += phrate * he; NpAcc += npr * he; NcAcc += ncr * he; }
    s = sn; t += he; ++step;
    if (RCLK) { ArAcc += jrate * he; const V rq = s.x2 - s.x1, vq = vel(s.p2, M2) - vel(s.p1, M1); const double rqn = nrm(rq); const int sg = dot(rq, vq) >= 0 ? 1 : -1;   // 897
      if (sg != mSg && std::fabs(rqn - rTurn) > MTOL) { ++nTc; if (MAS) s.phr -= M_PI / 2; mSg = sg; rTurn = rqn; } }
    if (MODE) push_hist(s, t);
    deposit(t);
    if (RAD && RADOUT && !OUTS.empty() && kOut < OUTS.size() && t >= OUTS[kOut]) { const std::string fn = std::string(RADOUT) + "." + std::to_string(kOut); FILE* fo = std::fopen(fn.c_str(), "w");   // 974: dumps at RADOUTS
      if (fo) { const double dk = std::exp(-GAM * t); std::fprintf(fo, "%.15e\n", Elast); for (int i = 0; i < NGC; ++i) for (int j = 0; j < NGC; ++j) { const Cx z = FC[(size_t)i * NGC + j] * dk; if (std::norm(z) > 0) std::fprintf(fo, "%.6f %.6f %.15e %.15e\n", -BOX + i * DXC, -BOX + j * DXC, z.real(), z.imag()); } std::fclose(fo); }
      std::printf("# 974 DUMP k %zu t %.6f E %.12e\n", kOut, t, Elast); ++kOut; }
    if (RAD && RADIN && !seeded && t >= TSEED) {   // 968: inject the 1s copy as the seed F1 (energy E1 from file), scaled to RADS0^2 of the copy norm
      FILE* fi = std::fopen(RADIN, "r"); if (!fi) { std::fprintf(stderr, "RADIN open\n"); return 5; } FS.assign((size_t)NGC * NGC, Cx(0.0));
      double x, y, re, im; if (std::fscanf(fi, "%lf", &ES) != 1) { std::fprintf(stderr, "RADIN head\n"); return 5; }
      while (std::fscanf(fi, "%lf %lf %lf %lf", &x, &y, &re, &im) == 4) { const int i = (int)std::lround((x + BOX) / DXC), j = (int)std::lround((y + BOX) / DXC);
        if (i >= 0 && j >= 0 && i < NGC && j < NGC) FS[(size_t)i * NGC + j] += Cx(re, im); }
      if (MULTI) { std::vector<std::string> files; { const char* e = std::getenv("RADINS"); if (e) { std::string z(e); size_t a = 0; while (a < z.size()) { size_t b = z.find(',', a); if (b == std::string::npos) b = z.size(); files.push_back(z.substr(a, b - a)); a = b + 1; } } }   // 974: RADINS
        if (files.empty()) files.push_back(RADIN);
        for (const std::string& fn : files) { FILE* fk = std::fopen(fn.c_str(), "r"); if (!fk) { std::fprintf(stderr, "RADINS open\n"); return 5; } double e0; if (std::fscanf(fk, "%lf", &e0) != 1) return 5; std::vector<double> xs, ys; std::vector<Cx> vs;   // 969: rotated, scaled seeds
        while (std::fscanf(fk, "%lf %lf %lf %lf", &x, &y, &re, &im) == 4) { xs.push_back(x); ys.push_back(y); vs.push_back(Cx(re, im)); } std::fclose(fk);
        double m2 = 0; const double dk0 = std::exp(-GAM * t); for (size_t id = 0; id < FC.size(); ++id) m2 += std::norm(FC[id] * dk0);
        for (double ang : ROTS) { const double ca = std::cos(ang * M_PI / 180), sa = std::sin(ang * M_PI / 180); std::vector<Cx> G((size_t)NGC * NGC, Cx(0.0));
          for (size_t q = 0; q < xs.size(); ++q) { const double xr = ca * xs[q] - sa * ys[q], yr = sa * xs[q] + ca * ys[q]; const int i = (int)std::lround((xr + BOX) / DXC), j = (int)std::lround((yr + BOX) / DXC);
            if (i >= 0 && j >= 0 && i < NGC && j < NGC) G[(size_t)i * NGC + j] += vs[q]; }
          if (RADSYM) G = proj(G, 0);   // 982
          double m1 = 0; for (const Cx& z : G) m1 += std::norm(z);
          for (double s0 : S0S) { std::vector<Cx> H = G; const double sc = (m1 > 0) ? s0 * std::sqrt(m2 / m1) / dk0 : 0.0; for (Cx& z : H) z *= sc; FSK.push_back(H); } } }   // 974: end of file loop
        if (RADPM) { const size_t K0 = FSK.size(); for (size_t k = 0; k < K0; ++k) { std::vector<Cx> H = FSK[k]; for (Cx& z : H) z = -z; FSK.push_back(H); } }   // 970
        std::printf("# 969 SEEDS K %zu rots %zu sizes %zu\n", FSK.size(), ROTS.size(), S0S.size()); }
      if (RADSYM) FS = proj(FS, 0);   // 982
      std::fclose(fi); double n1 = 0, n2 = 0; const double dk = std::exp(-GAM * t); for (size_t id = 0; id < FS.size(); ++id) { n1 += std::norm(FS[id]); n2 += std::norm(FC[id] * dk); }
      const double sc = (n1 > 0) ? RADS0 * std::sqrt(n2 / n1) / dk : 0.0; for (Cx& z : FS) z *= sc; seeded = true;
      std::printf("# 968 SEED t %.6f E1 %.12e E2 %.12e n1 %.6e n2 %.6e RADS0 %.4f\n", t, ES, Elast, n1, n2, RADS0);
      if (RR == 6) { const V u1 = vel(s.p1, M1), u2 = vel(s.p2, M2); E2N = 0.5 * M1 * dot(u1, u1) + 0.5 * M2 * dot(u2, u2) - 1 / nrm(s.x2 - s.x1); W6 = Elast - ES; E1N = E2N - W6; E2R = Elast; E1R = ES; } }   // 971; 972: E1R / E2R
    if (RR == 6 && seeded && !adDone && t >= adNext) {   // 971: |d12|^2 = |Z|^2 / (n1 n2), Z = sum (r - d0) a1 conj(a2), mean over seeds and window
      if (t >= TSEED + ADW) { A6 = (ND6 > 0) ? 4 * W6 * W6 * W6 * (AD6 / ND6) / (3 * C * C * C) : 0.0; adDone = true;
        std::printf("# 971 ADYN t %.6f A %.10e w %.12e d12sq %.10e nsamp %ld E1N %.12e E2N %.12e FACC %.4e DELTA %.3e\n", t, A6, W6, (ND6 > 0) ? AD6 / ND6 : 0.0, ND6, E1N, E2N, FACC, DELTA); }
      else { const double dk = std::exp(-GAM * t), Ecur = energy(s); const Cx e2 = std::exp(Cx(0, -Ecur * t)) * dk, e1 = std::exp(Cx(0, -ES * t)) * dk;
        double n2 = 0, d0x = 0, d0y = 0; for (int i = 0; i < NGC; ++i) for (int j = 0; j < NGC; ++j) { const double q = std::norm(FC[(size_t)i * NGC + j] * e2); n2 += q; d0x += q * (-BOX + i * DXC); d0y += q * (-BOX + j * DXC); }
        d0x /= n2; d0y /= n2; const size_t K0 = FSK.size() / (RADPM ? 2 : 1); double acc = 0;
        for (size_t k = 0; k < K0; ++k) { double n1 = 0; Cx zx = 0, zy = 0; for (int i = 0; i < NGC; ++i) { const double cx = -BOX + i * DXC - d0x; for (int j = 0; j < NGC; ++j) { const size_t id = (size_t)i * NGC + j;
              const Cx a1 = FSK[k][id] * e1, c2 = std::conj(FC[id] * e2); n1 += std::norm(a1); zx += (cx * a1) * c2; zy += ((-BOX + j * DXC - d0y) * a1) * c2; } }
          if (n1 > 0) acc += (std::norm(zx) + std::norm(zy)) / (n1 * n2); }
        AD6 += acc / K0; ++ND6; adNext += RDDT; } }
    if (RR == 6 && adDone && !half6) { const V u1 = vel(s.p1, M1), u2 = vel(s.p2, M2); const double Eq = 0.5 * M1 * dot(u1, u1) + 0.5 * M2 * dot(u2, u2) - 1 / nrm(s.x2 - s.x1);
      if ((Eq - E1N) / (E2N - E1N) <= 0.5) { half6 = true; std::printf("# 971 HALF t %.6f Eq %.12e\n", t, Eq); } }
    if (RAD && t >= rdNext && t <= TSEED + RDW) {   // 968: dipole of |FC e^{-iEt} + F1 e^{-iE1 t}|^2 (stored values carry e^{GAM t})
      const double dk = std::exp(-GAM * t), Ecur = energy(s); const Cx e2 = std::exp(Cx(0, -Ecur * t)) * dk, e1 = std::exp(Cx(0, -ES * t)) * dk; double sw = 0, sx = 0, sy = 0, m1 = 0, m2 = 0;
      std::vector<Cx> FCr; int lu982 = 0; if (RADSYM) { const double Lq = angmom(s); lu982 = (Lq < 0 ? -1 : 1) * (int)std::nearbyint(std::fabs(Lq) - 0.5); if (lu982 == 0 || RADSYM == 2) FCr = proj(FC, lu982); }   // 982
      const std::vector<Cx>& FCU = FCr.empty() ? FC : FCr;
      { static bool pr982 = false; if (RADSYM && seeded && !pr982) { pr982 = true; std::printf("# 982 LU t %.3f L %.6f lu %d proj %d\n", t, angmom(s), lu982, FCr.empty() ? 0 : 1); } }   // 982
      for (int i = 0; i < NGC; ++i) { const double cx = -BOX + i * DXC; for (int j = 0; j < NGC; ++j) { const size_t id = (size_t)i * NGC + j; const Cx a2 = FCU[id] * e2, a1 = seeded ? FS[id] * e1 : Cx(0.0);
          const double q2 = std::norm(a1 + a2); sw += q2; sx += q2 * cx; sy += q2 * (-BOX + j * DXC); m1 += std::norm(a1); m2 += std::norm(a2); } }
      if (sw > 0) std::printf("# 968 RD %.6f %.12e %.12e %.10e %.12e\n", t, sx / sw, sy / sw, (m1 + m2 > 0) ? m1 / (m1 + m2) : 0.0, Ecur);
      if (MULTI) { std::printf("# 969 RD %.6f %.12e", t, Ecur);   // 969: one dipole per seed (before the seed: the copy alone)
        const size_t K = seeded ? FSK.size() : ROTS.size() * S0S.size() * (RADPM ? 2 : 1);   // 970
        for (size_t k = 0; k < K; ++k) { double sw2 = 0, sx2 = 0, sy2 = 0, q1 = 0, q2s = 0;
          for (int i = 0; i < NGC; ++i) { const double cx = -BOX + i * DXC; for (int j = 0; j < NGC; ++j) { const size_t id = (size_t)i * NGC + j; const Cx a2 = FCU[id] * e2, a1 = seeded ? FSK[k][id] * e1 : Cx(0.0);
              const double qq = std::norm(a1 + a2); sw2 += qq; sx2 += qq * cx; sy2 += qq * (-BOX + j * DXC); q1 += std::norm(a1); q2s += std::norm(a2); } }
          std::printf(" %.12e %.12e %.10e", sw2 > 0 ? sx2 / sw2 : 0.0, sw2 > 0 ? sy2 / sw2 : 0.0, (q1 + q2s > 0) ? q1 / (q1 + q2s) : 0.0); }
        std::printf("\n"); }
      rdNext += RDDT; }
    if (RR == 5 && t >= pNext) { Cx c1, c2; harm(F, std::exp(-GAM * t), c1, c2); a1h = std::norm(c1) / Z1; a2h = std::norm(c2) / Z2;
      Prr = (t >= TDRAG) ? 4 * PFIX * a1h * a2h : 0.0; pNext += PDT; }
    if (RR && RR != 3 && RR != 4 && RR != 5 && RR != 6 && t >= rrNext) {   // 971: not for RR 6   // sample d, refit, update the drag power
      double dxs, dys; const V rq = s.x2 - s.x1;
      if (RR == 1) { dxs = rq.x; dys = rq.y; }
      else { double sw = 0, sx = 0, sy = 0;
        for (int i = 0; i < NG; ++i) { const double cx = -BOX + i * DX; for (int j = 0; j < NG; ++j) { const double q2 = dens((size_t)i * NG + j, t);
            sw += q2; sx += q2 * cx; sy += q2 * (-BOX + j * DX); } }
        if (sw > 0) { dxs = sx / sw; dys = sy / sw; } else { dxs = dys = 0; } }
      rbt.push_back(t); rbx.push_back(dxs); rby.push_back(dys); if (rbt.size() > 64) { rbt.erase(rbt.begin()); rbx.erase(rbx.begin()); rby.erase(rby.begin()); }
      if (rbt.size() == 64 && (RR == 1 || std::fabs(rbx[0]) + std::fabs(rbx[63]) > 0)) {
        const double om = 2 * M_PI / rrT; double A[7][7] = {}, bx[7] = {}, by[7] = {};
        for (int k = 0; k < 64; ++k) { const double tt = rbt[k] - t; double f[7]; f[0] = 1;
          for (int h = 1; h <= 3; ++h) { f[2 * h - 1] = std::cos(h * om * tt); f[2 * h] = std::sin(h * om * tt); }
          for (int a = 0; a < 7; ++a) { bx[a] += f[a] * rbx[k]; by[a] += f[a] * rby[k]; for (int b = 0; b < 7; ++b) A[a][b] += f[a] * f[b]; } }
        for (int c = 0; c < 7; ++c) { int pv = c; for (int r2 = c + 1; r2 < 7; ++r2) if (std::fabs(A[r2][c]) > std::fabs(A[pv][c])) pv = r2;   // Gauss, partial pivot
          for (int b = 0; b < 7; ++b) std::swap(A[c][b], A[pv][b]); std::swap(bx[c], bx[pv]); std::swap(by[c], by[pv]);
          for (int r2 = c + 1; r2 < 7; ++r2) { const double m = A[r2][c] / A[c][c]; for (int b = c; b < 7; ++b) A[r2][b] -= m * A[c][b]; bx[r2] -= m * bx[c]; by[r2] -= m * by[c]; } }
        for (int c = 6; c >= 0; --c) { for (int b = c + 1; b < 7; ++b) { bx[c] -= A[c][b] * bx[b]; by[c] -= A[c][b] * by[b]; } bx[c] /= A[c][c]; by[c] /= A[c][c]; }
        double ax = 0, ay = 0; for (int h = 1; h <= 3; ++h) { ax -= (h * om) * (h * om) * bx[2 * h - 1]; ay -= (h * om) * (h * om) * by[2 * h - 1]; }   // d'' at tt = 0
        Prr = 2 * (ax * ax + ay * ay) / (3 * C * C * C); }
      rrNext += T0 / 64; }
    if (DIP && t >= dipNext) {   // dipole of the field density |F|^2 (F e^{-GAM t} has the same shape)
      double sw = 0, sx = 0, sy = 0;
      std::vector<Cx> ebs(FB.size()); for (size_t q = 0; q < FB.size(); ++q) ebs[q] = std::exp(Cx(0, -EB[q] * t)); std::vector<double> nb(FB.size(), 0.0);
      for (int i = 0; i < NG; ++i) { const double cx = -BOX + i * DX; for (int j = 0; j < NG; ++j) { const size_t id = (size_t)i * NG + j; double q2;
          if (OMEGA) { Cx z = 0; for (size_t q = 0; q < FB.size(); ++q) { z += FB[q][id] * ebs[q]; nb[q] += std::norm(FB[q][id]); } q2 = std::norm(z); } else q2 = std::norm(F[id]);
          sw += q2; sx += q2 * cx; sy += q2 * (-BOX + j * DX); } }
      const V rq = s.x2 - s.x1;
      if (sw > 0) { std::printf("# DIP %.6f %.12e %.12e %.12e %.12e", t, sx / sw, sy / sw, rq.x, rq.y);
        if (OMEGA) { double tn = 0; for (double v : nb) tn += v; for (size_t q = 0; q < nb.size(); ++q) std::printf(" %.10e %.10e", EB[q], nb[q] / tn); }
        std::printf("\n"); }
      dipNext += DIPDT; if (dipNext >= dipW0 + DIPW * T0) { dipW0 += DIPP; dipNext = dipW0; } }
    if (GBAL && t - he >= TDRAG) Ef -= wgr * he;
    if (PSUM && t - he >= TDRAG) { WrrTD += wrr * he; WgTD += wgr * he; }
    if (GRET) { Ef -= Lrate * he; Lret += Lrate * he; }
    if (GCYC) EfAcc += Ef * he;
    if (SAVG) { for (int z = 0; z < 7; ++z) IA[z] += svr[z] * he; IR += srr * he; }   // 900
    if (FEM) for (int z = 0; z < 26; ++z) FMacc[z] += fmr[z] * he;   // 921
    if (CHIR) { IR0 += ir0r * he; GCH += gchr * he; }   // 922
    Wg += wgr * he; Wr += wrr * he; Aacc += arate * he; P1 += o1 * he; P2 += o2 * he; SPH1 += o1 * he; SPH2 += o2 * he; Lacc += angmom(s) * he; Tacc += he; if (D3) { const double rq = nrm(s.x2 - s.x1); R3acc += he / (rq * rq * rq); }   // 970: SPH
    if (DIAG) { const double td = tdar(s), ec = energy(s), ej = EFIX ? ec : ec - 2 * td; Dacc += -(td + tdPrev) * he; tdPrev = td;   // trapezoid of 2 L_D = -2 tdar
      EcMin = std::min(EcMin, ec); EcMax = std::max(EcMax, ec); EjMin = std::min(EjMin, ej); EjMax = std::max(EjMax, ej); }
    if (EEV) evPush(t);   // 915
    const V rn = s.x2 - s.x1; const double rnn = nrm(rn); rmin = std::min(rmin, rnn); rmax = std::max(rmax, rnn);
    const double th = std::atan2(rn.y, rn.x); double dth = th - thPrev; if (dth > M_PI) dth -= 2 * M_PI; if (dth < -M_PI) dth += 2 * M_PI; thUnw += dth; thPrev = th;
    if (!std::isfinite(rnn) || rnn > BOX - 1) { std::printf("# STOP t %.4f r %.6e\n", t, rnn); break; }
    if (RCUT > 0 && rnn < RCUT) { std::printf("# STOP fall t %.4f r %.6e\n", t, rnn); break; }
    bool cyc = false; double tfrac = 0, thAt = thUnw;   // tfrac: time after the event within the last step(s)
    if (peri) { if (rp1 >= 0 && rpp >= 0 && rp1 < rpp && rp1 <= rnn) {   // minimum at the previous step
        const double a2 = (rpp - 2 * rp1 + rnn) / 2, b = (rnn - rpp) / 2; const double x = (a2 > 0) ? -b / (2 * a2) : 0.0;   // offset in steps from previous point
        tfrac = (1 - x) * he; thAt = thUnw - (1 - x) * dth; cyc = true; }
      rpp = rp1; rp1 = rnn; }
    else { const double target = thCycStart + 2 * M_PI * ((thUnw > thCycStart) ? 1 : -1);
      if ((thUnw - target) * (thUnw - dth - target) <= 0 && std::fabs(thUnw - thCycStart) >= 2 * M_PI - 1e-12) { tfrac = (thUnw - target) / dth * he; thAt = target; cyc = true; } }
    if (cyc) {
      const double Ac = Aacc - arate * tfrac, P1c = P1 - o1 * tfrac, P2c = P2 - o2 * tfrac, Tc = Tacc - tfrac, Lc = (Lacc - angmom(s) * tfrac) / Tc;
      if (GCYC) { const double Tcy = Tacc - tfrac; if (Tcy > 0 && (t - tfrac - Tcy) >= TDRAG) { Ebar = (EfAcc - Ef * tfrac) / Tcy; haveBar = true; } EfAcc = Ef * tfrac; }
      const double dthc = thAt - thCycStart; const double J = Ac / (2 * M_PI) - Lc * (std::fabs(dthc) - 2 * M_PI) / (2 * M_PI);
      if (kcyc > 0) std::printf("%d %.4f %.9f %.9f %.9f %.6e %.9e %.6e %.6e %.6e %.6e %.4e %.4e", kcyc, t - tfrac, J, Ac / (2 * M_PI), Lc, std::fabs(dthc) - 2 * M_PI,
                                energy(s), P1c, P2c, rmin, rmax, Racc / Tc, ampacc / Tc);
      if (kcyc > 0) { if (LL || RR) std::printf(" %.9e %.9e", Wg - wgr * tfrac, Wr - wrr * tfrac); if (GBAL) std::printf(" %.9e", Ef); if (RR == 5) std::printf(" %.6e %.6e", a1h, a2h); if (GRET) std::printf(" %.9e", Lret); if (GCYC) std::printf(" %.9e", Ebar);
        if (DIAG) std::printf(" %.12e %.6e %.6e %.6e", EFIX ? energy(s) : energy(s) - 2 * tdar(s), (Dacc + 2 * tdar(s) * tfrac) / (2 * M_PI), EcMax - EcMin, EjMax - EjMin);
        if (RCLK) std::printf(" %.9f %d %.6e", (ArAcc - jrate * tfrac) / (2 * M_PI), nTc, s.phr); if (WDG) std::printf(" %.12e %.12e %.12e", energy(s), WPS, WCH);
        if (D3) { const V rq = s.x2 - s.x1, pq = (1 / MT) * (M1 * s.p2 - M2 * s.p1); const double rn = nrm(rq), Ln = crs(rq, pq); const V3 KK = KS1 * s.S1 + KS2 * s.S2;   // 904
          const double hso = (SOF && spin) ? Ln * dot3(KK, s.nn) / (rn * rn * rn) : 0.0;
          std::printf(" %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.9e", s.nn.x, s.nn.y, s.nn.z, s.S1.x, s.S1.y, s.S1.z, s.S2.x, s.S2.y, s.S2.z, Ln, energy(s) + hso, (R3acc - tfrac / (rn * rn * rn)) / Tc); }
        if (EEV) { const double te = t - tfrac; double eq = evE[2], el = evE[2];   // 915: energy at the event instant
          if (evN == 3) { const double *T = evT, *E = evE;
            eq = E[0] * (te - T[1]) * (te - T[2]) / ((T[0] - T[1]) * (T[0] - T[2])) + E[1] * (te - T[0]) * (te - T[2]) / ((T[1] - T[0]) * (T[1] - T[2]))
               + E[2] * (te - T[0]) * (te - T[1]) / ((T[2] - T[0]) * (T[2] - T[1]));
            const int a = (te >= T[1]) ? 1 : 0; el = E[a] + (E[a + 1] - E[a]) * (te - T[a]) / (T[a + 1] - T[a]); }
          std::printf(" %.12e %.12e", eq, el); }
        if (PHD) {   // 919
          std::printf(" %.12e %.12e %.6e %.6e %.6e %.6e %.9e %.9e", (PhAcc - phrate * tfrac) / (2 * M_PI), RCLK ? (s.phr - rrate * tfrac - phrStart) / (2 * M_PI) : 0.0,
                      std::arg(Zps), std::abs(Zps) / Tc, std::arg(Zch), std::abs(Zch) / Tc, NpAcc - npr * tfrac, NcAcc - ncr * tfrac); }
        if (FEM) { double Nr = 0, Wr7 = 0; for (int c = 0; c < 7; ++c) { Wr7 += fmr[3 * c]; Nr += fmr[3 * c + 1]; }   // 921
          const double Kn = (1 / std::sqrt(1 - dot(vel(s.p1, M1), vel(s.p1, M1)) / (C * C)) - 1) * M1 * C * C + (1 / std::sqrt(1 - dot(vel(s.p2, M2), vel(s.p2, M2)) / (C * C)) - 1) * M2 * C * C;
          for (int z = 0; z < 24; ++z) std::printf(" %.5e", FMacc[z] - fmr[z] * tfrac);
          std::printf(" %.6e %.6e %.12e %.12e", (FMacc[24] - fmr[24] * tfrac) / Tc, (FMacc[25] - fmr[25] * tfrac) / Tc, angmom(s) - Nr * tfrac, Kn - Wr7 * tfrac); }
        if (CHIR) std::printf(" %.9e %.9e", Cb, IR0 - ir0r * tfrac);   // 922
        std::printf("\n"); }
      if (kcyc > 0) { rrT = (t - tfrac) - tLastCyc; if (OMACT && rrT > 0) OMC = 2 * M_PI / rrT; } tLastCyc = t - tfrac;   // 972: OMACT
      if (RCLK) { ArAcc = jrate * tfrac; nTc = 0; }   // 897: radial-clock action per cycle, split at the event like Aacc
      if (PHD) { PhAcc = phrate * tfrac; NpAcc = npr * tfrac; NcAcc = ncr * tfrac; Zps = Zch = 0; phrStart = s.phr - rrate * tfrac; }   // 919
      if (SAVG) { double I[7]; for (int z = 0; z < 7; ++z) I[z] = IA[z] - svr[z] * tfrac; const double Ir = IR - srr * tfrac;   // 900: split at the event like Aacc
        std::printf("# 900 %d %.9e %.9e %.9e %.9e %.9e %.9e\n", kcyc, Sa, Sc, I[0], I[1], I[2], I[3]);
        const double det = I[4] * Ir - I[5] * I[6], bP = -SRET * I[0], bN = -SRET * I[2];
        if (det != 0) { Sa = (bP * Ir - I[5] * bN) / det; Sc = (I[4] * bN - I[6] * bP) / det; }
        for (int z = 0; z < 7; ++z) IA[z] = svr[z] * tfrac; IR = srr * tfrac; }
      if (PCOR) Pc = (std::fabs(dthc) - 2 * M_PI) / (2 * M_PI);   // 920
      if (FEM) for (int z = 0; z < 26; ++z) FMacc[z] = fmr[z] * tfrac;   // 921
      if (CHIR) { const double I0 = IR0 - ir0r * tfrac, G0 = GCH - gchr * tfrac; if (G0 > 0) Cb = I0 / G0; IR0 = ir0r * tfrac; GCH = gchr * tfrac; }   // 922
      if (DARW != 0) { ++NEV; if (!DSEL || std::fabs(Lc) < LTH) { s.phi -= DARW * M_PI / (C * C); ++NCON; if (HFC != 0) s.phi -= HFC * 2 * M_PI * DJ955 * SS955; if (ANN != 0) s.phi -= ANN * 2 * M_PI * DJA962 * PT962; } }   // 962: ANN   // 946: contact phase per pericentre passage; 947: S selection; 955: HFC
      inS = std::fabs(Lc) < LTH; fSO = fsoq(Lc);   // 955; 957 / 964
      ++kcyc; Wg = wgr * tfrac; Wr = wrr * tfrac; Aacc = arate * tfrac; P1 = o1 * tfrac; P2 = o2 * tfrac; Lacc = angmom(s) * tfrac; Tacc = tfrac; if (D3) { const double rq = nrm(s.x2 - s.x1); R3acc = tfrac / (rq * rq * rq); } thCycStart = thAt; rmin = 1e300; rmax = 0; Racc = ampacc = 0; Dacc = -2 * tdar(s) * tfrac; EcMin = EjMin = 1e300; EcMax = EjMax = -1e300; }
    (void)sp1; (void)tp1;
  }
  if (RAD && RADOUT && std::getenv("RADOUTS") == nullptr) { FILE* fo = std::fopen(RADOUT, "w"); if (fo) { const double dk = std::exp(-GAM * t); std::fprintf(fo, "%.15e\n", Elast);   // 968: dump the copy (actual amplitudes)
      for (int i = 0; i < NGC; ++i) for (int j = 0; j < NGC; ++j) { const Cx z = FC[(size_t)i * NGC + j] * dk; if (std::norm(z) > 0) std::fprintf(fo, "%.6f %.6f %.15e %.15e\n", -BOX + i * DXC, -BOX + j * DXC, z.real(), z.imag()); }
      std::fclose(fo); } }
  if (RADORB || RADPM) std::printf("# 970 RADORB %d RADPM %d\n", RADORB, RADPM);
  if (RADW) std::printf("# 975 RADW %d\n", RADW);
  if (RWC > 0) std::printf("# 976 RADWC %.4f\n", RWC);
  if (RSUB > 1) std::printf("# 977 RADSUB %d DXC %.5f NGC %d\n", RSUB, DXC, NGC);
  if (RCUT9 > 0) std::printf("# 979 RADCUT %.3f\n", RCUT9);
  if (RADANG) std::printf("# 981 RADANG %d\n", RADANG);
  if (RADSYM) std::printf("# 982 RADSYM %d\n", RADSYM);
  if (RADRAD) std::printf("# 984 RADRAD %d Sh %.6f\n", RADRAD, Shr);
  if (RAD) std::printf("# 968 RAD %d TSEED %.1f RADS0 %.4f RDDT %.3f RDW %.1f Elast %.12e seeded %d\n", RAD, TSEED, RADS0, RDDT, RDW, Elast, (int)seeded);
  std::printf("# END t %.4f steps %ld\n", t, step);
  if (PSUM) std::printf("# 888 SUM t %.6f E %.12e Ef %.12e Lret %.12e WrrTD %.12e WgTD %.12e\n", t, energy(s), Ef, Lret, WrrTD, WgTD);
  if (DSEL != 0) std::printf("# 947 contacts %ld events %ld\n", NCON, NEV);   // 947
  return 0; }
