#pragma once

// CREM trajectory layer: the observable Frame taken from a State, the shared
// mechanical integration loop that every experiment drives, and the sampler
// that prepares a positronium-scale initial condition and classifies what it
// turns into.
//
// Contains no ROOT.
//
// Self-contained and order-independent.  It names what it needs through a
// using-directive on positronium::parameters and using-declarations for the
// object types, rather than reopening namespace positronium: the header is
// still textually included inside crem_interactions.cpp's anonymous namespace,
// where reopening a named namespace would create {anonymous}::positronium and
// hide the real one from every later lookup.

#include "multipole_photons.hpp"
#include "configuration_panel.hpp"
#include "crem_engine.hpp"
#include "pair_configuration.hpp"
#include "physical_constants.hpp"
#include "secular_spin_orbit.hpp"
#include "separation_crossing.hpp"
#include "simulation_interface.hpp"
#include "state.hpp"
#include "vector3.hpp"
#include "zero_point_field.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <vector>
#include <map>
#include <mutex>

namespace two_body = positronium::kinematics;

using positronium::objects::Vec3;
using positronium::objects::State;
using positronium::objects::StateHistory;
using positronium::objects::DipoleTensor;
using positronium::objects::cross;
using positronium::objects::dot;
using namespace positronium::parameters;

// The six run-time switches that used to stand here -- the radiation
// reaction model, the initial principal level, deterministic emission, the
// ground-state emission floor, spin quantization and the Bohr photon energy
// -- moved to configuration_panel.hpp, which is now the one place a run is
// steered from.  This header and crem_collapse.hpp still read them by the
// same names, and still get them from the include below.

inline Frame makeFrame(const State& s) {
    // TRUE geometry: only for the reported radius below, which must say
    // where the pair actually is, not where the force laws pretend it is.
    const PairGeometry geometry = pairGeometry(s);
    const double firstKinetic=kineticEnergy(s.firstVelocity,firstMass);
    const double secondKinetic=kineticEnergy(s.secondVelocity,secondMass);
    // Clamped geometry for the energy terms: firstMechanicalEnergy +
    // secondMechanicalEnergy must sum to conservativeNoetherEnergy below,
    // which already reads the clamped potential through
    // conservativeParticleEnergy() -- using the true geometry here instead
    // would silently break that identity below the barrier.
    const PairGeometry clampedGeometry = clampedPairGeometry(s);
    const double coulombPotential =
        -pairCoulombStrength * clampedGeometry.inverseDistance;
    const double dipolePotential = pairDipoleInteractionEnergy(
        s.firstPosition-s.secondPosition,s.firstDipole,s.secondDipole);
    const double darwinEnergy = darwinInteractionEnergy(s);
    const MutualForces forces = allExternalForces(s);
    const Vec3 firstAcceleration = relativisticAcceleration(s.firstVelocity, forces.first, firstMass);
    const Vec3 secondAcceleration = relativisticAcceleration(s.secondVelocity, forces.second, secondMass);
    // Low-velocity diagnostic proxy for the sum of the two individual Schott
    // near-field energies.  Cross terms belong to the mutual retarded field
    // and must not be inserted again through a collective dipole expression.
    const double schottEnergy =
        -(firstCharge*firstCharge*dot(firstAcceleration, s.firstVelocity)
         + secondCharge*secondCharge*dot(secondAcceleration, s.secondVelocity))
        / (6.0 * pi * epsilon0 * c*c*c);
    // Noether energy of the conservative approximate action.  The q-mu term
    // is homogeneous of degree one in both velocities and therefore cancels
    // in the Legendre transform.
    //
    // That sentence was here before audit 145 and the call under it did the
    // opposite: conservativeParticleEnergy's default weight INCLUDES the q-mu
    // term.  Two things were wrong at once -- the number disagreed with the
    // comment, and it disagreed with the two per-particle energies reported
    // three lines below, which have always excluded that term, so the total
    // was not the sum of its parts.  conservedParticleEnergy is the Legendre
    // transform this comment describes.
    const double conservativeNoetherEnergy=conservedParticleEnergy(s);
    // One evaluation feeds all three Noether quantities below.
    const CanonicalMomenta canonical = canonicalMomenta(s);
    return {s.firstPosition,s.secondPosition,
            s.firstProperDipole.squaredNorm()>0.0
                ?s.firstProperDipole:s.firstDipole,
            s.secondProperDipole.squaredNorm()>0.0
                ?s.secondProperDipole:s.secondDipole,
            noetherMomentum(canonical),
            noetherAngularMomentum(s, canonical),
            s.radiatedMomentum, s.radiatedAngularMomentum,
            canonicalMomentumScale(canonical),
            s.time, geometry.distance, s.radiatedEnergy,
            conservativeNoetherEnergy,
            schottEnergy,
            firstKinetic + 0.5 * (coulombPotential + dipolePotential
                + darwinEnergy + s.dipoleConstraintEnergy),
            secondKinetic + 0.5 * (coulombPotential + dipolePotential
                + darwinEnergy + s.dipoleConstraintEnergy),
            s.boundFieldEnergy,s.reactionEnergyMismatch,
            s.boundFieldMomentum,s.boundFieldAngularMomentum,
            s.reactionMomentumMismatch,s.reactionAngularMomentumMismatch};
}

// Local copy of crem_interactions.cpp's splitMix64: that one is defined AFTER this
// header is included (line ~1213 vs. this header's ~1174), so it is not yet
// visible here.  Same well-known bit-mixer, just under its own name to avoid
// masking the later declaration.
inline std::uint64_t stochasticPhotonHash64(std::uint64_t value) {
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31);
}

// Draws one Exp(1) variate (mean 1) from the running 64-bit stream state,
// advancing it in place.  This is the "next photon's hazard threshold" in
// the standard thinning/inverse-CDF construction of an inhomogeneous
// Poisson process: accumulate hazard = integral(rate dt) and fire whenever
// it crosses a freshly-drawn Exp(1) threshold.
inline double drawExponentialUnit(std::uint64_t& streamState) {
    streamState = stochasticPhotonHash64(streamState);
    // Upper 53 bits -> a double uniform in (0,1]; excluding 0 keeps log finite.
    const double uniform =
        1.0 - static_cast<double>(streamState >> 11) * (1.0 / 9007199254740992.0);
    return -std::log(uniform);
}

// The threshold the quantized emission actually fires on.  Exp(1) gives the
// Poisson process; the constant 1 gives the deterministic variant, which
// fires exactly when the continuously accumulated loss reaches one quantum
// (see gDeterministicEmission for why that is the same thing as emitting on
// a level crossing).  The stream is advanced either way, so switching modes
// does not shift every later draw in the run.
inline double drawEmissionThreshold(std::uint64_t& streamState) {
    const double exponential=drawExponentialUnit(streamState);
    return gDeterministicEmission ? 1.0 : exponential;
}

// Draws one uniform variate in [0,1) from the same stream, advancing it in
// place.  Same bit construction as drawExponentialUnit's own intermediate
// uniform, just returned directly instead of being fed through -log().
inline double drawUniformUnit(std::uint64_t& streamState) {
    streamState = stochasticPhotonHash64(streamState);
    return static_cast<double>(streamState >> 11) * (1.0 / 9007199254740992.0);
}

// The 3 gamma suppression of the triplet channel, eps = 4 (pi^2 - 9) alpha /
// (9 pi) = 1/1113.9 -- the Ore-Powell number, a leading-order QED IMPORT
// (named as such wherever it is used: experiment 6, the cascade's
// annihilation rate since audit 342).
inline double orePowellSuppression() {
    return 4.0*(pi*pi-9.0)*fineStructureConstant/(9.0*pi);
}

// HIGHER-ORDER QED OF IMPORTS 11, 12 AND 16 (audit 575; default,
// CREM_LO_QED=1 restores the leading order).  The same imports carried to
// order alpha^2 -- no new import, the next terms of the same QED results:
//   p-Ps: Gamma = Gamma_0 [1 - (5 - pi^2/4) alpha/pi + 2 alpha^2 ln(1/alpha)
//         + B_p (alpha/pi)^2], B_p = 5.1243 (Harris, Brown 1957; Khriplovich,
//         Yelkhovsky 1990; Adkins, Fell, McGovern, Sapirstein 2003);
//   o-Ps: Gamma = Gamma_0 [1 - 10.286606 alpha/pi - (1/3) alpha^2 ln(1/alpha)
//         + B_o (alpha/pi)^2], B_o = 45.06 (Caswell, Lepage, Sapirstein 1977;
//         Caswell, Lepage 1979; Adkins et al. 2000);
//   HFS:  alpha^4 m c^2 [7/12 - (alpha/pi)(8/9 + ln2/2)] (Karplus, Klein
//         1952), minus the anomalous-moment part the model already carries
//         through (g/2)^2 in the magnetic contact (qedHyperfineCorrection...).
// Lifetimes predicted 125.161 ps / 142.046 ns against 125.142 / 142.043
// measured, HFS 203.384 GHz against 203.3942 (prereg575.txt).
// qedHigherOrder, paraRateQedFactor, orthoRateQedFactor: physical_constants.hpp
// The 3 gamma : 2 gamma rate ratio the cascade and experiment 6 use for the
// branching of a configuration with weight w: eps x f_o/f_p.
inline double threePhotonRateRatio() {
    return orePowellSuppression()*orthoRateQedFactor()/paraRateQedFactor();
}
// The whole triplet rate over the singlet rate (audit 1387): 3 gamma plus the
// one-photon lepton pair of import 28 (leading order, so divided by the para
// QED factor the callers multiply with).  = threePhotonRateRatio() bit for bit
// for every pair without a lighter lepton, e.g. Ps (leptonPairRateRatio() = 0; general rule since 1428).
inline double tripletRateRatio() {
    return threePhotonRateRatio()+leptonPairRateRatio()/paraRateQedFactor();
}

// The model's 2 gamma weight of a moment configuration,
// w = (|mu1 + mu2| / (|mu1| + |mu2|))^2: 1 for aligned moments (para's
// singlet-like configuration), 0 for anti-aligned ones; its complement is the
// net-spin (3 gamma) weight.
inline double contactTwoPhotonWeight(const Vec3& first,const Vec3& second) {
    const double scale=first.norm()+second.norm();
    if(!(scale>0.0)) return 0.0;
    const double ratio=(first+second).norm()/scale;
    return ratio*ratio;
}

// Energy fractions x_i = E_i/(W/2) of the three photons of o-Ps -> 3 gamma,
// drawn from the JOINT Ore-Powell density on the Dalitz plane (flat phase
// space in x1,x2), |M|^2 ~ sum_i ((1-x_i)/(x_j x_k))^2, by rejection against
// its maximum 2 (reached on the boundary x_i = 1).  x1+x2+x3 = 2 and every
// x_i <= 1, so the three momenta close into a triangle.  Audit 320 replaced
// a sampler that accepted on the one-photon SPECTRUM f(x1) over a uniform
// Dalitz point: that counts phase space twice (x1 came out ~ x f(x), <x1> =
// 0.750 instead of 2/3) and leaves x2, x3 unweighted.
inline void drawOrePowellEnergyFractions(std::uint64_t& streamState,
                                         double fractions[3]) {
    for(int attempt=0;attempt<100000;++attempt) {
        const double x1=drawUniformUnit(streamState);
        const double x2=drawUniformUnit(streamState);
        const double x3=2.0-x1-x2;
        const double accept=2.0*drawUniformUnit(streamState);
        if(!(x1>0.0&&x2>0.0&&x3>0.0&&x3<=1.0)) continue;
        const double a=(1.0-x1)/(x2*x3), b=(1.0-x2)/(x1*x3),
                     c=(1.0-x3)/(x1*x2);
        if(accept<=a*a+b*b+c*c) {
            fractions[0]=x1; fractions[1]=x2; fractions[2]=x3;
            return;
        }
    }
    fractions[0]=fractions[1]=fractions[2]=2.0/3.0;
}

// Direction of one photon from a circularly rotating E1 dipole.  Relative to
// the orbital normal its density is proportional to 1+cos^2(theta).  The
// cubic inverse below is the same closed-form sampler used by the secular
// collapse path; keeping it here makes the mechanical and skipped-orbit paths
// consume the same physical angular law.
// The prescribed rotating-dipole draw, split into its two halves so that
// both production emission sites and the validation suite call the SAME
// code.  They did not: 269c found the identical construction written twice,
// once here and once inline in crem_collapse.hpp's emission block, with the
// suite testing only this copy -- so the copy that actually fires almost
// every photon had no test at all.  Splitting it lets the emission block
// keep its own two pre-drawn uniforms (needed to match the pattern path's
// consumption, audit 265e) while sharing the arithmetic.
//
// cos(theta) for dP/dOmega ~ (1+cos^2 theta): inverting CDF(mu)=u reduces
// to the depressed cubic mu^3+3mu+(4-8u)=0, solved in closed form.  Audit
// 265b showed this is the c0=4/3, cm0=2/3 case of the measured-pattern
// sampler's own polar marginal, which agrees with it to 8.9e-16.
inline double rotatingDipoleCosineFromUniform(double uniformValue) {
    const double q=4.0-8.0*uniformValue;
    const double root=std::sqrt(0.25*q*q+1.0);
    return std::cbrt(-0.5*q+root)+std::cbrt(-0.5*q-root);
}

// The direction at that polar angle and an azimuth drawn uniformly.  Any
// basis perpendicular to the axis will do, since nothing physical ties a
// reference azimuth to it.
inline Vec3 rotatingDipoleDirection(const Vec3& orbitalNormal,double cosine,
                                    double azimuthUniform) {
    Vec3 axis=orbitalNormal;
    const double axisNorm=axis.norm();
    axis=axisNorm>1.0e-300&&std::isfinite(axisNorm)
        ?axis*(1.0/axisNorm):Vec3{0.0,0.0,1.0};
    const double sine=std::sqrt(std::max(0.0,1.0-cosine*cosine));
    const Vec3 seed=std::abs(axis.z)<0.9?Vec3{0,0,1}:Vec3{1,0,0};
    Vec3 first=cross(axis,seed);
    first=first*(1.0/first.norm());
    const Vec3 second=cross(axis,first);
    const double azimuth=2.0*pi*azimuthUniform;
    return axis*cosine
        +(first*std::cos(azimuth)+second*std::sin(azimuth))*sine;
}

inline Vec3 sampleRotatingDipolePhotonDirection(const Vec3& orbitalNormal,
                                         std::uint64_t& streamState) {
    const double cosine=
        rotatingDipoleCosineFromUniform(drawUniformUnit(streamState));
    return rotatingDipoleDirection(orbitalNormal,cosine,
                                   drawUniformUnit(streamState));
}

// CREM_PHOTON_BALANCE audit.  What a photon emission must satisfy is not a
// frame-dependent bookkeeping identity but an invariant one: the four-momentum
// REMOVED from the pair has to be null and forward in time.  Writing
// dE = E_pair(before) - E_pair(after) and dp likewise, the emitted quantum is a
// photon exactly when
//
//     dE > 0     and     dE^2 - |dp|^2 c^2 = 0,
//
// which needs no boost back to the frame the draw was made in and so cannot be
// satisfied by a compensating error in that boost.  The residual pair must
// also stay on shell, W' >= (m1+m2)c^2.  Counters are atomic and every test is
// computed from local values, for the reason recorded in CausalityAudit.
struct PhotonBalanceAudit {
    std::atomic<unsigned long long> emissions{0};
    std::atomic<unsigned long long> negativeEnergy{0};
    std::atomic<unsigned long long> offShellPhoton{0};
    std::atomic<unsigned long long> belowThreshold{0};
    std::atomic<double> worstNullResidual{0.0};   // |dE^2-|dp|^2c^2| / dE^2
    // Two DIFFERENT quantities, kept in separate fields because the first
    // version of this audit wrote both to one and printed the two-body path's
    // frame difference under the composite path's label, which read as a 1.7%
    // conservation error and is not one.
    std::atomic<double> worstFrameEnergyDifference{0.0};  // two-body path
    std::atomic<double> worstScalarVectorMismatch{0.0};   // composite path
    std::atomic<double> worstThresholdDeficit{0.0};
    std::atomic<double> worstBinding{0.0};
    // ANGULAR momentum, beside the linear balance above.  Measured about the
    // pair's centre of mass AT the emission instant, which is where the photon
    // leaves, so the photon's own orbital angular momentum about that point
    // vanishes and only its spin can appear.  Conservation then reads
    //
    //     J_after - J_before + s_photon = 0,
    //
    // with J = sum (r_i - R_0) x p_i + S_1 + S_2 and S_i = mu_i/gamma_i.
    // Reported in units of hbar, which is the scale the question is asked at.
    std::atomic<unsigned long long> angularSamples{0};
    std::atomic<double> worstAngularResidualHbar{0.0};
    std::atomic<double> sumAngularResidualHbar{0.0};
    std::atomic<double> worstOrbitalChangeHbar{0.0};
    std::atomic<double> sumOrbitalChangeHbar{0.0};
    // Composite path only: the vector subtraction L - hbar*h*n sets the plane,
    // but the MAGNITUDE is then overwritten from the classical k(e) relation.
    // This is the size of that override, which is where the angular residual
    // comes from if the two disagree.
    std::atomic<double> sumMagnitudeOverrideHbar{0.0};
    std::atomic<double> worstMagnitudeOverrideHbar{0.0};
    bool enabled=false;

    // Same reason as CausalityAudit::reset: atomics do not copy-assign, and
    // the validation suite needs to start each run from zero.
    void reset() {
        emissions=0; negativeEnergy=0; offShellPhoton=0; belowThreshold=0;
        angularSamples=0;
        worstNullResidual=0.0; worstFrameEnergyDifference=0.0;
        worstScalarVectorMismatch=0.0; worstThresholdDeficit=0.0;
        worstBinding=0.0; worstAngularResidualHbar=0.0;
        sumAngularResidualHbar=0.0; worstOrbitalChangeHbar=0.0;
        sumOrbitalChangeHbar=0.0; sumMagnitudeOverrideHbar=0.0;
        worstMagnitudeOverrideHbar=0.0;
    }
};
inline PhotonBalanceAudit gPhotonBalanceAudit;

inline void addPhotonSum(std::atomic<double>& total,double value) {
    double seen=total.load(std::memory_order_relaxed);
    while(!total.compare_exchange_weak(seen,seen+value,
                                       std::memory_order_relaxed)) {}
}

// Internal angular momentum of the pair about a fixed point, spins included.
inline Vec3 pairAngularMomentumAbout(const State& s,const Vec3& origin) {
    const auto first=two_body::fourMomentumFromVelocity(s.firstVelocity,firstMass);
    const auto second=two_body::fourMomentumFromVelocity(s.secondVelocity,secondMass);
    if(!first.valid()||!second.valid()) return {};
    Vec3 total=cross(s.firstPosition-origin,first.momentum)
              +cross(s.secondPosition-origin,second.momentum);
    // Intrinsic spin carried as a magnetic moment: S = mu/gamma.
    const double firstGyro=firstGyromagneticRatioOf();
    const double secondGyro=secondGyromagneticRatioOf();
    if(firstGyro!=0.0) total=total+s.firstDipole*(1.0/firstGyro);
    if(secondGyro!=0.0) total=total+s.secondDipole*(1.0/secondGyro);
    return total;
}

inline void recordPhotonWorst(std::atomic<double>& worst,double candidate) {
    double seen=worst.load(std::memory_order_relaxed);
    while(candidate>seen
          &&!worst.compare_exchange_weak(seen,candidate,
                                         std::memory_order_relaxed)) {}
}

// CREM_QUANTUM_CENSUS counters: how many quantumFor calls land in each
// branch.  Plain (not atomic) and only read at exit; the collapse experiment
// threads them, so treat the totals as indicative rather than exact.
//
// They live here rather than beside quantumFor in crem_collapse.hpp because
// that header is compiled out of the validation executable, and the reporter
// in crem_interactions.cpp is not.
inline unsigned long long gQuantumCensusTotal=0;
inline unsigned long long gQuantumCensusLadderAbove2=0;
inline unsigned long long gQuantumCensusBelow2=0;
inline unsigned long long gQuantumCensusBelow1=0;

struct StochasticPhotonRecoil {
    bool emitted=false;
    double energy=0.0;       // photon energy in the pre-emission pair COM
    Vec3 direction;          // photon direction in that frame
};

// Emit a photon in the instantaneous centre-of-momentum frame and reconstruct
// the remaining two-particle state exactly on both mass shells.  If P is the
// incoming pair four-momentum and k=(E_gamma/c,E_gamma*n/c), the result obeys
// p1'+p2'+k=P (up to floating-point roundoff).  The residual pair has
// invariant energy W'=sqrt(W^2-2 W E_gamma); its internal momentum keeps the
// pre-emission direction, while its COM carries the full recoil -k.
//
// A draw that would put W' below (m1+m2)c^2 is kinematically forbidden and is
// rejected without modifying the state.  This replaces the old capped kick,
// which could remove all relative kinetic energy while still crediting an
// unrelated photon and did not conserve the pair+photon momentum.
inline StochasticPhotonRecoil applyStochasticDipolePhoton(
    State& s,double photonEnergy,const Vec3& photonDirection) {
    StochasticPhotonRecoil result;
    // Four-momentum of the pair as it stands before anything is removed.
    double auditEnergyBefore=0.0; Vec3 auditMomentumBefore;
    Vec3 auditAngularBefore, auditOrigin;
    if(gPhotonBalanceAudit.enabled) {
        auditOrigin=(s.firstPosition*firstMass+s.secondPosition*secondMass)
                    *(1.0/(firstMass+secondMass));
        auditAngularBefore=pairAngularMomentumAbout(s,auditOrigin);
        const auto a=two_body::fourMomentumFromVelocity(s.firstVelocity,firstMass);
        const auto b=two_body::fourMomentumFromVelocity(s.secondVelocity,secondMass);
        if(a.valid()&&b.valid()) {
            auditEnergyBefore=a.energy+b.energy;
            auditMomentumBefore=a.momentum+b.momentum;
        }
    }
    if(!(photonEnergy>0.0)||!std::isfinite(photonEnergy)) return result;
    const double directionNorm=photonDirection.norm();
    if(!(directionNorm>0.0)||!std::isfinite(directionNorm)) return result;
    const Vec3 direction=photonDirection*(1.0/directionNorm);
    const auto firstLab=two_body::fourMomentumFromVelocity(
        s.firstVelocity,firstMass);
    const auto secondLab=two_body::fourMomentumFromVelocity(
        s.secondVelocity,secondMass);
    if(!firstLab.valid()||!secondLab.valid()) return result;
    const double incomingEnergy=firstLab.energy+secondLab.energy;
    const Vec3 incomingMomentum=firstLab.momentum+secondLab.momentum;
    const Vec3 incomingComVelocity=incomingMomentum*(c*c/incomingEnergy);
    if(!(incomingComVelocity.squaredNorm()<c*c)) return result;
    const auto firstCom=two_body::boostFourMomentum(
        firstLab,incomingComVelocity*(-1.0));
    const auto secondCom=two_body::boostFourMomentum(
        secondLab,incomingComVelocity*(-1.0));
    if(!firstCom.valid()||!secondCom.valid()) return result;

    // audit 851: the residual momentum from the COM kinetic energies
    // Q = K1 + K2 (K = p^2 c^2/(E + m c^2), no subtraction at the rest
    // energy) and the Kallen function in excess variables, instead of from
    // total energies W = E1 + E2 (rounded at ulp(M c^2)).  Default since
    // audit 852; CREM_PHOTON_INCREMENT_LEGACY=1 restores the old arithmetic
    // bit for bit.  The 851 line is printed only when
    // CREM_PHOTON_INCREMENT_STABLE is set explicitly.
    static const bool explicit851=std::getenv("CREM_PHOTON_INCREMENT_STABLE")!=nullptr;
    static const bool stable851=explicit851
        ||std::getenv("CREM_PHOTON_INCREMENT_LEGACY")==nullptr;
    double relativeMomentum=0.0, residualEnergyInOldCom=0.0;
    if(stable851) {
        static bool announced851=false;
        if(explicit851&&!announced851) { announced851=true; std::fprintf(stderr,"PAIR PHOTONSTABLE851 on\n"); }
        const long double cL=c;
        const long double r1=static_cast<long double>(firstMass)*cL*cL;
        const long double r2=static_cast<long double>(secondMass)*cL*cL;
        const long double Rr=r1+r2, Eg=photonEnergy;
        const auto kin851=[&](const Vec3& p,long double r) {
            const long double pc2=static_cast<long double>(p.squaredNorm())*cL*cL;
            return pc2/(std::sqrt(r*r+pc2)+r); };
        const long double Q=kin851(firstCom.momentum,r1)+kin851(secondCom.momentum,r2);
        const long double D=2.0L*Rr*Q+Q*Q-2.0L*(Rr+Q)*Eg;
        if(!(D>=0.0L)||!std::isfinite(static_cast<double>(D))) return result;
        const long double Qp=D/(Rr+std::sqrt(Rr*Rr+D));
        const long double pc2=Qp*(Qp+2.0L*Rr)*(Qp+2.0L*r1)*(Qp+2.0L*r2)
            /(4.0L*(Rr+Qp)*(Rr+Qp));
        relativeMomentum=static_cast<double>(std::sqrt(pc2)/cL);
        residualEnergyInOldCom=static_cast<double>(Rr+(Q-Eg));
    } else {
    const long double W=static_cast<long double>(firstCom.energy)
        +static_cast<long double>(secondCom.energy);
    const long double Eg=photonEnergy;
    const long double cL=c;
    const long double rest1=static_cast<long double>(firstMass)*cL*cL;
    const long double rest2=static_cast<long double>(secondMass)*cL*cL;
    const long double W2=W*W-2.0L*W*Eg;
    const long double threshold=(rest1+rest2)*(rest1+rest2);
    if(!(W2>=threshold)||!std::isfinite(static_cast<double>(W2))) return result;
    const long double residualW=std::sqrt(W2);
    const long double firstEnergy=(W2+rest1*rest1-rest2*rest2)
        /(2.0L*residualW);
    const long double momentumEnergySquared=std::max(0.0L,
        (firstEnergy-rest1)*(firstEnergy+rest1));
    relativeMomentum=static_cast<double>(
        std::sqrt(momentumEnergySquared)/cL);
    residualEnergyInOldCom=static_cast<double>(W-Eg);
    }
    Vec3 relativeDirection=firstCom.momentum-secondCom.momentum;
    const double relativeNorm=relativeDirection.norm();
    if(!(relativeNorm>1.0e-300)||!std::isfinite(relativeNorm)) {
        relativeDirection=cross(direction,Vec3{0,0,1});
        if(relativeDirection.squaredNorm()<1.0e-24)
            relativeDirection=cross(direction,Vec3{0,1,0});
    }
    relativeDirection=relativeDirection*(1.0/relativeDirection.norm());
    const auto firstResidualRest=two_body::fourMomentumFromMomentum(
        relativeDirection*relativeMomentum,firstMass);
    const auto secondResidualRest=two_body::fourMomentumFromMomentum(
        relativeDirection*(-relativeMomentum),secondMass);
    const Vec3 residualMomentumInOldCom=direction*(-photonEnergy/c);
    const Vec3 residualComVelocity=residualMomentumInOldCom
        *(c*c/residualEnergyInOldCom);
    const auto firstOldCom=two_body::boostFourMomentum(
        firstResidualRest,residualComVelocity);
    const auto secondOldCom=two_body::boostFourMomentum(
        secondResidualRest,residualComVelocity);
    const auto firstFinal=two_body::boostFourMomentum(
        firstOldCom,incomingComVelocity);
    const auto secondFinal=two_body::boostFourMomentum(
        secondOldCom,incomingComVelocity);
    if(!firstFinal.valid()||!secondFinal.valid()) return result;
    const Vec3 firstVelocity=two_body::velocityFromFourMomentum(firstFinal);
    const Vec3 secondVelocity=two_body::velocityFromFourMomentum(secondFinal);
    if(!isFinite(firstVelocity)||!isFinite(secondVelocity)) return result;
    s.firstVelocity=firstVelocity;
    s.secondVelocity=secondVelocity;
    result.emitted=true;
    result.energy=photonEnergy;
    result.direction=direction;
    if(gPhotonBalanceAudit.enabled&&auditEnergyBefore>0.0) {
        const auto a=two_body::fourMomentumFromVelocity(s.firstVelocity,firstMass);
        const auto b=two_body::fourMomentumFromVelocity(s.secondVelocity,secondMass);
        if(a.valid()&&b.valid()) {
            gPhotonBalanceAudit.emissions.fetch_add(1,std::memory_order_relaxed);
            const double removedEnergy=auditEnergyBefore-(a.energy+b.energy);
            const Vec3 removedMomentum=
                auditMomentumBefore-(a.momentum+b.momentum);
            if(!(removedEnergy>0.0))
                gPhotonBalanceAudit.negativeEnergy.fetch_add(
                    1,std::memory_order_relaxed);
            // Null condition, normalised by dE^2 so it reads as a relative
            // error rather than in joules squared.
            const double nullResidual=std::abs(
                removedEnergy*removedEnergy
                -removedMomentum.squaredNorm()*c*c);
            const double scale=std::max(removedEnergy*removedEnergy,
                                        std::numeric_limits<double>::min());
            recordPhotonWorst(gPhotonBalanceAudit.worstNullResidual,
                              nullResidual/scale);
            // The tolerance has to follow the cancellation, not sit at a fixed
            // number.  Recovering a photon of energy dE by subtracting two
            // pair energies of size E_pair throws away log10(E_pair/dE)
            // digits, so the achievable floor is about
            // 1e-16 * E_pair/dE -- measured, the median residual tracks that
            // ratio linearly across four decades, which is what says the
            // residual belongs to this subtraction and not to the emission.
            // Flagging is therefore three orders above that floor: at two
            // orders the ordinary tail of the cancellation still trips it
            // (measured: 9 of 56047 randomized draws), while a genuine error
            // would not scale with the ratio at all and so would show at any
            // of these settings.
            const double cancellationFloor=
                1.0e-16*auditEnergyBefore/std::max(removedEnergy,
                    std::numeric_limits<double>::min());
            if(nullResidual/scale>1000.0*std::max(cancellationFloor,1.0e-15))
                gPhotonBalanceAudit.offShellPhoton.fetch_add(
                    1,std::memory_order_relaxed);
            // The energy actually removed, against the energy the draw asked
            // for.  These are quoted in different frames, so they agree only
            // up to the Doppler factor of the pair's own motion; the null
            // condition above is the frame-free statement.
            if(photonEnergy>0.0)
                recordPhotonWorst(
                    gPhotonBalanceAudit.worstFrameEnergyDifference,
                    std::abs(removedEnergy-photonEnergy)/photonEnergy);
            // Angular momentum about the emission point.  This path models a
            // classical E1 photon with linear momentum and NO spin, so the
            // conserving value of the residual is zero; whatever it reads is
            // the size of the gap a spin term would have to fill.
            const Vec3 angularAfter=pairAngularMomentumAbout(s,auditOrigin);
            const Vec3 angularChange=angularAfter-auditAngularBefore;
            const double residualHbar=angularChange.norm()/hbar;
            gPhotonBalanceAudit.angularSamples.fetch_add(
                1,std::memory_order_relaxed);
            recordPhotonWorst(gPhotonBalanceAudit.worstAngularResidualHbar,
                              residualHbar);
            addPhotonSum(gPhotonBalanceAudit.sumAngularResidualHbar,
                         residualHbar);
            // Residual pair on shell.
            const double residualInvariant=
                (a.energy+b.energy)*(a.energy+b.energy)
                -(a.momentum+b.momentum).squaredNorm()*c*c;
            const double threshold=(firstMass+secondMass)*c*c
                                  *(firstMass+secondMass)*c*c;
            if(residualInvariant<threshold) {
                gPhotonBalanceAudit.belowThreshold.fetch_add(
                    1,std::memory_order_relaxed);
                recordPhotonWorst(gPhotonBalanceAudit.worstThresholdDeficit,
                    (threshold-residualInvariant)/threshold);
            }
        }
    }
    return result;
}

inline const char* phenomenonName(Phenomenon phenomenon) {
    switch (phenomenon) {
        case Phenomenon::DirectCollision: return "Direct collision";
        case Phenomenon::Scattering: return "Scattering";
        case Phenomenon::ParaPositronium: return "Para-positronium";
        case Phenomenon::OrthoPositronium: return "Ortho-positronium";
    }
    return "Unknown";
}

struct MechanicalTrajectoryResult {
    State finalState;
    SimulationOutcome outcome=SimulationOutcome::NumericalFailure;
    SimulationStopReason stopReason=SimulationStopReason::NumericalFailure;
    double minimumSeparation=std::numeric_limits<double>::quiet_NaN();
    double elapsedTime=0.0;
    double finalRadiatedEnergy=0.0;
    double maximumBeta=0.0;
    std::vector<Frame> frames;
};

// Integrates `initial` forward with the complete CREM engine (retardation,
// Darwin, dipole coupling, radiation reaction under whichever
// --radiation-reaction model is active) until separation reaches
// trajectoryCutoff (ReachedCutoff), observationTime elapses or
// options.stopRequested() fires (both ObservationLimit), or the state turns
// non-finite (NumericalFailure).  This is the shared mechanical core behind
// simulate(), which samples its own random initial condition, and the
// secular CREM collapse estimator, which reconstructs a fresh osculating
// state after each measured orbit instead of sampling one.
// ACTION RULE (audit 352; CREM_NO_ACTION_PHOTON restores k hbar omega).
// Defined here since audit 398 so the mechanical photon path obeys it too.
inline bool actionPhotonRule() {
    static const bool on=std::getenv("CREM_NO_ACTION_PHOTON")==nullptr;
    return on;
}

// PATH-MEMORY WAVE LOCK (audit 424; opt-in CREM_WAVE_LOCK=1): its switch
// and two parameters, shared by the secular path's lock, its step cap and
// its closure test (crem_collapse.hpp).  lambda = linear relaxation rate of
// n per orbit near a rung, tau = memory length in orbits.
// DEFAULT since audit 647 (CREM_WAVE_LOCK=0 restores the state before):
// from any start the lock carries n to the nearest integer and L to the
// nearest (l + 1/2) hbar before the first photon -- the Maslov phase of
// principle I -- and the lines, Born labels and lifetimes come out as from
// the Langer start, which is therefore an initial condition on the
// attractor, no longer an import (audit 646).
inline bool waveLockOn() {
    static const bool on=[]{
        const char* text=std::getenv("CREM_WAVE_LOCK");
        return !text||std::strcmp(text,"0")!=0;
    }();
    return on;
}
inline double waveLockRate() {
    static const double v=std::getenv("CREM_WAVE_LOCK_RATE")
        ?std::atof(std::getenv("CREM_WAVE_LOCK_RATE")):1.0e-3;
    return v;
}
inline double waveLockMemory() {
    static const double v=std::getenv("CREM_WAVE_LOCK_MEMORY")
        ?std::atof(std::getenv("CREM_WAVE_LOCK_MEMORY")):3.0;
    return v;
}
// The rung the lock carries level n to: the nearest integer (n >= 1/2), or n
// itself where the lock does not act.
inline double waveLockRung(double level) {
    return waveLockOn()&&level>=0.5?std::round(level):level;
}
// Langer attractor (audit 453): the same averaged wave lock applied to
// X = L/hbar with the Maslov phase -- rungs at X = l + 1/2, repelled from
// integers.  On with CREM_WAVE_LOCK unless CREM_WAVE_LOCK_NO_L is set.
inline bool waveLockAngularOn() {
    static const bool on=waveLockOn()&&std::getenv("CREM_WAVE_LOCK_NO_L")==nullptr;
    return on;
}
inline double waveLockAngularRung(double angularHbar) {
    if(!waveLockAngularOn()||!(angularHbar>0.0)) return angularHbar;
    return std::max(0.5,std::round(angularHbar-0.5)+0.5);
}
// L/hbar the formation labels are drawn at (audit 648): under the lock the
// rung the lock carries L to, clipped like the lock to X <= n_rung - 1/2 (a
// circular start L = n hbar becomes l = n - 1); without it L itself.
// CREM_FORMATION_PRE_LOCK=1 restores the start's own L (state 647).
// The level n the formation labels see (audit 649): the lock's rung round(n),
// or n itself without the lock / under CREM_FORMATION_PRE_LOCK=1.
inline double formationLockedLevel(double level) {
    static const bool preLock=std::getenv("CREM_FORMATION_PRE_LOCK")!=nullptr;
    return preLock?level:waveLockRung(level);
}
inline double formationLockedAngular(double angularHbar,double level) {
    static const bool preLock=std::getenv("CREM_FORMATION_PRE_LOCK")!=nullptr;
    if(preLock||!waveLockAngularOn()||!(angularHbar>0.0)) return angularHbar;
    return std::clamp(waveLockAngularRung(angularHbar),0.5,
        std::max(0.5,waveLockRung(level)-0.5));
}

// CREM_DL_PLUS_BELOW_HBAR (audit 348, test): below |L| = hbar the axial
// photon ADDS hbar (Delta l = +1, the only E1 step QM allows from l = 0)
// instead of reflecting L to hbar - |L|; at |L| >= hbar it stays Delta l = -1.
// Returns the sign s of L' = L - s hbar Lhat.
// DEFAULT since audit 361 (C', consistent with QM: 2s is metastable);
// CREM_DL_REFLECT_BELOW_HBAR=1 restores the reflection L -> hbar - |L| (A'),
// which lets 2s decay to 1s by E1.  CREM_DL_PLUS_BELOW_HBAR is now a no-op.
inline double axialPhotonSpinSign(double orbitalAngularMomentum) {
    static const bool plusBelowHbar=
        std::getenv("CREM_DL_REFLECT_BELOW_HBAR")==nullptr;
    return plusBelowHbar&&orbitalAngularMomentum<hbar?-1.0:1.0;
}

// Largest whole number of action quanta a photon may remove from level n:
// Delta n = min(k, floor(n - 1)), so Delta J is always a positive multiple of
// hbar and the orbit never drops below n = 1 (audit 355; until then the step
// was floored at n' = 1, which from n = 1.00002 -- spin-energy exchange moves
// n off the integer -- let a 0.26 meV photon remove 2e-5 hbar).  The 1e-4
// tolerance absorbs that wander of n around an integer.
inline double actionStepQuanta(double level,double harmonic) {
    return std::min(harmonic,std::floor(level-1.0+1.0e-4));
}

// Orbital angular momentum of the relative motion, |r x p_rel| with p_rel the
// first particle's momentum in the pair's CM frame (audit 399).
inline double relativeOrbitalAngularMomentum(const State& s) {
    const auto a=two_body::fourMomentumFromVelocity(s.firstVelocity,firstMass);
    const auto b=two_body::fourMomentumFromVelocity(s.secondVelocity,secondMass);
    if(!a.valid()||!b.valid()) return 0.0;
    const Vec3 cmVelocity=(a.momentum+b.momentum)*(c*c/(a.energy+b.energy));
    const auto aCom=two_body::boostFourMomentum(a,cmVelocity*(-1.0));
    return cross(s.firstPosition-s.secondPosition,aCom.momentum).norm();
}

// Set that angular momentum to `target` (along the present L, signed) by
// ROTATING the CM relative momentum in the orbit plane at fixed magnitude:
// the CM energies, the total four-momentum and the positions are unchanged,
// so only L moves (audit 399).  An orbit cannot carry more than r |p_perp| at
// this r.  A target beyond that is UNREACHABLE here: since audit 401 the
// momentum is then left alone (CREM_LADDER_CLAMP_ROTATION=1 restores the
// clamp to r |p_perp|, which sets p_r = 0 -- every such step made the present
// point an apsis, pinned r and let L fall with |p|: measured, L 1.22 hbar
// against a target of 1.97 in the 3 -> 2 -> 1 window).  The value reached
// is returned; *unreachable reports the case.
inline bool ladderClampRotation() {
    static const bool on=std::getenv("CREM_LADDER_CLAMP_ROTATION")!=nullptr;
    return on;
}
inline double setRelativeOrbitalAngularMomentum(State& s,double target,
                                                bool* unreachable=nullptr) {
    if(unreachable) *unreachable=false;
    const auto a=two_body::fourMomentumFromVelocity(s.firstVelocity,firstMass);
    const auto b=two_body::fourMomentumFromVelocity(s.secondVelocity,secondMass);
    if(!a.valid()||!b.valid()) return std::numeric_limits<double>::quiet_NaN();
    const Vec3 cmVelocity=(a.momentum+b.momentum)*(c*c/(a.energy+b.energy));
    const auto aCom=two_body::boostFourMomentum(a,cmVelocity*(-1.0));
    const Vec3 r=s.firstPosition-s.secondPosition;
    const Vec3 p=aCom.momentum;
    const Vec3 L=cross(r,p);
    const double rn=r.norm(), Ln=L.norm();
    if(!(rn>0.0)||!(Ln>0.0)) return Ln;
    const Vec3 axis=L*(1.0/Ln), radial=r*(1.0/rn), tangential=cross(axis,radial);
    const double pr=dot(p,radial), pt=dot(p,tangential), pz=dot(p,axis);
    const double inPlane=std::sqrt(pr*pr+pt*pt);
    if(std::abs(target/rn)>inPlane) {
        if(unreachable) *unreachable=true;
        if(!ladderClampRotation()) return pt*rn;
    }
    const double ptNew=std::clamp(target/rn,-inPlane,inPlane);
    const double prNew=(pr<0.0?-1.0:1.0)
        *std::sqrt(std::max(0.0,inPlane*inPlane-ptNew*ptNew));
    const Vec3 pNew=radial*prNew+tangential*ptNew+axis*pz;
    const auto aNew=two_body::boostFourMomentum(
        two_body::fourMomentumFromMomentum(pNew,firstMass),cmVelocity);
    const auto bNew=two_body::boostFourMomentum(
        two_body::fourMomentumFromMomentum(pNew*(-1.0),secondMass),cmVelocity);
    if(!aNew.valid()||!bNew.valid()) return Ln;
    const Vec3 va=two_body::velocityFromFourMomentum(aNew);
    const Vec3 vb=two_body::velocityFromFourMomentum(bNew);
    if(!isFinite(va)||!isFinite(vb)) return Ln;
    s.firstVelocity=va; s.secondVelocity=vb;
    return ptNew*rn;
}

// CREM_WINDOW_SCALE_L=1 (audit 399) restores the audit-398 payout: every
// increment scales the relative momentum, so L leaves with the energy at
// dE/dL = omega instead of the photon's own m hbar.
inline bool windowScalesAngularMomentum() {
    static const bool on=std::getenv("CREM_WINDOW_SCALE_L")!=nullptr;
    return on;
}

// Photon energy as the BEAT of two modes of the relative-motion field (audit 752).  The field of the pair's relative coordinate has the
// Schrodinger spectrum E_mode(n) = -B/n^2 (B = pairBindingEnergy); a superposition of two modes radiates only at their beat frequency,
// (E_mode(upper) - E_mode(lower))/hbar, and radiation reaction empties the upper mode at the Fermi rate (audit 751: line = omega_21 to
// 5e-10, tau(2p) 1.59620 ns).  So the photon energy is a mode-energy difference, not a separate rule.  Written in the historical algebraic
// form B (1/lower^2 - 1/upper^2) so that every call site is the same floating-point expression as before (bit-identical; audit 752).
// Fine structure, hyperfine, Lamb shift, the level ledger and recoil stay where they are: in the field picture they are corrections
// to the mode energies, added by the callers.
inline double modeBeatEnergy(double binding,double upper,double lower) {
    return binding*(1.0/(lower*lower)-1.0/(upper*upper));
}

// Photon energy of the action rule for a BOUND pair (audit 398): the photon
// removes Delta n = min(k, floor(n - 1)) quanta of the principal action J,
// and since E depends on J alone, E_gamma = E(n) - E(n - Delta n) for any
// eccentricity, less the recoil share Delta^2/(2W).  Returns 0 when no level
// lies below (n < 2: the photon is refused, as on the secular path) and NaN
// for an unbound pair (no ladder; the caller keeps hbar omega).
// THE PHOTON AIMS AT A WHOLE RUNG (audit 826; default, mechanical path only;
// CREM_ACTION_RUNG_RELATIVE=1 restores the target n - Delta n of 398-825).
// With a window open the level read here is n_orb - J_owed, and that drifts
// inside the window (825: hydrogen 4 -> 3 lands up to 3.3e-4 below the rung).
// Counted from the drifted n, the target inherited the drift down the whole
// cascade and at 2p floor(n - 1 + 1e-4) = 0 refused 2p -> 1s for up to > 80
// tau(2p).  Now Delta n = min(k, N - 1) rungs from N = round(n), the target
// n' = N - Delta n is whole, the photon is E(n) - E(n') and the window pays
// the action n - n', which absorbs the drift instead of passing it on.
// Returns n', or NaN when no rung lies below (refused).  actionStepQuanta,
// which production uses (crem_collapse.hpp), is untouched.
inline double actionRuleLowerLevel(double level,double harmonic) {
    static const bool relative=std::getenv("CREM_ACTION_RUNG_RELATIVE")!=nullptr;
    if(relative) {
        const double steps=actionStepQuanta(level,harmonic);
        return steps>=1.0?level-steps:std::numeric_limits<double>::quiet_NaN();
    }
    const double rung=std::round(level);
    const double steps=std::min(harmonic,rung-1.0);
    return steps>=1.0?rung-steps:std::numeric_limits<double>::quiet_NaN();
}
// The action the window owes for that photon, n - n' (with the switch exactly
// Delta n, bit for bit as before 826).
inline double actionRuleOwedAction(double level,double harmonic) {
    static const bool relative=std::getenv("CREM_ACTION_RUNG_RELATIVE")!=nullptr;
    if(relative) return actionStepQuanta(level,harmonic);
    return level-actionRuleLowerLevel(level,harmonic);
}

// Audit 829 (measurement): payout weight of the ladder window along the orbit.
// 0 = uniform in time (default), 1 = "J4L3" (J by r^-4, L by r^-3), 2 = "phi".
inline int windowWeightMode() {
    static const int mode=[]{
        const char* w=std::getenv("CREM_WINDOW_WEIGHT");
        if(!w) return 0;
        if(std::strcmp(w,"J4L3")==0) return 1;
        if(std::strcmp(w,"phi")==0) return 2;
        return 0; }();
    return mode;
}

inline double actionRulePhotonEnergy(double relativeEnergy,double harmonic) {
    if(!(relativeEnergy<0.0)) return std::numeric_limits<double>::quiet_NaN();
    const double binding=pairBindingEnergy(activePair);
    const double level=std::sqrt(binding/(-relativeEnergy));
    const double lower=actionRuleLowerLevel(level,harmonic);
    if(!std::isfinite(lower)) return 0.0;
    double gap=modeBeatEnergy(binding,level,lower);
    const double invariant=(firstMass+secondMass)*c*c+relativeEnergy;
    if(invariant>0.0) gap-=gap*gap/(2.0*invariant);
    return gap;
}

// E1 RATES FROM THE MATRIX ELEMENT OF THE EBK WAVE (audit 734; default,
// CREM_E1_CLASSICAL_RATE=1 restores the mode / midpoint rates of 560, 585, 410
// and 613).  The wave of principle I (phase S/hbar, Maslov -pi/2 at each turning
// point, Langer (l + 1/2)^2/r^2, EBK energy -1/(2 n^2) in pair units) written
// uniformly across both turning points by mapping it onto the harmonic
// oscillator (audit 733): sigma(r) from int_{r1}^{r} sqrt Q dr =
// int_{-s0}^{sigma} sqrt(s0^2 - s^2) ds, s0^2 = 2 n_r + 1, u = (dsigma/dr)^{-1/2}
// phi_{n_r}(sigma).  Radial element R = int u u' r dr (pair Bohr radii); rate
// A = (4/3) k omega^3 (l_>/(2 l + 1)) (R a_pair)^2/(hbar c^3).  Offline (733):
// elements 0.1-0.5 % of QM, tau(2p) hydrogen 1.608 ns against 1.600(4) measured.
inline bool e1EbkRate() {
    static const bool on=std::getenv("CREM_E1_CLASSICAL_RATE")==nullptr;
    return on;
}
// Audit 742 (print only): CREM_LEVEL_WINDOW_CENSUS=1 counts the calls inside and
// outside the EBK window |level - n| < 0.05 and prints LEVEL_WINDOW742 at exit.
struct LevelWindowCensus742 {
    bool on=std::getenv("CREM_LEVEL_WINDOW_CENSUS")!=nullptr;
    std::atomic<long> in{0}, out{0}, hist[6]{};
    std::atomic<long> outBelow2{0}, outBelow3{0};
    double outMin=1e300, outMax=0.0; std::mutex m;
    void add(double level,int n) {
        const double d=std::abs(level-n);
        const int b=d<1e-9?0:d<1e-6?1:d<1e-3?2:d<0.05?3:d<0.15?4:5;
        ++hist[b];
        if(n>=1&&d<0.05) { ++in; return; }
        ++out; if(level<2.0) ++outBelow2; if(level<3.0) ++outBelow3;
        std::lock_guard<std::mutex> g(m); outMin=std::min(outMin,level); outMax=std::max(outMax,level);
    }
    ~LevelWindowCensus742() {
        if(!on) return;
        std::fprintf(stderr,"LEVEL_WINDOW742 in %ld out %ld out<2 %ld out<3 %ld outRange %.6g %.6g"
            " hist(<1e-9,<1e-6,<1e-3,<0.05,<0.15,rest) %ld %ld %ld %ld %ld %ld\n",
            in.load(),out.load(),outBelow2.load(),outBelow3.load(),out.load()?outMin:0.0,outMax,
            hist[0].load(),hist[1].load(),hist[2].load(),hist[3].load(),hist[4].load(),hist[5].load());
    }
};
inline LevelWindowCensus742& levelWindowCensus742() { static LevelWindowCensus742 c; return c; }
inline bool ebkNearestLevel(double level,int& n) {
    n=static_cast<int>(std::lround(level));
    static LevelWindowCensus742& census=levelWindowCensus742();
    if(census.on) census.add(level,n);
    return n>=1&&std::abs(level-n)<0.05;
}
inline double ebkHermiteFunction(int k,double x) {
    double h0=std::pow(pi,-0.25)*std::exp(-0.5*x*x);
    if(k==0) return h0;
    double h1=std::sqrt(2.0)*x*h0;
    for(int j=1;j<k;++j) {
        const double h2=std::sqrt(2.0/(j+1))*x*h1-std::sqrt(double(j)/(j+1))*h0;
        h0=h1; h1=h2;
    }
    return h1;
}
// u(r) of state (n, l) on the grid r (pair units), normalized.
inline std::vector<double> ebkRadialWave(int n,int l,const std::vector<double>& r) {
    const double E=-0.5/(double(n)*n), L2=(l+0.5)*(l+0.5);
    const int nr=n-l-1; const double s0=std::sqrt(2.0*nr+1.0);
    const size_t M=r.size();
    std::vector<double> Q(M), C(M,0.0);
    for(size_t i=0;i<M;++i) Q[i]=2.0*E+2.0/r[i]-L2/(r[i]*r[i]);
    for(size_t i=1;i<M;++i)
        C[i]=C[i-1]+0.5*(std::sqrt(std::abs(Q[i]))+std::sqrt(std::abs(Q[i-1])))*(r[i]-r[i-1]);
    const double disc=std::sqrt(1.0+2.0*E*L2);
    const double r1=(1.0-disc)/(-2.0*E), r2=(1.0+disc)/(-2.0*E);
    auto interpC=[&](double x){
        const size_t k=std::upper_bound(r.begin(),r.end(),x)-r.begin();
        const size_t a=k==0?0:k-1, b=std::min(k,M-1);
        if(a==b) return C[a];
        return C[a]+(C[b]-C[a])*(x-r[a])/(r[b]-r[a]);
    };
    const double C1=interpC(r1), C2=interpC(r2), Phi=C2-C1;
    // tables: F(sigma) on [-s0, s0], G(sigma) on [s0, s0 + 200]
    const int NF=40001, NG=40001;
    std::vector<double> st(NF), F(NF), sg(NG), G(NG);
    for(int i=0;i<NF;++i) {
        const double x=-s0+2.0*s0*i/(NF-1); st[i]=x;
        F[i]=0.5*(x*std::sqrt(std::max(0.0,s0*s0-x*x))+s0*s0*std::asin(std::max(-1.0,std::min(1.0,x/s0))))+pi*s0*s0/4.0;
    }
    for(int i=0;i<NG;++i) {
        const double x=s0+(i==0?0.0:std::exp(std::log(1.0e-9)+(std::log(200.0)-std::log(1.0e-9))*(i-1)/(NG-2)));
        sg[i]=x; G[i]=0.5*(x*std::sqrt(std::max(0.0,x*x-s0*s0))-s0*s0*std::acosh(std::max(1.0,x/s0)));
    }
    auto inv=[](const std::vector<double>& y,const std::vector<double>& x,double v){
        if(v<=y.front()) return x.front();
        if(v>=y.back()) return x.back();
        const size_t k=std::upper_bound(y.begin(),y.end(),v)-y.begin();
        return x[k-1]+(x[k]-x[k-1])*(v-y[k-1])/(y[k]-y[k-1]);
    };
    std::vector<double> sig(M), u(M);
    for(size_t i=0;i<M;++i) {
        if(r[i]<r1) sig[i]=-inv(G,sg,C1-C[i]);
        else if(r[i]>r2) sig[i]=inv(G,sg,C[i]-C2);
        else sig[i]=inv(F,st,(C[i]-C1)*(pi*s0*s0/2.0)/Phi);
    }
    double norm=0.0;
    for(size_t i=0;i<M;++i) {
        const size_t a=i==0?0:i-1, b=std::min(i+1,M-1);
        const double ds=std::abs((sig[b]-sig[a])/(r[b]-r[a]));
        u[i]=ds>0.0?ebkHermiteFunction(nr,sig[i])/std::sqrt(ds):0.0;
        if(!std::isfinite(u[i])) u[i]=0.0;
    }
    for(size_t i=1;i<M;++i) norm+=0.5*(u[i]*u[i]+u[i-1]*u[i-1])*(r[i]-r[i-1]);
    const double f=1.0/std::sqrt(norm);
    for(double& x: u) x*=f;
    return u;
}
// ORDER hbar^2 OF THE EBK WAVE (audit 738; default, CREM_EBK_ORDER0=1 restores
// the order-0 wave above).  The uniform mapping u = sigma'^{-1/2} phi(sigma) is
// exact when sigma'^2 (s0^2 - sigma^2) = Q_true + D[sigma], Q_true = 2E + 2/r -
// l(l+1)/r^2, D = sigma'^{1/2} (sigma'^{-1/2})'' (Schwarzian term).  Order 0 takes
// D = -1/4r^2 (Langer).  Order hbar^2 (audit 737): D from the order-0 sigma in
// closed form (h = ln(Q_L/Gamma), D = h'^2/16 - h''/4), Q_1 = Q_L + eta/r^2 with
// eta = 1/4 + r^2 D, and the mapping repeated with Q_1 (phase scaled between the
// turning points only, recipe of 733).  Phase integrals in singularity-free
// variables with Gauss-Legendre between grid nodes; the oscillator action is
// inverted exactly.  Offline (737): E1 elements ~1e-4 of QM, tau(2p) 1.5957 ns.
inline bool ebkOrder0Wave() {
    static const bool on=std::getenv("CREM_EBK_ORDER0")!=nullptr;
    return on;
}
namespace ebk1 {
inline double gl8(const std::function<double(double)>& f,double a,double b) {
    static const double x[4]={0.1834346424956498,0.5255324099163290,0.7966664774136267,0.9602898564975363};
    static const double w[4]={0.3626837833783620,0.3137066458778873,0.2223810344533745,0.1012285362903763};
    const double m=0.5*(a+b), h=0.5*(b-a);
    double s=0.0;
    for(int i=0;i<4;++i) s+=w[i]*(f(m-h*x[i])+f(m+h*x[i]));
    return s*h;
}
inline double integ(const std::function<double(double)>& f,double a,double b,double hmax) {
    const int k=std::max(1,static_cast<int>(std::ceil(std::abs(b-a)/hmax)));
    double s=0.0;
    for(int i=0;i<k;++i) s+=gl8(f,a+(b-a)*i/k,a+(b-a)*(i+1)/k);
    return s;
}
// solve f(x) = T, f ~ (4/3) x^3 near 0 (monotone), Newton on f^{1/3}
inline double solveCubicLike(double T,double x0,double (*f)(double),double (*fp)(double)) {
    if(T<=0.0) return 0.0;
    const double T3=std::cbrt(T);
    double x=x0;
    for(int it=0;it<60;++it) {
        const double fx=f(x);
        double d;
        if(fx<=0.0) d=0.5*x;
        else { const double c=std::cbrt(fx); d=(c-T3)/(fp(x)/(3.0*c*c)); }
        x=std::max(x-d,0.1*x);
        if(std::abs(d)<=1e-15*std::max(1.0,x)) break;
    }
    return x;
}
inline double fA(double x){ return x<1e-3? (4.0/3.0)*x*x*x-(4.0/15.0)*std::pow(x,5)+(8.0/315.0)*std::pow(x,7) : 2.0*x-std::sin(2.0*x); }
inline double fAp(double x){ const double s=std::sin(x); return 4.0*s*s; }
inline double fB(double x){ return x<1e-3? (4.0/3.0)*x*x*x+(4.0/15.0)*std::pow(x,5)+(8.0/315.0)*std::pow(x,7) : std::sinh(2.0*x)-2.0*x; }
inline double fBp(double x){ const double s=std::sinh(x); return 4.0*s*s; }
// action F in [0, pi s0^2/2] from r1 -> sigma, Gamma
inline void invAllowed(double F,double s0,double& sig,double& Gam) {
    const double T=4.0*F/(s0*s0); const bool up=T>pi;
    const double Ts=std::min(pi,std::max(0.0,up?2.0*pi-T:T));
    const double e0=std::min(pi/2,std::max(1e-12,std::cbrt(0.75*Ts)));
    const double e=solveCubicLike(Ts,e0,fA,fAp);
    sig=up?s0*std::cos(e):-s0*std::cos(e);
    const double se=std::sin(e); Gam=s0*s0*se*se;
}
// action G >= 0 beyond a turning point -> |sigma|, Gamma
inline void invForbidden(double G,double s0,double& sig,double& Gam) {
    const double T=4.0*G/(s0*s0);
    const double p0=std::max(1e-12,T<1.0?std::cbrt(0.75*T):0.5*std::asinh(0.5*T+1.0)+0.3);
    const double p=solveCubicLike(T,p0,fB,fBp);
    sig=s0*std::cosh(p);
    const double sp=std::sinh(p); Gam=-s0*s0*sp*sp;
}
// sigma(r) (and Gamma) on the grid for a given Q with turning points r1 < r2; phase scaled
// between the turning points only; returns the phase check Phi/(pi s0^2/2)
inline double mapping(const std::function<double(double)>& Q,double r1,double r2,int nr,
                      const std::vector<double>& r,std::vector<double>& sig,std::vector<double>& Gam) {
    const double s0=std::sqrt(2.0*nr+1.0);
    const size_t M=r.size();
    sig.assign(M,0.0); Gam.assign(M,0.0);
    const double half=0.5*(r2-r1);
    auto gin=[&](double th){ const double x=r1+half*(1.0-std::cos(th)); return std::sqrt(std::max(Q(x),0.0))*half*std::sin(th); };
    const double hth=pi/4000.0;
    const double Phi=integ(gin,0.0,pi,hth);
    const double scale=(pi*s0*s0/2.0)/Phi;
    // inside
    { double th0=0.0, C=0.0;
      for(size_t i=0;i<M;++i) { if(r[i]<r1||r[i]>r2) continue;
        const double th=std::acos(std::max(-1.0,std::min(1.0,1.0-(r[i]-r1)/half)));
        C+=integ(gin,th0,th,hth); th0=th;
        invAllowed(C*scale,s0,sig[i],Gam[i]); } }
    // outside
    { auto go=[&](double t){ return std::sqrt(std::max(-Q(r2+t*t),0.0))*2.0*t; };
      const double ht=std::sqrt(std::max(r.back()-r2,1.0))/4000.0;
      double t0=0.0, C=0.0;
      for(size_t i=0;i<M;++i) { if(r[i]<=r2) continue;
        const double t=std::sqrt(r[i]-r2); C+=integ(go,t0,t,ht); t0=t;
        double s; invForbidden(C,s0,s,Gam[i]); sig[i]=s; } }
    // inner forbidden: from r1 downward
    { auto gi=[&](double t){ return std::sqrt(std::max(-Q(r1-t*t),0.0))*2.0*t; };
      auto gl=[&](double y){ const double x=std::exp(-y); return std::sqrt(std::max(-Q(x),0.0))*x; };
      const double tm=std::sqrt(0.5*r1), ht=tm/4000.0, y0=-std::log(0.5*r1);
      const double Chalf=integ(gi,0.0,tm,ht);
      double t0=0.0, C=0.0, ylast=y0, Cl=Chalf;
      for(size_t k=M;k-->0;) { if(r[k]>=r1) continue;
        double Ck;
        if(r[k]>=0.5*r1) { const double t=std::sqrt(r1-r[k]); C+=integ(gi,t0,t,ht); t0=t; Ck=C; }
        else { const double y=-std::log(r[k]); Cl+=integ(gl,ylast,y,0.01); ylast=y; Ck=Cl; }
        double s; invForbidden(Ck,s0,s,Gam[k]); sig[k]=-s; } }
    return Phi/(pi*s0*s0/2.0);
}
// C-infinity taper fill of y near the turning points (|x| < win r_t from a cubic fit on [win, 6 win] r_t)
inline void smoothFill(const std::vector<double>& r,std::vector<double>& y,double rt,double win) {
    const double w=win*rt;
    double A[4][5]={{0}};
    for(size_t i=0;i<r.size();++i) { const double ax=std::abs(r[i]-rt);
        if(ax<w||ax>=6*w||!std::isfinite(y[i])) continue;
        const double x=(r[i]-rt)/w; double p[4]={1,x,x*x,x*x*x};
        for(int a=0;a<4;++a){ for(int b=0;b<4;++b) A[a][b]+=p[a]*p[b]; A[a][4]+=p[a]*y[i]; } }
    for(int c=0;c<4;++c) { int pv=c; for(int a=c+1;a<4;++a) if(std::abs(A[a][c])>std::abs(A[pv][c])) pv=a;
        for(int b=0;b<5;++b) std::swap(A[c][b],A[pv][b]);
        for(int a=0;a<4;++a) if(a!=c) { const double f=A[a][c]/A[c][c]; for(int b=c;b<5;++b) A[a][b]-=f*A[c][b]; } }
    double cf[4]; for(int c=0;c<4;++c) cf[c]=A[c][4]/A[c][c];
    for(size_t i=0;i<r.size();++i) { const double ax=std::abs(r[i]-rt); if(ax>=4*w) continue;
        const double x=(r[i]-rt)/w, pv=cf[0]+x*(cf[1]+x*(cf[2]+x*cf[3]));
        const double t=std::min(1.0,std::max(0.0,(ax-w)/(3*w)));
        const double b=t<=0.0?1.0:(t>=1.0?0.0:1.0/(1.0+std::exp(std::max(-700.0,std::min(700.0,1.0/(1.0-t)-1.0/t)))));
        y[i]=std::isfinite(y[i])?(1.0-b)*y[i]+b*pv:pv; }
}
inline double findRoot(const std::function<double(double)>& Q,double lo,double hi,double guess) {
    const int N=4001; double best=-1.0, xa=0, xb=0; double xp=lo, vp=Q(lo);
    for(int i=1;i<N;++i) { const double x=lo+(hi-lo)*i/(N-1), v=Q(x);
        if((v>0)!=(vp>0)) { const double m=0.5*(x+xp); if(best<0||std::abs(m-guess)<std::abs(best-guess)) { best=m; xa=xp; xb=x; } }
        xp=x; vp=v; }
    double fa=Q(xa);
    for(int it=0;it<200;++it) { const double m=0.5*(xa+xb), fm=Q(m); if((fm>0)==(fa>0)) { xa=m; fa=fm; } else xb=m; if(xb-xa<1e-15*xb) break; }
    return 0.5*(xa+xb);
}
} // namespace ebk1
// u(r) of state (n, l), order hbar^2, on the grid r = x^2 (x uniform), normalized.
inline std::vector<double> ebkRadialWave1(int n,int l,const std::vector<double>& r,double* phase=nullptr) {
    const double E=-0.5/(double(n)*n), L2=(l+0.5)*(l+0.5);
    const int nr=n-l-1;
    const size_t M=r.size();
    auto QL=[&](double x){ return 2.0*E+2.0/x-L2/(x*x); };
    const double disc=std::sqrt(1.0+2.0*E*L2);
    const double r1=(1.0-disc)/(-2.0*E), r2=(1.0+disc)/(-2.0*E);
    std::vector<double> sig, Gam;
    ebk1::mapping(QL,r1,r2,nr,r,sig,Gam);
    std::vector<double> D(M);
    for(size_t i=0;i<M;++i) {
        const double x=r[i], Q=QL(x), Qp=-2.0/(x*x)+2.0*L2/(x*x*x), Qpp=4.0/(x*x*x)-6.0*L2/(x*x*x*x);
        const double G=Gam[i], sg=sig[i];
        const double sp=std::sqrt(std::abs(Q/G));
        const double hp=Qp/Q+2.0*sg*sp/G, spp=0.5*hp*sp;
        const double hpp=Qpp/Q-(Qp/Q)*(Qp/Q)+2.0*sp*sp/G+2.0*sg*spp/G+4.0*sg*sg*sp*sp/(G*G);
        D[i]=hp*hp/16.0-hpp/4.0;
    }
    ebk1::smoothFill(r,D,r1,2e-3); ebk1::smoothFill(r,D,r2,2e-3);
    std::vector<double> eta(M);
    for(size_t i=0;i<M;++i) eta[i]=0.25+r[i]*r[i]*D[i];
    const double x0=std::sqrt(r.front()), dx=(std::sqrt(r.back())-x0)/(M-1);
    auto etaAt=[&](double rr){
        const double s=(std::sqrt(rr)-x0)/dx;
        long k=static_cast<long>(std::floor(s))-1; k=std::max(0L,std::min(k,static_cast<long>(M)-4));
        const double t=s-k; double v=0.0;
        for(int a=0;a<4;++a){ double c=1.0; for(int b=0;b<4;++b) if(b!=a) c*=(t-b)/double(a-b); v+=c*eta[k+a]; }
        return v; };
    auto Q1=[&](double x){ return QL(x)+etaAt(x)/(x*x); };
    const double mid=0.5*(r1+r2);
    const double q1=ebk1::findRoot(Q1,0.5*r1,mid,r1), q2=ebk1::findRoot(Q1,mid,1.5*r2,r2);
    const double ph=ebk1::mapping(Q1,q1,q2,nr,r,sig,Gam);
    if(phase) *phase=ph;
    std::vector<double> u(M);
    double norm=0.0;
    for(size_t i=0;i<M;++i) {
        const size_t a=i==0?0:i-1, b=std::min(i+1,M-1);
        const double ds=std::abs((sig[b]-sig[a])/(r[b]-r[a]));
        u[i]=ds>0.0?ebkHermiteFunction(nr,sig[i])/std::sqrt(ds):0.0;
        if(!std::isfinite(u[i])) u[i]=0.0;
    }
    for(size_t i=1;i<M;++i) norm+=0.5*(u[i]*u[i]+u[i-1]*u[i-1])*(r[i]-r[i-1]);
    const double f=1.0/std::sqrt(norm);
    for(double& x: u) x*=f;
    return u;
}
// power = 1: the E1 element (734); power = 2: the E2 element int u u' r^2 dr
// (audit 736), same grid and wave.
inline double ebkRadialElement(int n,int l,int n2,int l2,int power=1) {
    static std::mutex mtx;
    static std::map<std::array<int,6>,double> cache;
    const int order=ebkOrder0Wave()?0:1;
    const std::array<int,6> key{n,l,n2,l2,power,order};
    { std::lock_guard<std::mutex> g(mtx); auto it=cache.find(key); if(it!=cache.end()) return it->second; }
    const int nmax=std::max(n,n2);
    const double rmax=3.0*nmax*nmax+60.0;
    const int M=60000+4000*nmax;
    std::vector<double> r(M);
    const double xmin=1.0e-4, xmax=std::sqrt(rmax);
    for(int i=0;i<M;++i) { const double x=xmin+(xmax-xmin)*i/(M-1); r[i]=x*x; }
    const std::vector<double> a=order==0?ebkRadialWave(n,l,r):ebkRadialWave1(n,l,r),
                              b=order==0?ebkRadialWave(n2,l2,r):ebkRadialWave1(n2,l2,r);
    double R=0.0;
    if(power==1)
        for(int i=1;i<M;++i) R+=0.5*(a[i]*b[i]*r[i]+a[i-1]*b[i-1]*r[i-1])*(r[i]-r[i-1]);
    else
        for(int i=1;i<M;++i) R+=0.5*(a[i]*b[i]*std::pow(r[i],power)
                                     +a[i-1]*b[i-1]*std::pow(r[i-1],power))*(r[i]-r[i-1]);
    R=std::abs(R);
    if(std::getenv("CREM_EBK_TRACE")) {
        if(power==1)
            std::fprintf(stderr,"EBK_TRACE R %d %d -> %d %d = %.9f\n",n,l,n2,l2,R);
        else
            std::fprintf(stderr,"EBK_TRACE R^%d %d %d -> %d %d = %.9f\n",power,n,l,n2,l2,R);
    }
    std::lock_guard<std::mutex> g(mtx); cache[key]=R;
    return R;
}
// Rate [1/s] of nl -> n'l' (Delta l = +-1) for the active pair.
inline double ebkE1Rate(int n,int l,int n2,int l2) {
    const double aPair=pairBohrRadius(activePair), binding=pairBindingEnergy(activePair);
    const double omega=modeBeatEnergy(binding,double(n),double(n2))/hbar;
    const double R=ebkRadialElement(n,l,n2,l2)*aPair;
    const int lg=std::max(l,l2);
    return (4.0/3.0)*pairCoulombStrength*omega*omega*omega*(double(lg)/(2.0*l+1.0))*R*R/(hbar*c*c*c);
}
// Total Delta l = -1 rate of an l >= 1 state (n' = l .. n - 1); ok = integer level.
inline double ebkDownRateTotal(double level,double angularHbar,bool& ok) {
    int n=0; ok=false;
    const int l=static_cast<int>(std::floor(angularHbar+1.0e-6));
    if(!e1EbkRate()||l<1||!ebkNearestLevel(level,n)||n-1<l) return 0.0;
    double t=0.0;
    for(int n2=l;n2<=n-1;++n2) t+=ebkE1Rate(n,l,n2,l-1);
    ok=true;
    return t;
}

// E2 RATES FROM THE r^2 ELEMENT OF THE EBK WAVE (audit 736; default,
// CREM_E2_CLASSICAL_RATE=1 restores the classical quadrupole count of 396 and
// the s-state midpoint modes of 583).  Same wave as E1 (734); offline (735) the
// r^2 elements are 0.04-0.57 % of QM, while the classical count was ~29 % low
// in hydrogen 3d.  A = k q_Q^2 omega^5 G (R2 a_pair^2)^2/(90 hbar c^5), q_Q the
// pair's quadrupole charge, G = sum_{m', ij} |<l' m'| 3 n_i n_j - delta_ij
// |l m>|^2 = 6 (2l' + 1) (l 2 l'; 0 0 0)^2.  Zero for a pair without a
// quadrupole (e+e-).
inline bool e2EbkRate() {
    static const bool on=std::getenv("CREM_E2_CLASSICAL_RATE")==nullptr;
    return on;
}
inline double quadrupoleAngularSum(int l,int l2) {
    double t=0.0;   // (l 2 l'; 0 0 0)^2
    if(l2==l+2) t=3.0*(l+1.0)*(l+2.0)/(2.0*(2.0*l+1.0)*(2.0*l+3.0)*(2.0*l+5.0));
    else if(l2==l&&l>=1) t=l*(l+1.0)/((2.0*l-1.0)*(2.0*l+1.0)*(2.0*l+3.0));
    else if(l2==l-2&&l>=2) t=3.0*l*(l-1.0)/(2.0*(2.0*l-3.0)*(2.0*l-1.0)*(2.0*l+1.0));
    return 6.0*(2.0*l2+1.0)*t;
}
inline double ebkE2Rate(int n,int l,int n2,int l2) {
    const double qQ=pairQuadrupoleCharge(firstCharge,firstMass,secondCharge,secondMass);
    if(qQ==0.0||n2>=n) return 0.0;
    const double G=quadrupoleAngularSum(l,l2);
    if(!(G>0.0)) return 0.0;
    const double aPair=pairBohrRadius(activePair), binding=pairBindingEnergy(activePair);
    const double omega=modeBeatEnergy(binding,double(n),double(n2))/hbar;
    const double R2=ebkRadialElement(n,l,n2,l2,2)*aPair*aPair;
    return coulomb*qQ*qQ*std::pow(omega,5)*G*R2*R2/(90.0*hbar*std::pow(c,5));
}
// E2 channels of an l >= 1 state at an integer level: l' = l - 2, l, l + 2,
// n' = l' + 1 .. n - 1.  ok = integer level, l >= 1 and the rule on.
struct EbkQuadrupoleChannel { int n2; int l2; double rate; };
inline std::vector<EbkQuadrupoleChannel> ebkQuadrupoleChannels(double level,
        double angularHbar,bool& ok) {
    std::vector<EbkQuadrupoleChannel> ch;
    int n=0; ok=false;
    const int l=static_cast<int>(std::floor(angularHbar+1.0e-6));
    if(!e2EbkRate()||l<1||!ebkNearestLevel(level,n)||n-1<l) return ch;
    if(pairQuadrupoleCharge(firstCharge,firstMass,secondCharge,secondMass)==0.0) return ch;
    for(int l2: {l-2,l,l+2}) {
        if(l2<0) continue;
        for(int n2=l2+1;n2<=n-1;++n2) ch.push_back({n2,l2,ebkE2Rate(n,l,n2,l2)});
    }
    ok=true;
    return ch;
}
// (k, m) of a drawn channel: k = n - n', m = l - l' (photonOrbitalTransferHbar).
inline QuadrupoleHarmonic drawEbkQuadrupoleChannel(
        const std::vector<EbkQuadrupoleChannel>& ch,double total,double level,
        double angularHbar,double uniform) {
    const int n=static_cast<int>(std::lround(level));
    const int l=static_cast<int>(std::floor(angularHbar+1.0e-6));
    const double u=uniform*total;
    double acc=0.0;
    for(const auto& x: ch) {
        acc+=x.rate;
        if(u<acc) return QuadrupoleHarmonic{n-x.n2,l-x.l2,0.0};
    }
    return QuadrupoleHarmonic{n-ch.back().n2,l-ch.back().l2,0.0};
}

// M1 RATE FROM THE SPIN WAVE (audit 736; default, CREM_M1_CLASSICAL_RATE=1
// restores the classically precessing coherent moment of 397 / 468 / 469).  The
// secular path's M1 photon is a spin flip (397).  Its rate is the rate of the
// transition the flip performs: from the coupled triplet of two spins 1/2 to
// the singlet below, A = mu0 omega^3 sum|<f|mu|i>|^2/(3 pi hbar c^3), with
// sum|<f|mu|i>|^2 = (gamma_1 - gamma_2)^2 hbar^2/4 -- the single-spin element
// of the spin wave (735: |<m-1|S_-|m>|^2 from the length S + 1/2 and the
// midpoint projection m - 1/2, exact) with the coupling weight of 1/2 x 1/2 ->
// 0 (6j, imported as in 631); the same sum at any l (L a spectator, by
// completeness over the singlet).  omega = Delta U/hbar, the energy the flip
// releases; no lower state (Delta U <= 0) -> rate 0.  Checks: hydrogen 21 cm
// 2.8755e-15 1/s, Ps 1^3S1 -> 1^1S0 3.38e-8 1/s (735).  The mechanical path's
// M1 photon takes an orbital quantum (n -> n'): the M1 operator does not act on
// r, so its element between levels vanishes and the rate there is 0.
inline bool m1SpinWaveRate() {
    static const bool on=std::getenv("CREM_M1_CLASSICAL_RATE")==nullptr;
    return on;
}
inline double spinWaveM1Rate(double flipEnergy) {
    if(!(flipEnergy>0.0)||!std::isfinite(flipEnergy)) return 0.0;
    const double omega=flipEnergy/hbar;
    const double dg=firstGyromagneticRatioOf()-secondGyromagneticRatioOf();
    return mu0*omega*omega*omega*hbar*dg*dg/(12.0*pi*c*c*c);
}

// S-STATE PHOTON RATE FROM THE COUNTER-ROTATING MODE AT THE MIDPOINT ORBIT (audit
// 560, the author's rule; default, CREM_NO_S_MIDPOINT_RATE=1 restores the net
// torque f(e) P/(hbar omega)).  A photon from an s state is the counter-rotating
// mode of the orbit's E1 field (import 2, Delta l = +1).  Counted on the orbit of
// rule B's midpoint, n_m = (n + n')/2 with L = hbar (between the Langer 1/2 and
// 3/2), it takes the whole share of the channel ns -> n'p, since the co-rotating
// mode does not fit the grid (l' = -1): weight 2.  Rate of the channel s = n - n':
// A = 2 (2/3) k omega^3 |c_s^-|^2/(hbar c^3), omega = s omega_orb(n_m), c_s^- the
// counter-rotating Fourier component of the Kepler dipole.  Hydrogen 3s-6s: 0.976
// / 1.016 / 1.066 / 1.123 x the exact lifetimes (tempo_e1_punkt_srodkowy.py); the
// channels ns -> (n-1)p 0.99-1.02 (the drift at high n is the large Delta n).
inline double counterRotatingModeAmplitude(double nOrbit,double lHbar,int s) {
    const int N=8192;
    const double a=nOrbit*nOrbit;
    const double e=std::sqrt(std::max(0.0,1.0-(lHbar/nOrbit)*(lHbar/nOrbit)));
    const double b=a*std::sqrt(std::max(0.0,1.0-e*e));
    double re=0.0, im=0.0;
    for(int i=0;i<N;++i) {
        const double u=(i+0.5)*2.0*pi/N;
        const double M=u-e*std::sin(u), w=(1.0-e*std::cos(u))/N;
        const double zr=a*(std::cos(u)-e), zi=b*std::sin(u);
        const double cr=std::cos(s*M), ci=std::sin(s*M);   // z e^{+i s M}
        re+=(zr*cr-zi*ci)*w; im+=(zr*ci+zi*cr)*w;
    }
    return std::sqrt(re*re+im*im);
}
inline bool sStateMidpointRate() {
    static const bool on=std::getenv("CREM_NO_S_MIDPOINT_RATE")==nullptr;
    return on;
}
// Channel rates [1/s] of an s state at level n (s = 1 .. n - 2), pair units.
inline std::vector<double> sStateChannelRates(double level) {
    std::vector<double> rates;
    { int n=0;   // audit 734: EBK-wave rates at an integer level
      if(e1EbkRate()&&ebkNearestLevel(level,n)) {
          for(int s=1;n-s>=2;++s) rates.push_back(ebkE1Rate(n,0,n-s,1));
          return rates;
      } }
    const double aPair=pairBohrRadius(activePair), binding=pairBindingEnergy(activePair);
    for(int s=1;level-s>=2.0-1.0e-6;++s) {
        const double nm=level-0.5*s;
        const double amp=counterRotatingModeAmplitude(nm,1.0,s)*aPair;
        const double omega=s*2.0*binding/(hbar*nm*nm*nm);
        rates.push_back(2.0*(2.0/3.0)*pairCoulombStrength*omega*omega*omega*amp*amp
                        /(hbar*c*c*c));
    }
    return rates;
}

// DELTA l = +1 CHANNELS FROM l >= 1 (audit 585; default, CREM_NO_UP_CHANNELS=1
// restores 584, where a state with |L| >= hbar only ever lost hbar).  The same
// rule as the s states above: the photon nl -> n'(l+1) is the counter-rotating
// mode of the orbit's E1 field at the rule-B midpoint n_m = (n + n')/2 with
// L_m = l + 1 (= l_>), weight w = 2 l_>/(2l + 1) = 2(l + 1)/(2l + 1) -- the QM
// angular factor over its classical limit 1/2 (audit 584; w = 2 at l = 0).
// Channels n' = l + 2 .. n - 1 (l + 1 must fit); none from n <= l + 2.  The
// Delta l = -1 count stays the co-rotating modes on the initial orbit: at the
// midpoint the large-Delta n channels fall short (3p 1.97x, audit 585e).
// Hydrogen, offline: all 36 states n <= 10 better or equal, max 6.2 %, the
// Delta l = +1 share 1.04-1.14 x QM (hyb585.txt).  Returned by s = n - n'
// (index s - 1), pair units; l = floor(L/hbar) for L = (l + 1/2) hbar.
// CHANNEL OF A Delta l = -1 PHOTON FROM l >= 1 (audit 613, variant A; default,
// CREM_DOWN_CHANNEL_HARMONICS=1 restores 612).  The total count stays the
// co-rotating modes on the initial Langer orbit (585), but 66-95 % of it lies in
// harmonics s >= n that have no QM channel and were clipped to the lowest level
// (612): the intermediate channels came out 0.02-0.29 x QM (np -> 2s, i.e. H-alpha
// from 3p, 0.087 instead of 0.118).  The channel n' = l .. n - 1 is drawn from
// the rule-B midpoint at the geometric mean n_m = sqrt(n n') (599, variant G),
// share ~ c_s^+(n_m, L = l)^2 (s/n_m^3)^3, s = n - n': branchings of p, d, f
// (n <= 8) within 0.016 of QM, lifetimes unchanged (var613.txt).
inline double coRotatingModeAmplitude(double nOrbit,double lHbar,int s) {
    const int N=8192;
    const double a=nOrbit*nOrbit;
    const double e=std::sqrt(std::max(0.0,1.0-(lHbar/nOrbit)*(lHbar/nOrbit)));
    const double b=a*std::sqrt(std::max(0.0,1.0-e*e));
    double re=0.0, im=0.0;
    for(int i=0;i<N;++i) {
        const double u=(i+0.5)*2.0*pi/N;
        const double M=u-e*std::sin(u), w=(1.0-e*std::cos(u))/N;
        const double zr=a*(std::cos(u)-e), zi=b*std::sin(u);
        const double cr=std::cos(s*M), ci=-std::sin(s*M);   // z e^{-i s M}
        re+=(zr*cr-zi*ci)*w; im+=(zr*ci+zi*cr)*w;
    }
    return std::sqrt(re*re+im*im);
}
inline bool downChannelRule() {
    static const bool on=std::getenv("CREM_DOWN_CHANNEL_HARMONICS")==nullptr;
    return on;
}
// Shares of the channels n' = l .. n - 1 (index n' - l), unnormalized.
inline std::vector<double> downChannelShares(int n,int l) {
    std::vector<double> w;
    if(e1EbkRate()) {   // audit 734: shares = EBK-wave rates
        for(int n2=l;n2<=n-1;++n2) w.push_back(ebkE1Rate(n,l,n2,l-1));
        return w;
    }
    for(int n2=l;n2<=n-1;++n2) {
        const int s=n-n2; const double nm=std::sqrt(double(n)*n2);
        const double c=coRotatingModeAmplitude(nm,double(l),s), om=s/(nm*nm*nm);
        w.push_back(c*c*om*om*om);
    }
    return w;
}
inline bool upChannelRule() {
    static const bool on=std::getenv("CREM_NO_UP_CHANNELS")==nullptr;
    return on;
}
inline std::vector<double> upChannelRates(double level,double angularHbar) {
    std::vector<double> rates;
    const int l=static_cast<int>(std::floor(angularHbar+1.0e-6));
    if(l<1) return rates;
    { int n=0;   // audit 734: EBK-wave rates at an integer level
      if(e1EbkRate()&&ebkNearestLevel(level,n)) {
          for(int s=1;n-s>=l+2;++s) rates.push_back(ebkE1Rate(n,l,n-s,l+1));
          return rates;
      } }
    const double aPair=pairBohrRadius(activePair), binding=pairBindingEnergy(activePair);
    const double weight=2.0*(l+1)/(2.0*l+1.0);
    for(int s=1;level-s>=l+2.0-1.0e-6;++s) {
        const double nm=level-0.5*s;
        const double amp=counterRotatingModeAmplitude(nm,l+1.0,s)*aPair;
        const double omega=s*2.0*binding/(hbar*nm*nm*nm);
        rates.push_back(weight*(2.0/3.0)*pairCoulombStrength*omega*omega*omega*amp*amp
                        /(hbar*c*c*c));
    }
    return rates;
}

// S-STATE E2 FROM THE COUNTER-ROTATING QUADRUPOLE MODE AT THE MIDPOINT (audit
// 583; default, CREM_S_STATE_CLASSICAL_E2=1 restores the classical quadrupole
// count of audit 396 on the s orbit, which added 5.9 % (3s) / 2.3 % (4s) of
// hydrogen where the exact E2 rate is negligible).  An E2 photon from an s
// state is the m = -2 mode of the quadrupole (import 2; Delta l = +2, l' = 2),
// allowed only into levels that hold l' = 2 (n' = 3 .. n - 1), counted like the
// E1 photon of audit 560 on the rule-B midpoint orbit n_m = (n + n')/2 with
// L = 3/2 hbar (between the Langer 1/2 and 5/2), weight w = 2 l_>/(2 l + 1) = 4
// as in audits 577-579.  Mode power P = omega^6 k q_Q^2 |C_s|^2/(40 c^5), C_s
// the counter-rotating Fourier component of z^2 = (x + i y)^2; rate P/(hbar
// omega).  No channel from 3s.
inline double counterRotatingQuadrupoleModeAmplitude(double nOrbit,double lHbar,int s) {
    const int N=8192;
    const double a=nOrbit*nOrbit;
    const double e=std::sqrt(std::max(0.0,1.0-(lHbar/nOrbit)*(lHbar/nOrbit)));
    const double b=a*std::sqrt(std::max(0.0,1.0-e*e));
    double re=0.0, im=0.0;
    for(int i=0;i<N;++i) {
        const double u=(i+0.5)*2.0*pi/N;
        const double M=u-e*std::sin(u), w=(1.0-e*std::cos(u))/N;
        const double zr=a*(std::cos(u)-e), zi=b*std::sin(u);
        const double qr=zr*zr-zi*zi, qi=2.0*zr*zi;              // z^2
        const double cr=std::cos(s*M), ci=std::sin(s*M);        // z^2 e^{+i s M}
        re+=(qr*cr-qi*ci)*w; im+=(qr*ci+qi*cr)*w;
    }
    return std::sqrt(re*re+im*im);
}
inline bool sStateClassicalQuadrupole() {
    static const bool on=std::getenv("CREM_S_STATE_CLASSICAL_E2")!=nullptr;
    return on;
}
// E2 channel rates [1/s] of an s state, indexed by the harmonic s = n - n'
// (entry s - 1; zero where the level n' = n - s cannot hold l' = 2).
inline std::vector<double> sStateQuadrupoleChannelRates(double level) {
    std::vector<double> rates;
    const double aPair=pairBohrRadius(activePair), binding=pairBindingEnergy(activePair);
    const double qQ=pairQuadrupoleCharge(firstCharge,firstMass,secondCharge,secondMass);
    if(qQ==0.0) return rates;
    { int n=0;   // audit 736: EBK-wave rates at an integer level
      if(e2EbkRate()&&ebkNearestLevel(level,n)) {
          for(int s=1;n-s>=1;++s) rates.push_back(n-s>=3?ebkE2Rate(n,0,n-s,2):0.0);
          return rates;
      } }
    for(int s=1;level-s>=1.0-1.0e-6;++s) {
        const double finalLevel=level-s;
        if(finalLevel<3.0-1.0e-6) { rates.push_back(0.0); continue; }
        const double nm=level-0.5*s;
        const double amp=counterRotatingQuadrupoleModeAmplitude(nm,1.5,s)*aPair*aPair;
        const double omega=s*2.0*binding/(hbar*nm*nm*nm);
        const double power=std::pow(omega,6)*coulomb*qQ*qQ*amp*amp/(40.0*std::pow(c,5));
        rates.push_back(4.0*power/(hbar*omega));
    }
    return rates;
}

// THE MECHANICAL PATH ON THE PRODUCTION RULES (audit 624; default,
// CREM_MECHANICAL_LEGACY_RATES=1 restores the path's own rates of audit 410).
// A bound photon on this path is counted and placed by the same functions as on
// the secular path: s states from the counter-rotating midpoint modes (560) with
// their E2 channels (583), Delta l = +1 channels from l >= 1 (585), the Delta l
// = -1 channel n' from the G-midpoint shares (613), and an E2 photon from l >= 1
// counted with the Kepler quadrupole count factor and placed by its (k, m) draw.
// The Delta l = -1 count stays the instantaneous f(e) R(e) P/(hbar omega) of
// audit 410 (on the secular path the same count is orbit-averaged).
inline bool mechanicalLegacyRates() {
    static const bool on=std::getenv("CREM_MECHANICAL_LEGACY_RATES")!=nullptr;
    return on;
}

// Audit 708 (print only, CREM_LEVEL_WEIGHT_TRACE=1): the level n = sqrt(Ry/|E|)
// this path reads from conservativeParticleEnergy with the charge-dipole weight 1,
// against weight 0 (the conserved energy, audit 145), per reading site: 0 ladder
// window, 1 E1 count factor, 2 rule rates, 3 photon, 4 window length.  Summed
// per run and printed when the run ends.
inline bool levelWeightTrace() {
    static const bool on=std::getenv("CREM_LEVEL_WEIGHT_TRACE")!=nullptr;
    return on;
}
struct LevelWeightSites {
    long count[5]={}; double sum[5]={}, maxAbs[5]={};
    void record(int site,const State& x) {
        const double e1=conservativeParticleEnergy(x), e0=conservativeParticleEnergy(x,0.0);
        if(!(e1<0.0&&e0<0.0)) return;
        const double b=pairBindingEnergy(activePair);
        const double d=std::sqrt(b/(-e1))-std::sqrt(b/(-e0));
        ++count[site]; sum[site]+=d; maxAbs[site]=std::max(maxAbs[site],std::abs(d));
    }
    ~LevelWeightSites() {
        long total=0; for(long k: count) total+=k;
        if(!total) return;
        std::fprintf(stderr,"LEVELW708 run");
        for(int i=0;i<5;++i) std::fprintf(stderr," site%d %ld %.6e %.6e",i,count[i],
            count[i]?sum[i]/count[i]:0.0,maxAbs[i]);
        std::fprintf(stderr,"\n");
    }
};

inline MechanicalTrajectoryResult runMechanicalTrajectory(State s,
                                                    double observationTime,
                                                    double trajectoryCutoff,
                                                    const SimulationOptions& options,
                                                    ChargeRadiationReactionModel
                                                        reactionModel=gRadiationReactionModel) {
    const double reducedMass = firstMass * secondMass / (firstMass + secondMass);
    LevelWeightSites levelWeights;   // audit 708, prints only with CREM_LEVEL_WEIGHT_TRACE
    // Establish the covariant dipoles BEFORE anything samples the state.
    // A zero properDipole is the "not initialized yet" sentinel that
    // synchronizeCovariantDipoles() fills in on its first call, which used to
    // happen inside the first integration step.  Any frame interpolated
    // between the pre-step state (proper dipole still zero) and the post-step
    // state therefore came out scaled by the interpolation fraction:
    // interpolateDipole() carries the norm linearly, and a linear ramp from
    // zero is exactly the fraction.  The endpoint diagnostic then reported a
    // spurious |mu| drift of exactly 1 - frameInterval/dt on that one frame.
    // It stayed hidden only while dt happened to be smaller than the frame
    // interval, so the fraction clamped to 1; widening the orbit made dt
    // larger than the frame interval and the artefact appeared at 47%, 30%
    // and 86% for the three observation windows, matching that formula to
    // better than 0.1%.
    synchronizeCovariantDipoles(s);
    const int frameCount = std::max(2, options.frameCount);
    std::vector<Frame> frames;
    if (options.collectFrames) frames.reserve(frameCount + 1);
    const double frameInterval = observationTime / (frameCount - 1);
    double nextFrame = frameInterval;
    double minimumSeparation = separation(s);
    double maximumBeta = std::max(s.firstVelocity.norm(), s.secondVelocity.norm()) / c;
    double elapsedTime = s.time;
    double finalRadiatedEnergy = s.radiatedEnergy;
    SimulationOutcome outcome = SimulationOutcome::NumericalFailure;
    SimulationStopReason stopReason=SimulationStopReason::NumericalFailure;
    // maximumDepth is overridable (CREM_MAX_DEPTH) because it is the knob one
    // reaches for when a trajectory dies with reason=accuracy, and measuring
    // that it does NOT help is the useful result.
    //
    // MEASURED on the one ortho trajectory in twelve that fails this way at
    // --level 1 (it is a genuine accuracy stop, not a divergence: the state
    // stays finite and the error is bounded).  Raising the limit from 12 to
    // 16, i.e. four more halvings:
    //
    //     depth 12   dt 5.714e-25 s   achieved error 9.451e-4
    //     depth 16   dt 3.571e-26 s   achieved error 5.911e-5
    //
    // The error does fall, by 15.99 against a dt ratio of 16.00 -- so it
    // scales as dt^1.  A symmetric SECOND-order step judged by step doubling
    // should scale as dt^3, eight per halving and 4096 over four.  Getting
    // first order means the local error here is not the integrator's own
    // truncation; something in the force evaluation near the bottom is not
    // smoothing out as the step shrinks.  The retarded-history stencils and
    // the pole-limit dipole field are the candidates, neither confirmed.
    //
    // The practical consequence is that depth is a treadmill, not a fix: at
    // dt^1 each decade of error costs about 3.3 more levels and the work
    // doubles per level, and the trajectory fails at the bit-identical point
    // either way (same r = 1.056e-12 m, same specificEnergy = -8.7425e13).
    // 12 is therefore kept, and the failure is reported as a numerical
    // failure rather than papered over -- which is the right outcome: at
    // depth 12 the achieved error is 9.4e-4 against a 1e-5 tolerance, and
    // silently accepting that would be worse than discarding the trajectory.
    ClassicalTrajectoryEngine trajectory(s,
        // CREM_MECHANICAL_TOLERANCE (audit 401, measurement): 1e-5 by default.
        {.relativeTolerance=std::getenv("CREM_MECHANICAL_TOLERANCE")
             ?std::atof(std::getenv("CREM_MECHANICAL_TOLERANCE")):1.0e-5,
         .maximumDepth=(std::getenv("CREM_MAX_DEPTH")
             ?std::atoi(std::getenv("CREM_MAX_DEPTH")):12),
         .reactionModel=reactionModel,
         .computeOutwardFlux=options.radiatedEnergyBookkeeping,
         // Patrz Accuracy::useRetardedExternalForces: dotyczy WYLACZNIE
         // trybu stochastycznego, bo tylko on twierdzi, ze nic nie ciagnie
         // orbity miedzy fotonami.  Tryby ciagle maja reakcje domykajaca
         // czesc budzetu i ich ten przelacznik nie dotyczy.
         .useRetardedExternalForces=!gMeasurementConservativeForce   // audit 814: measurement only
             &&!(conservativeBetweenPhotonsEnabled()
               &&reactionModel==ChargeRadiationReactionModel
                   ::stochasticElectricDipole)});
    // Audit 719: the level n = sqrt(Ry/|E|) is read from the energy the integrated
    // sum conserves -- the charge-dipole weight 0 on the instantaneous sum (audits
    // 145, 708), the retarded-sector weight on the retarded one (as the ledger,
    // electrodynamics.hpp).  CREM_LEVEL_WEIGHT_ONE=1 restores weight 1 everywhere.
    static const bool levelWeightOne=std::getenv("CREM_LEVEL_WEIGHT_ONE")!=nullptr;
    const bool levelOnRetardedSum=!gMeasurementConservativeForce&&!(conservativeBetweenPhotonsEnabled()
        &&reactionModel==ChargeRadiationReactionModel::stochasticElectricDipole);
    const auto levelEnergy=[&](const State& x) {
        return conservativeParticleEnergy(x,levelWeightOne?1.0
            :(levelOnRetardedSum?retardedDipoleSectorWeight(x):0.0));
    };
    if (options.collectFrames) {
        frames.push_back(makeFrame(s));
        if (options.frameReady) options.frameReady(frames.back());
    }

    // Poisson-process bookkeeping for
    // ChargeRadiationReactionModel::stochasticElectricDipole, unused (and
    // costing nothing) for every other model.  Seeded from bits of the
    // INITIAL state, which is already seed-derived and unique per
    // trajectory/measurement-orbit call upstream -- no new seed parameter
    // needs threading through this function's signature.  Local to this one
    // call: correct, because a stochastic reaction-force run always drives
    // the trajectory through exactly one runMechanicalTrajectory call, never
    // split across several the way the CREM collapse estimator's checkpoint
    // loop splits a full collapse into many short measurement orbits.
    std::uint64_t stochasticPhotonStream=[&]() {
        std::uint64_t bits=0;
        auto mix=[&](double value) {
            std::uint64_t word;
            std::memcpy(&word,&value,sizeof(word));
            bits=stochasticPhotonHash64(bits^word);
        };
        mix(s.firstPosition.x); mix(s.firstPosition.y); mix(s.firstPosition.z);
        mix(s.firstVelocity.x); mix(s.secondVelocity.y); mix(s.time);
        if(options.photonStreamSeed!=0)
            bits=stochasticPhotonHash64(bits^options.photonStreamSeed);
        return bits;
    }();
    double stochasticHazard=0.0;
    double stochasticThreshold=drawEmissionThreshold(stochasticPhotonStream);
    // Audit 787: CREM_PHASE_THRESHOLD=1 -- the threshold set after a photon of a bound pair is -ln(M/2 pi), M the
    // mean anomaly of the relative Kepler orbit at that instant (the stream is still advanced, so later draws are
    // unchanged); unbound states keep the stream draw.  Prints "PHASE787 photon|refused t M U theta" at every new threshold.
    // CREM_PHASE_TRACE=1 prints the same line (theta = the threshold actually used) without changing it.
    static const bool phaseThreshold=std::getenv("CREM_PHASE_THRESHOLD")!=nullptr;
    static const bool phaseTrace=std::getenv("CREM_PHASE_TRACE")!=nullptr;
    const auto nextThreshold=[&](const char* tag) -> double {
        const double drawn=drawEmissionThreshold(stochasticPhotonStream);
        if(!phaseThreshold&&!phaseTrace) return drawn;
        const Vec3 r=s.firstPosition-s.secondPosition, v=s.firstVelocity-s.secondVelocity;
        const double rn=r.norm(), k=pairCoulombStrength/pairReducedMass, eps=0.5*dot(v,v)-k/rn;
        if(!(eps<0.0)) { std::fprintf(stderr,"PHASE787 %s t %.15e unbound theta %.15e\n",tag,s.time,drawn); return drawn; }
        const double a=-k/(2.0*eps), rv=dot(r,v);
        const double ec=1.0-rn/a, es=rv/std::sqrt(k*a), e=std::sqrt(ec*ec+es*es);
        double M=std::atan2(es,ec)-es;   // E - e sin E with e sin E = es
        M=std::fmod(M,2.0*pi); if(M<0.0) M+=2.0*pi;
        double U=M/(2.0*pi); if(!(U>0.0)) U=1.0;
        const double theta=phaseThreshold?-std::log(U):drawn;
        std::fprintf(stderr,"PHASE787 %s t %.15e M %.15e U %.15e e %.9e theta %.15e\n",tag,s.time,M,U,e,theta);
        return theta;
    };
    // Open emission window.  A photon is not handed over in one instant: the
    // event opens a window one orbital period long over which the quantum is
    // paid out continuously.  See the firing site below for why an
    // instantaneous kick cannot work at all here.
    double emissionRemaining=0.0;      // J still owed by the active photon
    double emissionRate=0.0;           // W, the quantum spread over the window
    Vec3 emissionDirection;
    // Ladder photon of a bound pair (audit 399): the window also owes the
    // photon's Delta J (in hbar) and its Delta L (in hbar along L, signed),
    // paid in proportion -- J at one window's rate, L in step with J.
    double emissionActionRemaining=0.0;
    double emissionAngularRemaining=0.0;   // (L - goal)/hbar, reported only
    double emissionActionRate=0.0;     // hbar of J per second
    // ABSOLUTE L TARGET (audit 400).  The window steers L to
    //   goal + rho hbar (J still owed),  rho = (sum Delta L)/(sum Delta J),
    // instead of subtracting an increment from the present L.  Near an apsis
    // the rotation cannot follow (L <= r |p_perp|, and dE at p_r = 0 takes L
    // at dE/dL = v_t/r < omega_K near apoapsis); an incremental rule never
    // gave that overdraw back -- measured, half the increments of the
    // 3 -> 2 -> 1 window capped, L overdrawn by 1.16 hbar, e -> 0.77, and on
    // that orbit the dynamics added 0.093 eV.  An absolute target is
    // returned to where p_r != 0 lets the rotation turn radial momentum
    // into tangential.  (Holding the energy back instead so the target
    // stays reachable stalls: a circular orbit has p_r = 0 and the
    // allowance is second order -- measured, 0.006 of 2 hbar in 80 orbits.)
    double emissionAngularGoal=0.0;    // J s, L at the end of the window
    double emissionAngularActionRemaining=0.0;   // audit 829 (J4L3): L progress, hbar
    double emissionActionQueued=0.0, emissionAngularQueued=0.0;  // hbar
    double ladderQueued=0.0, ladderPaid=0.0, ladderOpenEnergy=0.0;  // CREM_DEBUG_LADDER
    // CREM_DEBUG_LADDER_SPLIT (audit 400): change of the conservative energy
    // while a ladder window is open, split by cause.
    static const bool ladderSplit=std::getenv("CREM_DEBUG_LADDER_SPLIT")!=nullptr;
    double splitPhoton=0.0, splitRotation=0.0, splitDynamics=0.0;
    double splitChargeDipole=0.0, splitDarwin=0.0, splitDipole=0.0;
    double splitConstraint=0.0, splitKinetic=0.0, splitCoulomb=0.0;
    double splitMaxLag=0.0, splitMaxEccentricity=0.0;
    long splitSteps=0, splitCapped=0;
    // CREM_DEBUG_WINDOW_DRIFT (audit 850, print only): the change of levelEnergy (the energy RULES reads n from) between two photon
    // decisions, split by cause -- photon increments (dE + share), rotations of L, dynamics steps, rest -- and into parts
    // (relative / centre-of-mass kinetic, Coulomb, dipole-dipole, weighted charge-dipole, Darwin, constraint).  Unset: bit for bit.
    static const bool drift850=std::getenv("CREM_DEBUG_WINDOW_DRIFT")!=nullptr;
    std::array<double,7> drift850Photon{}, drift850Dynamics{};
    double drift850Share=0.0, drift850Rotation=0.0, drift850LastEnergy=0.0, drift850LastTime=0.0;
    long drift850Steps=0, drift850Increments=0; bool drift850Started=false;
    const auto drift850Parts=[&](const State& x) {
        const double w=levelWeightOne?1.0:(levelOnRetardedSum?retardedDipoleSectorWeight(x):0.0);
        const PairGeometry g=clampedPairGeometry(x);
        const double kin=kineticEnergy(x.firstVelocity,firstMass)+kineticEnergy(x.secondVelocity,secondMass);
        const Vec3 P=x.firstVelocity*firstMass+x.secondVelocity*secondMass;
        const double kinCom=P.squaredNorm()/(2.0*(firstMass+secondMass));
        return std::array<double,7>{kin-kinCom,kinCom,-pairCoulombStrength*g.inverseDistance,
            pairDipoleInteractionEnergy(x.firstPosition-x.secondPosition,x.firstDipole,x.secondDipole),
            w*chargeDipoleInteractionEnergy(x),darwinInteractionEnergy(x),x.dipoleConstraintEnergy};
    };
    const auto drift850Add=[](std::array<double,7>& acc,const std::array<double,7>& a,const std::array<double,7>& b) {
        for(int k=0;k<7;++k) acc[k]+=b[k]-a[k];
    };
    const auto splitParts=[](const State& x) {
        const PairGeometry g=clampedPairGeometry(x);
        return std::array<double,6>{
            kineticEnergy(x.firstVelocity,firstMass)
                +kineticEnergy(x.secondVelocity,secondMass),
            -pairCoulombStrength*g.inverseDistance,
            pairDipoleInteractionEnergy(x.firstPosition-x.secondPosition,
                                        x.firstDipole,x.secondDipole),
            chargeDipoleInteractionEnergy(x),
            darwinInteractionEnergy(x),
            x.dipoleConstraintEnergy};
    };

    bool reachedObservationCeiling=false;
    bool externalStopRequested=false;
    while (s.time < observationTime && separation(s) > trajectoryCutoff) {
        if(options.stopRequested&&options.stopRequested()) {
            externalStopRequested=true;
            break;
        }
        // Resolve each instantaneous orbit well enough to keep numerical
        // energy drift below the physical radiation loss.
        const State beforeStep = s;
        const double r = separation(beforeStep);
        const double omega = std::sqrt(pairCoulombStrength / (reducedMass * r*r*r));
        const double remaining = observationTime - s.time;
        // A remaining budget below the floating-point resolution of s.time
        // can never actually change it: state.time += dt becomes a no-op,
        // and the loop would spin at a vanishing dt forever (or until an
        // external wall-clock budget intervenes) instead of ending cleanly.
        // Same failure mode, and same fix, as the clock-resolution guard in
        // the Experiment 5 interaction sampler.
        const double clockResolution = std::max(std::abs(s.time),
            std::abs(observationTime)) * std::numeric_limits<double>::epsilon() * 8.0;
        if (remaining <= clockResolution) { reachedObservationCeiling=true; break; }
        // Same rule, one shared expression: see regularizedTimeStep in
        // crem_engine.hpp for why the step is tied to the separation.
        // CREM_MECHANICAL_STEPS_PER_ORBIT (audit 401, measurement): the
        // step density of this loop, 128 by default.
        static const double stepsPerOrbit=
            std::getenv("CREM_MECHANICAL_STEPS_PER_ORBIT")
            ?std::atof(std::getenv("CREM_MECHANICAL_STEPS_PER_ORBIT")):128.0;
        const double dt = regularizedTimeStep(beforeStep, remaining,
            RegularizedStep{stepsPerOrbit, 5.0e-18, configuredTimeRegularizationLaw()});
        if (!(dt > 0.0) || !std::isfinite(dt)) break;
        const bool splitStep=ladderSplit&&emissionActionRemaining>0.0;
        std::array<double,7> drift850Before{};
        if(drift850) drift850Before=drift850Parts(s);
        if(!trajectory.advance(s,dt)) break;
        if(drift850) { drift850Add(drift850Dynamics,drift850Before,drift850Parts(s)); ++drift850Steps; }
        if(splitStep) {
            const auto a=splitParts(beforeStep), b=splitParts(s);
            splitKinetic+=b[0]-a[0]; splitCoulomb+=b[1]-a[1];
            splitDipole+=b[2]-a[2]; splitChargeDipole+=b[3]-a[3];
            splitDarwin+=b[4]-a[4]; splitConstraint+=b[5]-a[5];
            splitDynamics+=conservativeParticleEnergy(s)
                -conservativeParticleEnergy(beforeStep);
            ++splitSteps;
        }
        const double currentSeparation = separation(s);
        if (!(currentSeparation > 0.0) || !std::isfinite(currentSeparation)) break;
        if (options.stepReady) options.stepReady(s);

        const bool reachedCutoff = currentSeparation <= trajectoryCutoff;
        const double crossingFraction = reachedCutoff
            ? separationCrossingFraction(beforeStep,s,trajectoryCutoff) : 1.0;
        const double validEndTime = beforeStep.time + crossingFraction * dt;
        if (options.collectFrames) {
            while (nextFrame <= validEndTime
                   && static_cast<int>(frames.size()) < frameCount) {
                const double sampleFraction = std::clamp(
                    (nextFrame - beforeStep.time) / dt, 0.0, crossingFraction);
                const State sampledState = interpolateState(beforeStep, s, sampleFraction);
                if (separation(sampledState) > trajectoryCutoff) {
                    frames.push_back(makeFrame(sampledState));
                    if (options.frameReady) options.frameReady(frames.back());
                }
                nextFrame += frameInterval;
            }
        }

        if (reachedCutoff) {
            // Locate the terminal event linearly inside the last, already
            // very small adaptive step.  This avoids reporting a numerical
            // overshoot below the boundary of the point-particle model.
            elapsedTime = beforeStep.time + crossingFraction * dt;
            finalRadiatedEnergy = beforeStep.radiatedEnergy + crossingFraction
                * (s.radiatedEnergy - beforeStep.radiatedEnergy);
            const Vec3 eventFirstVelocity = beforeStep.firstVelocity
                + (s.firstVelocity - beforeStep.firstVelocity) * crossingFraction;
            const Vec3 eventSecondVelocity = beforeStep.secondVelocity
                + (s.secondVelocity - beforeStep.secondVelocity) * crossingFraction;
            minimumSeparation = std::min(minimumSeparation, trajectoryCutoff);
            maximumBeta = std::max(maximumBeta,
                std::max(eventFirstVelocity.norm(), eventSecondVelocity.norm()) / c);
            State eventState=interpolateState(beforeStep,s,crossingFraction);
            if(options.collectFrames) {
                const double balanceEnergy=conservativeParticleEnergy(beforeStep)
                    +beforeStep.radiatedEnergy+beforeStep.boundFieldEnergy;
                const Vec3 balanceMomentum=noetherMomentum(beforeStep)
                    +beforeStep.radiatedMomentum+beforeStep.boundFieldMomentum;
                const Vec3 balanceAngularMomentum=noetherAngularMomentum(beforeStep)
                    +beforeStep.radiatedAngularMomentum
                    +beforeStep.boundFieldAngularMomentum;
                eventState.boundFieldEnergy=balanceEnergy
                    -conservativeParticleEnergy(eventState)
                    -eventState.radiatedEnergy;
                eventState.boundFieldMomentum=balanceMomentum
                    -noetherMomentum(eventState)-eventState.radiatedMomentum;
                eventState.boundFieldAngularMomentum=balanceAngularMomentum
                    -noetherAngularMomentum(eventState)
                    -eventState.radiatedAngularMomentum;
                if(frames.empty()||frames.back().time<eventState.time) {
                    frames.push_back(makeFrame(eventState));
                    if(options.frameReady) options.frameReady(frames.back());
                }
            }
            outcome = SimulationOutcome::ReachedCutoff;
            stopReason=SimulationStopReason::ReachedCutoff;
            s = eventState;
            break;
        }

        minimumSeparation = std::min(minimumSeparation, currentSeparation);
        maximumBeta = std::max(maximumBeta,
            std::max(s.firstVelocity.norm(), s.secondVelocity.norm()) / c);
        elapsedTime = s.time;
        finalRadiatedEnergy = s.radiatedEnergy;

        // Pay out an open emission window, before this step's hazard is
        // banked, so a photon in flight is settled on the state it was
        // actually emitted from.  The increment is the quantum's share of
        // this step, and each one is small enough that the kinematic ceiling
        // -- the reason the window exists at all -- never binds: it is
        // bounded by photonEnergy*dt/T against a kinetic energy of order
        // photonEnergy/2, and dt is a small fraction of the orbital period T.
        //
        // A partial payout that runs out of trajectory (the run ends, or the
        // pair reaches the boundary, mid-window) is left unfinished rather
        // than dumped in one lump: that would be the instantaneous kick this
        // whole construction replaces.
        if(emissionRemaining>0.0&&emissionRate>0.0) {
            // Evenly over the window, clamped so the last step cannot overpay
            // -- and clamped again against what the pair can actually afford
            // this step.  The second clamp is what makes the ceiling closed
            // BY CONSTRUCTION rather than merely usually: the nominal rate is
            // hbar*omega/(2 pi/omega), which grows as omega^2 as the orbit
            // tightens, while the kinetic energy it must come out of grows
            // only as the binding energy.  Deep in the collapse the nominal
            // rate therefore outruns the reservoir -- measured before this
            // clamp existed, refused increments ran 2.5x the available
            // kinetic energy on average and up to 13.7x.  Capping the share
            // at a tenth of that energy simply LENGTHENS the window there;
            // the total paid is still exactly one quantum, and no increment
            // can ever be refused.
            // The reservoir is the CM kinetic energy, which is what the
            // guard inside applyStochasticDipolePhoton actually tests -- not
            // the laboratory one.  The two differ once the pair's COM has
            // picked up recoil, and using the laboratory value here left the
            // clamp too generous: measured, it still allowed 1.3% of
            // increments to be refused.  W is the invariant
            // sqrt((sum E)^2 - |sum p c|^2) and W - (m1+m2)c^2 is the energy
            // a photon can actually be paid out of.
            const auto emissionFirst=two_body::fourMomentumFromVelocity(
                s.firstVelocity,firstMass);
            const auto emissionSecond=two_body::fourMomentumFromVelocity(
                s.secondVelocity,secondMass);
            const double emissionEnergy=
                emissionFirst.energy+emissionSecond.energy;
            const Vec3 emissionMomentum=
                emissionFirst.momentum+emissionSecond.momentum;
            const double emissionInvariantSquared=
                emissionEnergy*emissionEnergy
                -emissionMomentum.squaredNorm()*c*c;
            const double emissionInvariant=emissionInvariantSquared>0.0
                ?std::sqrt(emissionInvariantSquared):0.0;
            const double affordable=0.1*(emissionInvariant
                -(firstMass+secondMass)*c*c);
            // LADDER WINDOW (audit 399).  Scaling the relative momentum
            // removes L at dE/dL = omega, right for hbar omega but not for a
            // ladder photon: E(2) - E(1) = 3 hbar omega(n = 2) took 3 hbar of
            // L, left a deeply eccentric orbit and the leftover continuous
            // losses at its periapsis finished it off (n -> 0.09, audit 398).
            // The photon owes Delta J = Delta n hbar and Delta L = m hbar
            // (Delta l rule); both are paid at one rate, the energy of each
            // increment is E(J) - E(J - dJ) -- E depends on J alone -- and L
            // is then set by rotating the relative momentum at fixed
            // magnitude, which moves nothing else.  Summed, the energy is the
            // ladder gap; the last increment pays what remains of it.
            const bool ladderWindow=emissionActionRemaining>0.0;
            double share=std::min({emissionRemaining,emissionRate*dt,
                                   std::max(affordable,0.0)});
            double actionShare=0.0;
            double windowWeightJ=1.0, windowWeightL=1.0;   // audit 829
            if(ladderWindow) {
                const double relativeEnergy=levelEnergy(s);
                if(levelWeightTrace()) levelWeights.record(0,s);
                const double binding=pairBindingEnergy(activePair);
                // CREM_WINDOW_WEIGHT (audit 829, measurement; unset = uniform
                // in time, bit for bit as before): the payout follows the
                // classical E1 emission along the orbit.  "J4L3": the action
                // J (= energy, dE = omega dJ on a torus) is paid with the
                // power weight r^-4/<r^-4>, the rotation of L with the torque
                // weight r^-3/<r^-3>; "phi": J (and L with it) uniformly in
                // the orbit angle, r^-2/<r^-2>.  Time averages over the
                // osculating Kepler orbit (a, e from E and L), so the mean
                // rate and the window length are unchanged.
                if(windowWeightMode()!=0&&relativeEnergy<0.0) {
                    const double a=pairCoulombStrength/(2.0*(-relativeEnergy));
                    const double l=relativeOrbitalAngularMomentum(s);
                    const double q=l*l/(reducedMass*pairCoulombStrength*a);
                    const double rr=separation(s)/a;
                    if(q>0.0&&q<=1.0&&rr>0.0) {
                        const double e2=1.0-q;
                        if(windowWeightMode()==1) {
                            windowWeightJ=std::pow(q,2.5)/((1.0+0.5*e2)*rr*rr*rr*rr);
                            windowWeightL=std::pow(q,1.5)/(rr*rr*rr);
                        } else {
                            windowWeightJ=windowWeightL=std::sqrt(q)/(rr*rr);
                        }
                    }
                }
                actionShare=std::min(emissionActionRemaining,
                                     emissionActionRate*dt*windowWeightJ);
                double nominal=emissionRemaining;
                const double level=relativeEnergy<0.0
                    ?std::sqrt(binding/(-relativeEnergy)):0.0;
                if(actionShare<emissionActionRemaining&&level>actionShare)
                    nominal=std::min(emissionRemaining,binding
                        *(1.0/((level-actionShare)*(level-actionShare))
                          -1.0/(level*level)));
                share=std::min(nominal,std::max(affordable,0.0));
                if(nominal>0.0&&share<nominal) actionShare*=share/nominal;
            }
            if(share>0.0) {
                const double splitBefore=ladderSplit&&ladderWindow
                    ?conservativeParticleEnergy(s):0.0;
                std::array<double,7> drift850BeforePhoton{};
                if(drift850) drift850BeforePhoton=drift850Parts(s);
                const StochasticPhotonRecoil increment=
                    applyStochasticDipolePhoton(s,share,emissionDirection);
                if(drift850&&increment.emitted) {
                    drift850Add(drift850Photon,drift850BeforePhoton,drift850Parts(s));
                    drift850Share+=share; ++drift850Increments; }
                const double splitMiddle=ladderSplit&&ladderWindow
                    ?conservativeParticleEnergy(s):0.0;
                if(ladderSplit&&ladderWindow&&increment.emitted)
                    splitPhoton+=splitMiddle-splitBefore+share;
                // A refused increment means even this differential does not
                // fit, which the ceiling analysis says should not happen; if
                // it ever does, close the window rather than retry forever.
                emissionRemaining=increment.emitted
                    ?emissionRemaining-share:0.0;
                if(increment.emitted) ladderPaid+=share;
                if(ladderWindow&&increment.emitted) {
                    // audit 829 ("J4L3"): L runs on its own counter with the
                    // torque weight; the last J increment pays what is left.
                    double angularShare=0.0;
                    if(windowWeightMode()==1) {
                        angularShare=actionShare>=emissionActionRemaining
                            ?emissionAngularActionRemaining
                            :std::min(emissionAngularActionRemaining,
                                      actionShare*windowWeightL/windowWeightJ);
                    }
                    const double wanted=emissionAngularGoal
                        +emissionAngularQueued/emissionActionQueued*hbar
                         *(windowWeightMode()==1
                             ?std::max(0.0,emissionAngularActionRemaining-angularShare)
                             :std::max(0.0,emissionActionRemaining-actionShare));
                    emissionAngularActionRemaining-=angularShare;
                    bool unreachable=false;
                    const double drift850BeforeRotation=drift850?levelEnergy(s):0.0;
                    const double reached=
                        setRelativeOrbitalAngularMomentum(s,wanted,&unreachable);
                    if(drift850) drift850Rotation+=levelEnergy(s)-drift850BeforeRotation;
                    if(std::isfinite(reached))
                        emissionAngularRemaining=
                            (reached-emissionAngularGoal)/hbar;
                    if(ladderSplit) {
                        splitRotation+=conservativeParticleEnergy(s)-splitMiddle;
                        if(unreachable) ++splitCapped;
                        splitMaxLag=std::max(splitMaxLag,
                                             std::abs(wanted-reached)/hbar);
                        const double e=conservativeParticleEnergy(s);
                        if(e<0.0) {
                            const double level=std::sqrt(
                                pairBindingEnergy(activePair)/(-e));
                            const double l=std::abs(reached)/hbar;
                            splitMaxEccentricity=std::max(splitMaxEccentricity,
                                std::sqrt(std::max(0.0,1.0-l*l/(level*level))));
                        }
                        if(splitSteps%20000==0) {
                            std::fprintf(stderr,"SPLIT t=%.6e n=%.6f L/hbar=%.6f "
                                "Jrem=%.4f Lrem=%.4f photon=%.3e rot=%.3e dyn=%.3e "
                                "unreachable=%ld maxLag=%.4f maxE=%.4f\n",s.time,
                                e<0.0?std::sqrt(pairBindingEnergy(activePair)/(-e)):0.0,
                                relativeOrbitalAngularMomentum(s)/hbar,
                                emissionActionRemaining,emissionAngularRemaining,
                                splitPhoton,splitRotation,splitDynamics,
                                splitCapped,splitMaxLag,splitMaxEccentricity);
                        }
                    }
                    emissionActionRemaining-=actionShare;
                }
                if(!(emissionRemaining>0.0)) {
                    if(ladderWindow&&std::getenv("CREM_DEBUG_LADDER")) {
                        const double e=levelEnergy(s);
                        const double n=e<0.0?std::sqrt(
                            pairBindingEnergy(activePair)/(-e)):0.0;
                        const double l=relativeOrbitalAngularMomentum(s)/hbar;
                        std::fprintf(stderr,"WINDOW closed t=%.6e n=%.6f "
                            "L/hbar=%.6f e=%.6f unpaid J=%.3e L=%.3e "
                            "queued=%.9e paid=%.9e E_open=%.9e E_close=%.9e\n",
                            s.time,n,l,std::sqrt(std::max(0.0,1.0-l*l/(n*n))),
                            emissionActionRemaining,emissionAngularRemaining,
                            ladderQueued,ladderPaid,ladderOpenEnergy,e);
                    }
                    emissionRemaining=0.0;
                    emissionActionRemaining=0.0;
                    emissionAngularRemaining=0.0;
                    emissionActionQueued=emissionAngularQueued=0.0;
                    emissionAngularActionRemaining=0.0;   // audit 829
                    if(ladderSplit) {
                        std::fprintf(stderr,"SPLIT closed photon=%.6e "
                            "rotation=%.6e dynamics=%.6e [kin %.6e coul %.6e "
                            "dd %.6e cd %.6e darwin %.6e constr %.6e] steps=%ld "
                            "unreachable=%ld maxLag=%.6f maxE=%.6f\n",splitPhoton,
                            splitRotation,splitDynamics,splitKinetic,
                            splitCoulomb,splitDipole,splitChargeDipole,
                            splitDarwin,splitConstraint,splitSteps,splitCapped,
                            splitMaxLag,splitMaxEccentricity);
                        splitPhoton=splitRotation=splitDynamics=0.0;
                        splitKinetic=splitCoulomb=splitDipole=0.0;
                        splitChargeDipole=splitDarwin=splitConstraint=0.0;
                        splitMaxLag=splitMaxEccentricity=0.0;
                        splitSteps=splitCapped=0;
                    }
                    ladderQueued=ladderPaid=0.0;
                }
            }
        }

        // Bank this step's TOTAL classical radiated power as hazard instead
        // of removing any of it as a continuous force.  One photon stream
        // carries every channel: the E1 charge power, the M1 magnetic dipole
        // power and the E2 charge quadrupole power are summed before the
        // division, so nothing in this mode radiates continuously.  The charge sector's gate sits in
        // particleMultipoleRadiation (chargeReaction is zero there); the
        // magnetic sector's two continuous sinks -- the reaction torque and
        // the dipoleConstraintEnergy drain -- are gated in
        // integrateElectrodynamicStep, or the M1 energy would leave both
        // continuously and as photons.
        //
        // photonEnergy = hbar*omega uses the SAME instantaneous orbital
        // frequency already computed above for step sizing: the natural,
        // already-established characteristic frequency of this orbit, not a
        // new definition invented for this mode.  Applying it to the M1
        // power too is the deliberate cost of a single unified channel: M1
        // is actually emitted near the spin-precession rate, which is
        // roughly four orders of magnitude BELOW omega_orb here, so its
        // quanta come out fewer and individually larger than that rate
        // would give.  What this does NOT change is the mean radiated
        // energy: the hazard rate is P/(hbar*omega) and each photon removes
        // hbar*omega, so the expected energy per unit time is P for ANY
        // choice of omega.  Only the granularity and the shot statistics
        // depend on it.
        //
        // The secular estimator in crem_collapse.hpp carries M1 too, and by
        // the same channel split as here: it draws each skipped photon's
        // channel from the two hazards' ratio, gives an M1 photon the
        // coherent moment's precession axis instead of the orbital normal,
        // and withholds the Kepler harmonic series from it.  This comment
        // used to say that path was E1-only and "cannot be otherwise",
        // because the osculating elements carry no spin state -- true when
        // written, false since the coupled secular spin-orbit solver began
        // carrying firstDipole/secondDipole through that same checkpoint
        // loop.  It also claimed the bound phenomena measure M1 identically
        // zero through m1+m2 cancelling; that holds only for ortho (S=1,
        // parallel spins, anti-aligned moments).  Para (S=0) has ALIGNED
        // moments -- opposite charges invert the spin-moment relation -- so
        // its M1 amplitude adds rather than cancels.  See
        // coherentMagneticDipoleOrbitAveragedEmission's own comment.
        if(reactionModel==ChargeRadiationReactionModel::stochasticElectricDipole) {
            const MutualForces stepForces=
                retardedExternalForces(s,trajectory.history());
            const ParticleMultipoleRadiation stepRadiation=
                particleMultipoleRadiation(s,stepForces,trajectory.history(),
                    false,reactionModel);
            const double photonEnergy=hbar*omega;
            if(photonEnergy>0.0) {
                // Every channel the model computes, summed before the
                // division: E1 charge, M1 magnetic dipole, E2 charge
                // quadrupole.  Multipole powers are orthogonal at this
                // order, so this is a sum and not a double count.  E2 is
                // identically zero for every mass-symmetric pair (see
                // needsQuadrupolePower in electrodynamics.hpp) and carries
                // the channel only for asymmetric ones such as p+e-.
                //
                // WHERE THE LADDER STOPS, and why here rather than one rung
                // further.  The next order is M2/E3, not M1/E2: the ORBITAL
                // magnetic dipole carries the same kappa as the quadrupole
                // above, so it vanishes with it for a mass-symmetric pair,
                // and for any pair it is m = (kappa/2)(d x d-dot), which is
                // proportional to the conserved orbital angular momentum --
                // constant, hence m-ddot = 0 and no radiation, to leading
                // order, whatever kappa is.  (The M1 term summed above is
                // the INTRINSIC moment's, a different object.)
                //
                // Which electric multipoles survive at all is fixed by a
                // parity rule, worth stating once because it answers the
                // whole infinite family rather than one rung.  Writing
                // r1 = (m2/M) d and r2 = -(m1/M) d, the l-th moment carries
                //
                //     kappa_l = [ q1 m2^l + (-1)^l q2 m1^l ] / M^l,
                //
                // which for a MASS-SYMMETRIC pair collapses to
                // [q1 + (-1)^l q2]/2^l: proportional to q1+q2 = 0 for even l,
                // and to q1-q2 = -2e for odd l.  So a neutral symmetric pair
                // has NO even electric multipole and every odd one.  Measured
                // for e+e-: kappa_1 = -1.000 e, kappa_2 = 0, kappa_3 =
                // -0.250 e, kappa_4 = 0, kappa_5 = -0.0625 e.
                //
                // E3 therefore does NOT vanish for positronium the way E2
                // does -- it is the leading correction to E1 there, together
                // with M2.  Both sit at beta^4 relative to E1 (E_l scales as
                // beta^(2(l-1)), M_l as beta^(2l)), one order beyond the
                // usual beta^2, M2 paying both the magnetic and the
                // one-l-higher penalty.  At the pair Bohr radius beta = alpha
                // exactly, so that is 2.84e-9 -- against which the model's
                // own radiation measurement has a floor of 6.9e-5 (the
                // far-field quadrature's agreement with analytic Larmor) and,
                // at best, 1.9e-8 (near-field contamination of the production
                // control sphere).  Adding M2 would inject a term four orders
                // below the noise of everything it would be compared against,
                // and cost another set of history stencils to do it.  The
                // same verdict covers E3, and E5 at beta^8 = 8e-18 is not a
                // question anyone needs to ask twice.
                //
                // Nor is it missing from the model's ENERGY bookkeeping: the
                // far-zone Poynting quadrature is not a truncated expansion
                // at all -- directional retardation across the pair keeps E3,
                // M2, toroidal terms and their interference exactly (see
                // electromagneticFieldFluxRates in electrodynamics.hpp).  The
                // truncation is confined to THIS analytic sum, whose job is
                // an instantaneous hazard rate; the flux cannot serve that
                // job, being retarded by the control radius, 1.8e-13 s, which
                // is longer than some runs last.
                const double quantizedPower=
                    stepRadiation.leadingElectricDipolePower
                    +stepRadiation.magneticDipoleFlux.energy
                    +stepRadiation.electricQuadrupolePower;
                // Ground-state emission floor, the in-orbit half of the
                // same experiment gated in crem_collapse.hpp.  Practically
                // every photon fires on the secular path (the mechanical
                // hazard is ~5.5e-5 per revolution and a --mode 2 run
                // instrumented here recorded zero calls), so this branch is
                // for completeness and for --level runs rather than for
                // production weight.
                const double floorSpecificEnergy=
                    -pairCoulombStrength
                    /(2.0*pairBohrRadius(activePair)*pairReducedMass);
                const bool belowFloor=gGroundStateEmissionFloor
                    &&levelEnergy(s)/pairReducedMass
                        <=floorSpecificEnergy;
                // E2 photons are counted at their own quantum, 2 hbar omega
                // (the circular quadrupole radiates at the second harmonic;
                // audit 396).  Without E2 (every mass-symmetric pair) the
                // expression is the old one, bit for bit.
                const double quadrupolePowerHere=
                    stepRadiation.electricQuadrupolePower;
                // E1 COUNT OF A BOUND PAIR = MODE COUNT (audit 410; the
                // secular path since 409).  The photon is one co-rotating
                // mode of the orbit's E1 field, so the count of a bound
                // orbit is sum P_{s,+}/(s hbar omega) = f(e) R(e) P/(hbar
                // omega) -- below |L| = hbar (s states) f(e) P/(hbar
                // omega) -- not P/(hbar omega), which counts every photon
                // at the fundamental.  The instantaneous P times the
                // osculating f(e) R(e) averages over an orbit to the
                // secular rate.  Unbound pairs and CREM_E1_NET_TORQUE_RATE /
                // CREM_NO_ACTION_PHOTON keep the old expression, bit for bit.
                double e1CountFactor=1.0, osculatingEccentricity=0.0;
                bool e1CoRotating=false;
                if(actionPhotonRule()&&!e1NetTorqueRate()) {
                    const double relative=levelEnergy(s);
                    if(levelWeightTrace()) levelWeights.record(1,s);
                    if(relative<0.0) {
                        const double level=std::sqrt(
                            pairBindingEnergy(activePair)/(-relative));
                        const double angularHbar=
                            relativeOrbitalAngularMomentum(s)/hbar;
                        osculatingEccentricity=std::sqrt(std::max(0.0,
                            1.0-(angularHbar/level)*(angularHbar/level)));
                        const double e2=osculatingEccentricity
                            *osculatingEccentricity;
                        e1CoRotating=axialPhotonSpinSign(angularHbar*hbar)>0.0;
                        e1CountFactor=std::pow(1.0-e2,1.5)/(1.0+0.5*e2)
                            *(e1CoRotating
                              ?coRotatingOverNetCount(osculatingEccentricity)
                              :1.0);
                    }
                }
                // Audit 624: the rule rates at the level and L the pair owes
                // once the queued action is paid (as the energy rule below).
                const bool ruleRates=!mechanicalLegacyRates()&&actionPhotonRule()
                    &&!e1NetTorqueRate()&&levelEnergy(s)<0.0;
                double ruleLevel=0.0, ruleAngularHbar=0.0;
                std::vector<double> ruleSRates, ruleSQuadrupoleRates, ruleUpRates;
                double ruleSTotal=0.0, ruleSQuadrupoleTotal=0.0, ruleUpTotal=0.0;
                bool ruleSState=false, ruleSQuadrupole=false, ruleUp=false;
                if(ruleRates) {
                    ruleLevel=std::sqrt(pairBindingEnergy(activePair)
                        /(-levelEnergy(s)));
                    if(levelWeightTrace()) levelWeights.record(2,s);
                    if(emissionActionRemaining>0.0
                       &&ruleLevel-emissionActionRemaining>0.0)
                        ruleLevel-=emissionActionRemaining;
                    ruleAngularHbar=std::abs(emissionActionRemaining>0.0
                        ?emissionAngularGoal:relativeOrbitalAngularMomentum(s))/hbar;
                    ruleSState=sStateMidpointRate()&&ruleAngularHbar<1.0-1.0e-9;
                    ruleUp=upChannelRule()&&sStateMidpointRate()&&!(ruleAngularHbar<1.0-1.0e-9);
                    if(ruleSState) {
                        ruleSRates=sStateChannelRates(ruleLevel);
                        for(double r: ruleSRates) ruleSTotal+=r;
                        ruleSQuadrupole=!sStateClassicalQuadrupole()&&quadrupolePowerHere>0.0;
                        if(ruleSQuadrupole) {
                            ruleSQuadrupoleRates=sStateQuadrupoleChannelRates(ruleLevel);
                            for(double r: ruleSQuadrupoleRates) ruleSQuadrupoleTotal+=r;
                        }
                    }
                    if(ruleUp) {
                        ruleUpRates=upChannelRates(ruleLevel,ruleAngularHbar);
                        for(double r: ruleUpRates) ruleUpTotal+=r;
                    }
                }
                // audit 734: the Delta l = -1 count from the EBK-wave rates
                bool ruleDownEbk=false;
                const double ruleDownTotal=(ruleRates&&!ruleSState)
                    ?ebkDownRateTotal(ruleLevel,ruleAngularHbar,ruleDownEbk):0.0;
                const double ruleE1Rate=ruleSState?ruleSTotal
                    :ruleDownEbk?ruleDownTotal+ruleUpTotal
                    :stepRadiation.leadingElectricDipolePower*e1CountFactor/photonEnergy
                     +ruleUpTotal;
                // audit 736: the E2 count of an l >= 1 state from the EBK-wave
                // channels; the M1 photon of this path takes an orbital
                // quantum, whose M1 element between levels vanishes
                bool ruleE2Ebk=false;
                std::vector<EbkQuadrupoleChannel> ruleE2Channels;
                double ruleE2EbkTotal=0.0;
                if(ruleRates&&!ruleSState&&quadrupolePowerHere>0.0) {
                    ruleE2Channels=ebkQuadrupoleChannels(ruleLevel,ruleAngularHbar,ruleE2Ebk);
                    for(const auto& x: ruleE2Channels) ruleE2EbkTotal+=x.rate;
                }
                const double ruleE2Rate=!(quadrupolePowerHere>0.0)?0.0
                    :ruleSQuadrupole?ruleSQuadrupoleTotal
                    :ruleE2Ebk?ruleE2EbkTotal
                    :quadrupolePowerHere
                        *keplerQuadrupoleSpectrum(osculatingEccentricity).countFactor
                        /photonEnergy;
                const double ruleM1Rate=m1SpinWaveRate()?0.0
                    :stepRadiation.magneticDipoleFlux.energy/photonEnergy;
                const double legacyPhotonCountRate=e1CountFactor!=1.0
                    ?(stepRadiation.leadingElectricDipolePower*e1CountFactor
                      +stepRadiation.magneticDipoleFlux.energy)/photonEnergy
                     +quadrupolePowerHere/(2.0*photonEnergy)
                    :quadrupolePowerHere>0.0
                    ?(stepRadiation.leadingElectricDipolePower
                      +stepRadiation.magneticDipoleFlux.energy)/photonEnergy
                     +quadrupolePowerHere/(2.0*photonEnergy)
                    :quantizedPower/photonEnergy;
                const double photonCountRate=ruleRates
                    ?ruleE1Rate+ruleE2Rate+ruleM1Rate:legacyPhotonCountRate;
                // CREM_MECHANICAL_HAZARD_SCALE (audit 398, measurement only):
                // multiplies the hazard so the per-photon energy rule can be
                // tested on a bound orbit within minutes.
                static const double mechanicalHazardScale=
                    std::getenv("CREM_MECHANICAL_HAZARD_SCALE")
                    ?std::atof(std::getenv("CREM_MECHANICAL_HAZARD_SCALE")):1.0;
                stochasticHazard+=belowFloor
                    ?0.0:photonCountRate*dt*mechanicalHazardScale;
                // A while, not an if: a fast step near periapsis can bank
                // more than one photon's worth of hazard at once.
                while(stochasticHazard>=stochasticThreshold) {
                    stochasticHazard-=stochasticThreshold;
                    // Deliberately NOT also credited to s.radiatedEnergy/
                    // orbitalRadiatedEnergy here: those are already fed,
                    // unconditionally and independently of the reaction
                    // model, by integrateElectrodynamicStep's own flux
                    // quadrature (the true Poynting flux of whatever
                    // trajectory results -- see radiatedEnergyIncrement in
                    // electrodynamics.hpp).  That flux does not stop just
                    // because chargeReaction is zero between photons: the
                    // pair is still accelerating under the bare mutual
                    // Lorentz force, and Maxwell's equations do not know
                    // about this mode's bookkeeping.  Adding the kick's
                    // removed energy to the SAME ledger the flux quadrature
                    // already fills would double-count -- the two are
                    // meant to be compared (as with every other model's
                    // "reaction/flux" diagnostics), not merged.  Only the
                    // MECHANICAL removal (the velocity kick itself) is this
                    // function's job.
                    const Vec3 separationVector=
                        s.firstPosition-s.secondPosition;
                    const Vec3 relativeMomentum=
                        momentum(s.firstVelocity,firstMass)
                        * (secondMass/(firstMass+secondMass))
                        -momentum(s.secondVelocity,secondMass)
                        * (firstMass/(firstMass+secondMass));
                    const Vec3 orbitalNormal=cross(
                        separationVector,relativeMomentum);
                    // Which channel THIS photon belongs to, drawn with
                    // probability equal to that channel's share of the
                    // combined power quantizedPower sums (E1 charge, M1
                    // magnetic dipole, E2 charge quadrupole -- see the
                    // comment above quantizedPower).  The unified hazard
                    // still fires at the orbital rate for every channel
                    // (that choice is deliberately unchanged: mean radiated
                    // energy is P for any quantum size, see above), but a
                    // photon attributed to M1 should not be drawn from the
                    // orbiting-charge dipole's own angular law -- it comes
                    // from the coherent moment m=m1+m2 precessing, whose
                    // rotation axis is cross(m,mdot), not the orbital
                    // normal.  Falls back to the orbital normal if the
                    // moment is not actually precessing (m and mdot
                    // parallel, or either vanishing): direction is then
                    // irrelevant to first order anyway, since a
                    // non-precessing coherent moment radiates negligibly
                    // (this photon's very existence already means
                    // quantizedPower includes a real M1 share, but a
                    // vanishing cross product only zeroes the AXIS
                    // estimate, not the power upstream).
                    Vec3 photonAxis=orbitalNormal;
                    bool magneticChannelPhoton=false;
                    bool quadrupoleChannelPhoton=false;
                    // Channel of THIS photon by its share of the photon COUNT
                    // (audit 396: E1, M1 and now E2 as its own type).  Without
                    // E2 the comparison is the old one, bit for bit.
                    const double channelDraw=quantizedPower>0.0
                        ?drawUniformUnit(stochasticPhotonStream):1.0;
                    // The E1 photon's harmonic reuses this draw: inside the
                    // E1 interval the rescaled position is uniform again, so
                    // no second random number is spent (audit 410).
                    double e1HarmonicDraw=0.5;
                    if(ruleRates&&photonCountRate>0.0) {
                        // audit 624: the shares of the rule rates
                        const double magneticShare=ruleM1Rate/photonCountRate;
                        const double quadrupoleShare=ruleE2Rate/photonCountRate;
                        magneticChannelPhoton=channelDraw<magneticShare;
                        quadrupoleChannelPhoton=!magneticChannelPhoton
                            &&channelDraw<magneticShare+quadrupoleShare;
                        static const bool forceE2=
                            std::getenv("CREM_MECHANICAL_FORCE_E2")!=nullptr;
                        if(forceE2) quadrupoleChannelPhoton=!magneticChannelPhoton;
                        const double e1Start=magneticShare+quadrupoleShare;
                        e1HarmonicDraw=e1Start<1.0
                            ?std::clamp((channelDraw-e1Start)/(1.0-e1Start),
                                        0.0,1.0):0.5;
                    } else if(e1CountFactor!=1.0&&photonCountRate>0.0) {
                        const double magneticShare=
                            stepRadiation.magneticDipoleFlux.energy
                                /photonEnergy/photonCountRate;
                        const double quadrupoleShare=quadrupolePowerHere
                            /(2.0*photonEnergy)/photonCountRate;
                        magneticChannelPhoton=channelDraw<magneticShare;
                        quadrupoleChannelPhoton=!magneticChannelPhoton
                            &&channelDraw<magneticShare+quadrupoleShare;
                        static const bool forceE2=
                            std::getenv("CREM_MECHANICAL_FORCE_E2")!=nullptr;
                        if(forceE2) quadrupoleChannelPhoton=!magneticChannelPhoton;
                        const double e1Start=magneticShare+quadrupoleShare;
                        e1HarmonicDraw=e1Start<1.0
                            ?std::clamp((channelDraw-e1Start)/(1.0-e1Start),
                                        0.0,1.0):0.5;
                    } else if(quadrupolePowerHere>0.0&&photonCountRate>0.0) {
                        const double magneticShare=
                            stepRadiation.magneticDipoleFlux.energy
                                /photonEnergy/photonCountRate;
                        const double quadrupoleShare=quadrupolePowerHere
                            /(2.0*photonEnergy)/photonCountRate;
                        magneticChannelPhoton=channelDraw<magneticShare;
                        quadrupoleChannelPhoton=!magneticChannelPhoton
                            &&channelDraw<magneticShare+quadrupoleShare;
                        // CREM_MECHANICAL_FORCE_E2 (audit 401, measurement):
                        // every charge photon of a pair with a quadrupole is E2.
                        static const bool forceE2=
                            std::getenv("CREM_MECHANICAL_FORCE_E2")!=nullptr;
                        if(forceE2) quadrupoleChannelPhoton=!magneticChannelPhoton;
                    } else {
                        magneticChannelPhoton=quantizedPower>0.0
                            &&channelDraw<stepRadiation.magneticDipoleFlux.energy
                                /quantizedPower;
                    }
                    if(magneticChannelPhoton) {
                        const RetardedDipoleKinematics firstMoment=
                            historicalDipoleKinematics(
                                trajectory.history(),s,true,s.time);
                        const RetardedDipoleKinematics secondMoment=
                            historicalDipoleKinematics(
                                trajectory.history(),s,false,s.time);
                        const Vec3 coherentMoment=
                            firstMoment.moment+secondMoment.moment;
                        const Vec3 coherentMomentRate=
                            firstMoment.firstDerivative
                            +secondMoment.firstDerivative;
                        const Vec3 precessionAxis=
                            cross(coherentMoment,coherentMomentRate);
                        if(precessionAxis.norm()>1.0e-300)
                            photonAxis=precessionAxis;
                    }
                    // THE SECOND EMISSION SITE.  269c found that the
                    // prescribed draw lives in two production places -- here,
                    // for the mechanical trajectory's stochastic photon, and
                    // inline in crem_collapse.hpp for the secular estimator --
                    // and that the measured pattern had been installed in only
                    // the second.  Leaving it that way would have the two
                    // sites drawing from DIFFERENT distributions once the
                    // switch was thrown, which is not a thing to ship
                    // quietly.  So the same path goes in here.
                    //
                    // Simpler here than there: this site has a State, so the
                    // orbital frame comes straight from pairOrbitalFrame --
                    // the same function that accumulated the moments -- with
                    // no carrying and no frame to rebuild.  And the pattern
                    // needs no normalizing, because the inversion sampler is
                    // scale invariant: a00 divides out of its own CDF.
                    //
                    // M1 excluded for the reason in 263a: the axis would be
                    // the precession axis while the moments are about the
                    // angular momentum, and the flux they come from is the E1
                    // channel with M1 already subtracted.
                    //
                    // Draw counts already match: the prescribed sampler
                    // spends exactly two uniforms (Cardano, then azimuth) and
                    // so does the inversion sampler, so the stream does not
                    // shift when the switch is thrown.
                    Vec3 patternDirection{};
                    if(computedEmissionPatternEnabled()
                       &&!magneticChannelPhoton
                       &&s.radiatedPattern.a00>0.0) {
                        const OrbitalFrame emissionFrame=pairOrbitalFrame(s);
                        if(emissionFrame.valid)
                            patternDirection=
                                drawLabDirectionFromOrbitalPattern(
                                    s.radiatedPattern,emissionFrame.third,
                                    emissionFrame.first,[&]{
                                        return drawUniformUnit(
                                            stochasticPhotonStream);
                                    });
                    }
                    // E2 (j = 2, m = +2 about the orbital normal: 99.7 % of
                    // the Kepler E2 power, audit 396): its own angular law
                    // 1 - cos^4, same two uniforms as the E1 sampler.
                    // Audit 624: (k, m) of an E2 photon as on the secular path --
                    // the s-state mode rates (m = -2, 583) or the Kepler
                    // quadrupole spectrum; the legacy path keeps k = m = 2.
                    int ruleQuadrupoleK=2, ruleQuadrupoleM=2;
                    if(ruleRates&&quadrupoleChannelPhoton) {
                        if(ruleSQuadrupole&&ruleSQuadrupoleTotal>0.0) {
                            const double u=drawUniformUnit(stochasticPhotonStream)
                                *ruleSQuadrupoleTotal;
                            double acc=0.0;
                            ruleQuadrupoleK=static_cast<int>(ruleSQuadrupoleRates.size());
                            for(size_t i=0;i<ruleSQuadrupoleRates.size();++i) {
                                acc+=ruleSQuadrupoleRates[i];
                                if(u<acc) { ruleQuadrupoleK=static_cast<int>(i)+1; break; }
                            }
                            ruleQuadrupoleM=-2;
                        } else if(ruleE2Ebk&&ruleE2EbkTotal>0.0) {   // audit 736
                            const QuadrupoleHarmonic q=drawEbkQuadrupoleChannel(
                                ruleE2Channels,ruleE2EbkTotal,ruleLevel,ruleAngularHbar,
                                drawUniformUnit(stochasticPhotonStream));
                            ruleQuadrupoleK=q.k; ruleQuadrupoleM=q.m;
                        } else {
                            const QuadrupoleHarmonic q=drawQuadrupoleHarmonic(
                                osculatingEccentricity,
                                drawUniformUnit(stochasticPhotonStream));
                            ruleQuadrupoleK=q.k; ruleQuadrupoleM=q.m;
                        }
                    }
                    const Vec3 photonDirection=quadrupoleChannelPhoton
                        ?[&]{
                            const double cq=sampleQuadrupoleCosTheta(ruleQuadrupoleM,
                                drawUniformUnit(stochasticPhotonStream));
                            const double phi=2.0*pi
                                *drawUniformUnit(stochasticPhotonStream);
                            return multipoleDirectionFromAxis(
                                orbitalNormal*(1.0/orbitalNormal.norm()),cq,phi);
                        }()
                        :(patternDirection.squaredNorm()>0.0
                        ?patternDirection
                        :sampleRotatingDipolePhotonDirection(
                            photonAxis,stochasticPhotonStream));
                    // An E2 photon is the quadrupole's second harmonic: 2
                    // hbar omega; scaling the relative momentum then removes
                    // dL = dE/omega = 2 hbar, the m = +2 projection.
                    double firedPhotonEnergy=quadrupoleChannelPhoton
                        ?2.0*photonEnergy:photonEnergy;
                    // ACTION RULE ON THIS PATH TOO (audit 398).  A bound pair's
                    // photon takes E(n) - E(n - Delta n), Delta n = k (E1: 1,
                    // E2: 2), not k hbar omega; the hazard keeps hbar omega as
                    // on the secular path.  An unbound pair (no ladder) keeps
                    // hbar omega.  M1 takes no orbital action (Delta l = 0,
                    // a spin flip, audit 397); the flip is not implemented on
                    // this path, so an M1 photon here is refused (share
                    // ~1e-15).  The relative energy is the conservative
                    // particle energy (the CM moves only by recoil).
                    if(actionPhotonRule()) {
                        // A photon fired while a ladder window is still
                        // open starts from the level that window ends on,
                        // n - (J still owed): the rungs compose (audit 399).
                        double relativeEnergy=levelEnergy(s);
                        if(emissionActionRemaining>0.0&&relativeEnergy<0.0) {
                            const double binding=pairBindingEnergy(activePair);
                            const double owedLevel=std::sqrt(
                                binding/(-relativeEnergy))
                                -emissionActionRemaining;
                            if(owedLevel>0.0)
                                relativeEnergy=-binding/(owedLevel*owedLevel);
                        }
                        // E1 harmonic of the co-rotating mode (audit 410),
                        // floored so the new level still holds L - hbar
                        // (n' >= L'/hbar + 1/2, the secular path's step
                        // shortening of audit 384).  E2 keeps k = 2.
                        double photonHarmonic=quadrupoleChannelPhoton
                            ?static_cast<double>(ruleQuadrupoleK):1.0;
                        // Audit 624: the E1 channel by the rules -- s state
                        // (560), Delta l = +1 (585) or the Delta l = -1 shares
                        // of the G midpoint (613); otherwise the legacy draw.
                        bool ruleUpPhoton=false, ruleHarmonicSet=false;
                        int ruleFinalLevel=0;
                        if(ruleRates&&!quadrupoleChannelPhoton
                           &&!magneticChannelPhoton&&relativeEnergy<0.0) {
                            static const bool ruleHarmonicCorrection=[]{
                                const char* h=std::getenv("CREM_HARMONIC");
                                return !h||std::strcmp(h,"0")!=0; }();
                            const double levelNow=std::sqrt(
                                pairBindingEnergy(activePair)/(-relativeEnergy));
                            const double angularNowHbar=std::abs(
                                emissionActionRemaining>0.0?emissionAngularGoal
                                    :relativeOrbitalAngularMomentum(s))/hbar;
                            const auto pick=[&](const std::vector<double>& w,double total) {
                                const double u=drawUniformUnit(stochasticPhotonStream)*total;
                                double acc=0.0;
                                for(size_t i=0;i<w.size();++i) {
                                    acc+=w[i];
                                    if(u<acc) return static_cast<int>(i)+1;
                                }
                                return static_cast<int>(w.size());
                            };
                            if(ruleSState&&ruleSTotal>0.0) {
                                photonHarmonic=pick(ruleSRates,ruleSTotal);
                                ruleHarmonicSet=true;
                            } else if(!ruleSState) {
                                ruleUpPhoton=ruleUpTotal>0.0&&ruleE1Rate>0.0
                                    &&drawUniformUnit(stochasticPhotonStream)
                                        <ruleUpTotal/ruleE1Rate;
                                if(ruleUpPhoton) {
                                    photonHarmonic=pick(ruleUpRates,ruleUpTotal);
                                    ruleHarmonicSet=true;
                                } else if(downChannelRule()&&ruleHarmonicCorrection) {
                                    const double u=drawUniformUnit(stochasticPhotonStream);
                                    const int nLev=static_cast<int>(std::lround(levelNow));
                                    const int lNow=static_cast<int>(std::floor(angularNowHbar+1.0e-6));
                                    int harmonic=1;
                                    if(lNow>=1&&nLev-1>=lNow) {
                                        const std::vector<double> w=downChannelShares(nLev,lNow);
                                        double tot=0.0; for(double x: w) tot+=x;
                                        double acc=0.0;
                                        harmonic=nLev-(lNow+static_cast<int>(w.size())-1);
                                        for(size_t i=0;i<w.size();++i) {
                                            acc+=w[i]/tot;
                                            if(u<acc) { harmonic=nLev-(lNow+static_cast<int>(i)); break; }
                                        }
                                    }
                                    photonHarmonic=harmonic;
                                    ruleHarmonicSet=true;
                                }
                            }
                            ruleFinalLevel=static_cast<int>(std::lround(levelNow-photonHarmonic));
                        }
                        if(!ruleHarmonicSet&&e1CoRotating&&!quadrupoleChannelPhoton
                           &&!magneticChannelPhoton&&relativeEnergy<0.0) {
                            const double drawn=std::max(1.0,std::round(
                                eccentricOrbitHarmonicNumberExact(
                                    osculatingEccentricity,e1HarmonicDraw,true)));
                            const double level=std::sqrt(
                                pairBindingEnergy(activePair)/(-relativeEnergy));
                            const double angularNow=std::abs(
                                emissionActionRemaining>0.0?emissionAngularGoal
                                    :relativeOrbitalAngularMomentum(s))/hbar;
                            const double fits=std::floor(
                                level-(angularNow-1.0)-0.5+1.0e-4);
                            photonHarmonic=std::max(1.0,std::min(drawn,fits));
                        }
                        // CAPTURE LANDS ON THE LADDER (audit 549; default,
                        // CREM_NO_CAPTURE_LADDER=1 restores hbar omega).  A
                        // photon of an unbound pair with hbar omega > K would
                        // bind it at E = K - hbar omega, off the ladder; and
                        // near the periapsis of a sub-hbar passage hbar omega
                        // reaches keV (hbar omega/E_kin ~ 2 hbar/L), which
                        // has no final state at all.  The photon hbar omega(r)
                        // leaves where the orbit's local frequency is omega
                        // (stationary phase); read the way Kramers assigns a
                        // classical frequency to a level, n_cl =
                        // sqrt(B/(hbar omega - K)) belongs to n = round(n_cl),
                        // and the photon takes K + B/n^2; n_cl < 1/2 (below the
                        // band of n = 1) has no final state and is refused.
                        // On a Coulomb hyperbola this gives sigma_n within
                        // 0.82-0.97 of Kramers' for every n (Ps, H, 0.01-1 eV;
                        // cap549c.py) where hbar omega alone gave n_cl ~ 0.02.
                        static const bool captureLadder=
                            std::getenv("CREM_NO_CAPTURE_LADDER")==nullptr;
                        if(captureLadder&&!(relativeEnergy<0.0)
                           &&!magneticChannelPhoton
                           &&firedPhotonEnergy>relativeEnergy) {
                            const double binding=pairBindingEnergy(activePair);
                            const double classicalLevel=std::sqrt(binding
                                /(firedPhotonEnergy-relativeEnergy));
                            if(classicalLevel<0.5) {
                                stochasticThreshold=
                                    drawEmissionThreshold(stochasticPhotonStream);
                                continue;
                            }
                            const double level=std::max(1.0,
                                std::round(classicalLevel));
                            double captureEnergy=relativeEnergy
                                +binding/(level*level);
                            const double invariant=
                                (firstMass+secondMass)*c*c+relativeEnergy;
                            if(invariant>0.0)
                                captureEnergy-=captureEnergy*captureEnergy
                                    /(2.0*invariant);
                            if(std::getenv("CREM_DEBUG_LADDER"))
                                std::fprintf(stderr,"CAPTURE K=%.9e hbar_omega=%.9e"
                                    " n_cl=%.6f n=%.0f photon=%.9e\n",
                                    relativeEnergy,firedPhotonEnergy,
                                    classicalLevel,level,captureEnergy);
                            firedPhotonEnergy=captureEnergy;
                        }
                        const double ladder=actionRulePhotonEnergy(
                            relativeEnergy,photonHarmonic);
                        if(levelWeightTrace()) {   // audit 708: the same photon from the weight-0 energy
                            levelWeights.record(3,s);
                            double e0=conservativeParticleEnergy(s,0.0);
                            const double binding=pairBindingEnergy(activePair);
                            if(emissionActionRemaining>0.0&&e0<0.0) {
                                const double owed=std::sqrt(binding/(-e0))-emissionActionRemaining;
                                if(owed>0.0) e0=-binding/(owed*owed);
                            }
                            const double ladder0=actionRulePhotonEnergy(e0,photonHarmonic);
                            std::fprintf(stderr,"LEVELW708 photon n1 %.12f n0 %.12f E1 %.12e E0 %.12e"
                                " ph1 %.12e ph0 %.12e dph %.6e k %.0f\n",
                                relativeEnergy<0.0?std::sqrt(binding/(-relativeEnergy)):0.0,
                                e0<0.0?std::sqrt(binding/(-e0)):0.0,relativeEnergy,e0,ladder,ladder0,
                                ladder-ladder0,photonHarmonic);
                        }
                        if(std::getenv("CREM_DEBUG_LADDER"))
                            std::fprintf(stderr,"LADDER E_rel=%.9e n=%.6f "
                                "type=%s hbar_omega=%.9e photon=%.9e\n",
                                relativeEnergy,relativeEnergy<0.0
                                    ?std::sqrt(pairBindingEnergy(activePair)
                                               /(-relativeEnergy)):0.0,
                                magneticChannelPhoton?"M1"
                                    :(quadrupoleChannelPhoton?"E2":"E1"),
                                photonEnergy,ladder);
                        if(std::getenv("CREM_DEBUG_LADDER"))
                            std::fprintf(stderr,"LADDER   e=%.4f countFactor=%.6f "
                                "harmonic=%.0f\n",osculatingEccentricity,
                                e1CountFactor,photonHarmonic);
                        if(drift850) {   // audit 850: one line per photon decision, then reset
                            const double e=levelEnergy(s);
                            const double nOrb=e<0.0?std::sqrt(pairBindingEnergy(activePair)/(-e)):0.0;
                            double sp=0.0, sd=0.0; for(int k=0;k<7;++k) { sp+=drift850Photon[k]; sd+=drift850Dynamics[k]; }
                            const double pm=sp+drift850Share;
                            const double rest=drift850Started?(e-drift850LastEnergy)-sp-drift850Rotation-sd:0.0;
                            std::fprintf(stderr,"DRIFT850 t %.9e dt %.6e started %d n_orb %.12f Jowed %.12f n_rules %.12f E %.15e share %.9e"
                                " P %.9e R %.9e Dy %.9e X %.9e incr %ld steps %ld"
                                " Pp %.6e %.6e %.6e %.6e %.6e %.6e %.6e Dp %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n",
                                s.time,s.time-drift850LastTime,int(drift850Started),nOrb,emissionActionRemaining,ruleLevel,e,drift850Share,
                                pm,drift850Rotation,sd,rest,drift850Increments,drift850Steps,
                                drift850Photon[0],drift850Photon[1],drift850Photon[2],drift850Photon[3],drift850Photon[4],drift850Photon[5],drift850Photon[6],
                                drift850Dynamics[0],drift850Dynamics[1],drift850Dynamics[2],drift850Dynamics[3],drift850Dynamics[4],drift850Dynamics[5],drift850Dynamics[6]);
                            drift850Photon.fill(0.0); drift850Dynamics.fill(0.0);
                            drift850Share=drift850Rotation=0.0; drift850Steps=drift850Increments=0;
                            drift850LastEnergy=e; drift850LastTime=s.time; drift850Started=true;
                        }
                        if(ruleRates&&std::getenv("CREM_DEBUG_LADDER"))
                            std::fprintf(stderr,"RULES n=%.9f L=%.9f sE1=%.12e sE2=%.12e"
                                " up=%.12e downE1=%.12e E2=%.12e M1=%.12e type=%s"
                                " k=%.0f m=%d up_photon=%d n_final=%d\n",
                                ruleLevel,ruleAngularHbar,ruleSTotal,ruleSQuadrupoleTotal,
                                ruleUpTotal,ruleSState?0.0:ruleE1Rate-ruleUpTotal,
                                ruleE2Rate,ruleM1Rate,
                                magneticChannelPhoton?"M1"
                                    :(quadrupoleChannelPhoton?"E2":"E1"),
                                photonHarmonic,quadrupoleChannelPhoton?ruleQuadrupoleM:0,
                                int(ruleUpPhoton),ruleFinalLevel);
                        if(std::isfinite(ladder)) {
                            if(!(ladder>0.0)||magneticChannelPhoton) {
                                stochasticThreshold=nextThreshold("refused");   // audit 787
                                continue;
                            }
                            firedPhotonEnergy=ladder;
                            if(!windowScalesAngularMomentum()) {
                                const double level=std::sqrt(
                                    pairBindingEnergy(activePair)
                                    /(-relativeEnergy));
                                // An open window's goal is where this
                                // photon starts from.
                                const double base=emissionActionRemaining>0.0
                                    ?emissionAngularGoal
                                    :relativeOrbitalAngularMomentum(s);
                                const double angular=std::abs(base);
                                // Action owed down to the photon's target
                                // (audit 826: a whole rung, so n - n' may be
                                // fractional; with the switch, Delta n).
                                const double steps=actionRuleOwedAction(
                                    level,photonHarmonic);
                                const double transfer=quadrupoleChannelPhoton
                                    ?photonOrbitalTransferHbar(
                                        PhotonMultipole::E2,ruleQuadrupoleM,
                                        angular/hbar,0.0)
                                    :(ruleUpPhoton?-1.0:axialPhotonSpinSign(angular));
                                emissionActionRemaining+=steps;
                                emissionAngularActionRemaining+=steps;   // audit 829
                                emissionActionQueued+=steps;
                                emissionAngularQueued+=transfer;
                                emissionAngularGoal=base-transfer*hbar;
                                emissionAngularRemaining=
                                    (relativeOrbitalAngularMomentum(s)
                                     -emissionAngularGoal)/hbar;
                            }
                        }
                    }
                    // KINEMATIC CEILING, and why nothing here tries to
                    // raise it.  applyStochasticDipolePhoton moves only the
                    // velocities: the positions, and therefore the potential
                    // energy, are untouched at the emission instant.  So the
                    // photon can be paid for out of the CM KINETIC energy and
                    // nothing else, and its own guard refuses anything larger.
                    //
                    // That ceiling bites hard, because hbar*omega_orb is not
                    // small against it.  The virial theorem puts the kinetic
                    // energy of a circular orbit at exactly the binding
                    // energy, while hbar*omega/E_bind = 2 sqrt(a_Ps/a) -- two
                    // at the pair Bohr radius and worse as the orbit tightens.
                    // Measured as a fraction of the orbital PERIOD on which a
                    // photon of n hbar*omega fits at all:
                    //
                    //     e      n=1      n=5      n=16
                    //     0      0        0        0
                    //     0.3    0        0        0
                    //     0.5    0.149    0        0
                    //     0.9    0.113    0.017    0
                    //     0.97   0.098    0.015    0.003
                    //
                    // A circular or mildly eccentric orbit cannot emit the
                    // fundamental ANYWHERE on its period.
                    //
                    // Two "obvious" repairs are both wrong, which is the
                    // reason for this comment rather than a patch.  Keeping
                    // the banked hazard and retrying on a later step
                    // deadlocks outright for e <~ 0.3: the hazard grows
                    // without bound and no photon ever fires.  Relaxing the
                    // guard to the secular path's own condition (W^2-2 W E >
                    // 0, i.e. E < W/2 ~ 511 keV) is not a unification either
                    // -- crem_collapse.hpp can afford that because it removes
                    // the energy from the osculating ELEMENTS, an
                    // orbit-averaged quantity whose reservoir is the binding
                    // energy, whereas an instantaneous kick at fixed position
                    // has only the kinetic energy to draw on.  The two guards
                    // differ because the two emissions differ in kind, not
                    // because one of them is built on the wrong invariant.
                    //
                    // What is left is a real domain limit: the correspondence
                    // prescription hbar*omega_orb and the instantaneous-kick
                    // emission model are mutually inconsistent on a
                    // near-circular orbit, and reconciling them needs a
                    // different emission model -- not a different threshold,
                    // and not a rescaled quantum either.
                    //
                    // The second half of that is worth the arithmetic, since
                    // rescaling is the obvious thing to try.  At n=1 the
                    // virial puts the kinetic energy at the binding energy R
                    // while hbar*omega is 2R, so the ceiling admits a quantum
                    // only below hbar*omega/2.  But the classical hazard is
                    // (1/3) alpha^5 m_e c^2/hbar against Gamma_para's (1/2),
                    // so the quantum that reproduces the measured
                    // positronium lifetime EXACTLY is (2/3) hbar*omega.
                    // Those two demands are incompatible by a factor of 4/3:
                    //
                    //   quantum        lifetime      vs 124.5 ps   ceiling
                    //   hbar*omega     186.74 ps     x1.500        refused
                    //   (2/3)hbar*w    124.49 ps     x1.000        refused
                    //   (1/2)hbar*w     93.37 ps     x0.750        marginal
                    //   (1/3)hbar*w     62.25 ps     x0.500        fits
                    //   m_e c^2          7.01 us     x5.6e4        fits
                    //
                    // The first quantum that actually clears the ceiling
                    // costs a factor of two on the lifetime, worse than the
                    // 1.5 it starts from.  So no rescaling in EITHER
                    // direction buys the ceiling without losing the
                    // comparison, which is a stronger statement than the
                    // earlier "do not raise the quantum" and closes the
                    // direction the other way too.
                    // Production does not meet this: essentially every photon
                    // fires through the secular path (this one's hazard is
                    // ~5.5e-5 per orbit, and a --mode 2 run instrumented at
                    // this call site recorded zero calls).  Refusals are
                    // reported below through recoil.emitted.
                    // OPEN THE WINDOW instead of kicking.  The kinematic
                    // ceiling documented above makes the instantaneous kick
                    // unusable here -- at n <= 1, which is the model's whole
                    // domain, hbar*omega/E_kinetic = 2/n >= 2 and the guard
                    // refuses every photon, silently.  Two repairs were
                    // measured and both fail: keeping the banked hazard and
                    // retrying deadlocks for e <~ 0.3 (the photon fits
                    // nowhere on such an orbit), and no rescaling of the
                    // quantum works in either direction, the ceiling wanting
                    // E < hbar*omega/2 while the measured positronium
                    // lifetime wants (2/3) hbar*omega.
                    //
                    // What does work is changing the emission's KIND rather
                    // than its size: pay the quantum out over a window one
                    // orbital period long.  At no instant is more than a
                    // differential removed, and across the window the
                    // POSITIONS evolve, so the energy comes from the orbit --
                    // from the potential well -- instead of from the frozen
                    // instant's kinetic energy.  That is the same change of
                    // kind the secular path already relies on, carried out
                    // on a resolved trajectory.  Measured: at n=1 the orbit
                    // goes 105.8 -> 35.3 pm, still 184x above the Compton
                    // barrier, so there is always somewhere to fall to.
                    //
                    // The increments are handed to the same
                    // applyStochasticDipolePhoton as before, which is what
                    // keeps the relativistic bookkeeping exact and, as a
                    // bonus, carries the right angular momentum: scaling the
                    // relative momentum's magnitude gives dE/dL = v^2/(v_t r),
                    // equal to omega for a circular orbit -- the ratio a
                    // rotating E1 dipole actually radiates -- and within
                    // 0.25% of it at the measured median emission
                    // eccentricity of 0.05.  That holds for hbar omega; a
                    // ladder photon carries its own Delta J and Delta L and
                    // the window pays those instead (audit 399, above).
                    //
                    // The cost, stated plainly: the trajectory is no longer
                    // exactly conserved between photons, since a continuous
                    // force acts inside the window.  The duty cycle bounds
                    // that at 1.5e-6 -- one photon per 669000 orbits, one
                    // orbit long -- so 99.99985% of the trajectory keeps the
                    // exact conservation this mode is built on.
                    // ACCUMULATE, never overwrite.  At the real hazard --
                    // one photon per 669000 orbits against a window one
                    // orbit long -- two windows overlapping is a 1.5e-6
                    // event and the policy hardly matters; overwriting
                    // would nevertheless discard an unpaid remainder, which
                    // is an energy leak rather than a modelling choice.
                    // BLEND, don't overwrite, the direction the still-unpaid
                    // remainder is paid out along -- overwriting silently
                    // handed the old window's whole unpaid remainder to the
                    // new photon's direction, which conserves the energy (it
                    // is accumulated, not replaced) but not the momentum of
                    // that already-committed-but-unpaid share.  Weighted by
                    // energy, since that is what each direction is worth in
                    // the payout below.
                    const Vec3 blendedDirection=
                        emissionDirection*emissionRemaining
                            +photonDirection*firedPhotonEnergy;
                    const double blendedNorm=blendedDirection.norm();
                    emissionDirection=blendedNorm>0.0
                        ?blendedDirection*(1.0/blendedNorm):photonDirection;
                    if(!(emissionRemaining>0.0))
                        ladderOpenEnergy=levelEnergy(s);
                    ladderQueued+=firedPhotonEnergy;
                    emissionRemaining+=firedPhotonEnergy;
                    // One orbital period: an E1 photon of frequency omega
                    // cannot be assembled from a shorter wave train.
                    emissionRate=emissionRemaining
                        /(2.0*pi/std::max(omega,1.0e-300));
                    // ADIABATIC: a ladder photon is a sizable share of J
                    // (3 -> 2: 1/3, and 0.94 eV against a kinetic energy of
                    // 0.76 eV), and paid in one period it drains the kinetic
                    // energy at an r the orbit has no time to leave, so L,
                    // capped at r |p|, goes with it (measured: L 3 -> 0.04
                    // hbar).  The window therefore lasts until J changes by
                    // at most a fraction eps per orbit -- the real wave train
                    // is ~1/Gamma, far longer still -- and then dE = omega dJ
                    // is the ratio a near-circular orbit can give at all.
                    if(emissionActionRemaining>0.0) {
                        static const double eps=
                            std::getenv("CREM_LADDER_WINDOW_FRACTION")
                            ?std::atof(std::getenv("CREM_LADDER_WINDOW_FRACTION"))
                            :0.01;
                        const double e=levelEnergy(s);
                        if(levelWeightTrace()) levelWeights.record(4,s);
                        const double level=e<0.0?std::sqrt(
                            pairBindingEnergy(activePair)/(-e)):1.0;
                        const double periods=std::max(1.0,
                            emissionActionRemaining/(eps*level));
                        emissionActionRate=emissionActionRemaining
                            /(periods*2.0*pi/std::max(omega,1.0e-300));
                    }
                    const StochasticPhotonRecoil recoil{true,firedPhotonEnergy,
                                                        photonDirection};
                    if(std::getenv("CREM_DEBUG"))
                        std::cerr<<"  PHOTON t="<<s.time*1e12<<"ps r="
                                 <<separation(s)*1e15<<"fm hbar*omega="
                                 <<photonEnergy<<"J emitted="<<recoil.emitted
                                 <<" n=("<<photonDirection.x<<','
                                 <<photonDirection.y<<','
                                 <<photonDirection.z<<')'<<std::endl;
                    stochasticThreshold=nextThreshold("photon");   // audit 787
                }
            }
        }
    }
    // Reaching the simulated-time ceiling and an external stop request (an
    // exhausted wall-clock budget in the CREM collapse estimator, or the
    // visual window closing) are both "we stopped watching before the
    // boundary", not a numerical breakdown -- both are reported the same way.
    if (outcome != SimulationOutcome::ReachedCutoff && isFinite(s)
        && (s.time >= observationTime || reachedObservationCeiling
            || externalStopRequested)) {
        outcome = SimulationOutcome::ObservationLimit;
        stopReason=externalStopRequested
            ?SimulationStopReason::StopRequested
            :SimulationStopReason::ObservationTimeLimit;
        elapsedTime = s.time;
        finalRadiatedEnergy = s.radiatedEnergy;
    }
    if (options.collectFrames && outcome == SimulationOutcome::ObservationLimit
        && (frames.empty() || frames.back().time < s.time)) {
        frames.push_back(makeFrame(s));
        if (options.frameReady) options.frameReady(frames.back());
    }
    return {s, outcome, stopReason, minimumSeparation, elapsedTime,
            finalRadiatedEnergy, maximumBeta, std::move(frames)};
}

inline SimulationResult simulate(std::uint64_t seed, int selectedPhenomenon,
                          SimulationOptions options = {}) {
    const double reducedMass = firstMass * secondMass / (firstMass + secondMass);
    // Every scenario starts at the positronium scale, not hydrogen's.  The
    // unbound scenarios inherit it too: their speeds are quoted as multiples
    // of the circular speed at the starting separation, so the trajectories
    // keep their character and only the overall scale moves.
    // Bohr radius OF THE PAIR, hbar^2/(mu k |q1 q2|) -- not positronium's, and
    // certainly not hydrogen's.  105.8 pm for e+e-, 512 fm for mu+mu-, 57.6 fm
    // for p+pbar.  The orbit carrying L = hbar sits here, which is also where
    // the binding energy matches the measured one.
    // a_n = n^2 a_pair.  gInitialPrincipalLevel is 1 unless --level says
    // otherwise, and at 1 this is bit-identical to the historical expression.
    // --start-radius overrides the ladder entirely; with it unset this is
    // bit-identical to the historical expression.
    const double initialSeparation = gInitialSeparationOverride > 0.0
        ? gInitialSeparationOverride
        : pairBohrRadius(activePair)
            * static_cast<double>(gInitialPrincipalLevel)
            * static_cast<double>(gInitialPrincipalLevel);
    const double circularSpeed =
        std::sqrt(pairCoulombStrength / (reducedMass * initialSeparation));
    const double escapeSpeed = std::sqrt(2.0) * circularSpeed;
    std::mt19937_64 random(seed);
    std::uniform_real_distribution<double> unitRandom(0.0, 1.0);
    std::uniform_real_distribution<double> signedRandom(-1.0, 1.0);
    std::uniform_real_distribution<double> azimuth(0.0, 2.0*pi);
    const auto randomDirection = [&]() {
        const double z = signedRandom(random);
        const double phi = azimuth(random);
        const double radial = std::sqrt(1.0 - z*z);
        return Vec3{radial*std::cos(phi), radial*std::sin(phi), z};
    };

    State s;
    s.firstPosition =
        {initialSeparation * secondMass / (firstMass + secondMass), 0, 0};
    s.secondPosition =
        {-initialSeparation * firstMass / (firstMass + secondMass), 0, 0};

    // The selected branch chooses a physically useful sampling range while
    // all actual initial values inside that range remain random.
    // Menu order is para, ortho, direct collision, scattering. Internally the
    // samplers retain the order direct, scattering, para, ortho.
    //
    // SCENARIOS 2 AND 3 ARE NOW THE SAME ENSEMBLE, and the menu entry is a
    // label rather than a selection.  They differed only in how the mutual
    // moment angle was imposed -- exactly aligned against exactly
    // anti-aligned under quantization, either side of cos = 0.5 under the
    // band -- and with both impositions removed the orbital sampling below is
    // identical for the two.  Measured over 2000 prepared states each
    // (audit 91): both give 24.7% of draws on the para side of the threshold
    // and 75.3% on the ortho side, the same mean cosine -0.0038 and the same
    // |mu1+mu2|/mu of 1.3293.  What still separates a para trajectory from an
    // ortho one is the angle it happened to DRAW, read off below, not the
    // number passed in here.  --spin-quantization restores the old meaning.
    const std::array<int, 5> scenarioForMenuChoice = {0, 2, 3, 0, 1};
    const int sampledScenario = scenarioForMenuChoice[selectedPhenomenon];
    double radialSpeed = 0.0;
    double tangentialSpeed = 0.0;
    if (sampledScenario == 0) {
        radialSpeed = -escapeSpeed * (0.35 + 0.40 * unitRandom(random));
        tangentialSpeed = circularSpeed * (0.001 + 0.004 * unitRandom(random));
    } else if (sampledScenario == 1) {
        const double speed = escapeSpeed * (1.05 + 0.35 * unitRandom(random));
        const double tangentialFraction = 0.35 + 0.35 * unitRandom(random);
        tangentialSpeed = speed * tangentialFraction;
        radialSpeed = -speed * std::sqrt(1.0 - tangentialFraction*tangentialFraction);
    } else {
        // Bound scenarios are now centred on the circular orbit at a_Ps, which
        // is the L = hbar state: at this separation L = f * hbar exactly, with
        // f the tangential speed in units of the circular speed.  The old band
        // f in [0.72, 0.97] sat entirely BELOW the ground state, so every
        // sampled orbit was more tightly bound than positronium actually is.
        // The band now straddles it, leaving a comparable spread.
        //
        // WHAT THIS BAND ACTUALLY PREPARES, worked out rather than assumed.
        // With v_circ^2 = K/r at r = a_Ps, and f_r the radial speed in the
        // same units,
        //
        //     a_0/a_Ps = 1/(2 - f_r^2 - f^2),   n_E = sqrt(a_0/a_Ps),
        //     e_0^2    = 1 + f^2 (f_r^2 + f^2 - 2),
        //
        // so the sampled state carries TWO different Bohr levels: an
        // angular-momentum one, L/hbar = f, and an energy one, n_E.  Setting
        // them equal gives (f^2-1)^2 = 0, i.e. they agree at f = 1 and NOWHERE
        // ELSE in the band.  Everywhere else the state has e_0 up to 0.28 and
        // is not a Bohr state at all -- which matters only because other parts
        // of the model then apply ladder concepts to it: quantumFor reads the
        // ENERGY level, clampAboveGroundStateAngularMomentum reads the
        // ANGULAR-MOMENTUM one.
        //
        // Consequences, measured:
        //   * n_E runs 0.903-1.166 and P(n_E < 1) = 0.493, so about HALF of
        //     all trajectories are prepared below the ground state.  That is
        //     what makes --ground-state-floor unusable at level 1: the floor
        //     declares them settled before they move (see
        //     CremCollapseEstimate::preparedBelowGroundState).
        //   * Half likewise start with L = f*hbar < hbar, below the same
        //     flag's angular-momentum floor, so the first photon would clamp
        //     L UPWARD -- an emission that increases angular momentum.
        //   * The band is centred on f = 1 but NOT on n = 1: 1/(2 - f^2) is
        //     convex, so E[a_0/a_Ps] = 1.0288 and E[n_E] = 1.0117.  The
        //     ensemble sits 2.9% outside the ground-state radius on average.
        //   * It is not a small effect on the headline observable.  Holding f
        //     fixed, the mean collapse time is 108.6 ps at f=0.88, 188.0 at
        //     f=1.00 and 367.2 at f=1.12 -- a factor 3.4 across the band
        //     (classical t ~ a^3 predicts 4.6).  Decomposing the variance,
        //     sigma/mean is 1.127 with the band against ~0.93 at fixed f, so
        //     the band supplies about 32% of the collapse time's variance and
        //     the photon process the other 68%.
        //
        // The WIDTH is inherited, not derived: it was kept "comparable" to the
        // old band's when the centring was corrected.  Deriving it instead --
        // as the width of an SED fluctuation-dissipation equilibrium -- is the
        // --zpf thread, not a constant that can be written down here.  The
        // sharp alternative (f = 1, f_r = 0 exactly, so n_E = L/hbar = 1 and
        // e_0 = 0) is a one-line change that would make the two level
        // definitions agree by construction; it is NOT taken here because it
        // moves the production mean by -12% and that is a decision about what
        // the model claims, not a bug fix.
        //
        // SHARP PREPARATION, taken.  f = 1 and f_r = 0 exactly, so
        // n_E = L/hbar = 1 and e_0 = 0: the two Bohr-level definitions agree
        // BY CONSTRUCTION rather than at one point of a band, and --level n
        // becomes an exact Bohr state (at r = n^2 a_Ps a circular orbit has
        // L = n hbar and E = -R/n^2 identically).  What is given up is a
        // spread whose WIDTH was never derived -- it was inherited from the
        // old [0.72, 0.97] band when the centring was corrected -- and which
        // supplied about 32% of the collapse time's variance while moving its
        // mean by a factor of 3.4 depending on where in the band a trajectory
        // sat.  The remaining spread is the emission process, which is what
        // the collapse time's spread ought to mean.
        //
        // The two random draws are still CONSUMED, not removed: dropping them
        // would reseed every subsequent draw in the stream and make this a
        // wholesale change of trajectory rather than a change of initial
        // condition, destroying comparability with everything measured
        // before.
        const double bandRadial = -0.10 + 0.20 * unitRandom(random);
        const double bandTangential = 0.88 + 0.24 * unitRandom(random);
        // CREM_INITIAL_BAND=1 restores the old sampled band, kept one flag
        // away for regression comparison -- the same opt-out shape the
        // harmonic correction uses, and for the same reason.
        const char* bandEnv = std::getenv("CREM_INITIAL_BAND");
        const bool sampledBand = bandEnv && std::strcmp(bandEnv, "0") != 0;
        radialSpeed = sampledBand ? circularSpeed * bandRadial : 0.0;
        tangentialSpeed = circularSpeed
            * (sampledBand ? bandTangential : 1.0);
        // CREM_INITIAL_ANGULAR_MOMENTUM=J0 (audit 301): the same Bohr ENERGY
        // level as the sharp preparation, but with L = J0 times the circular
        // value -- the family that connects the Bohr circular start (J0 = 1)
        // to the quantum 1s state (L = 0).  At r = a_n vis-viva gives
        // |v| = v_circ for ANY orbit with semi-major axis a_n, so only the
        // velocity's direction changes: f = J0, f_r = sqrt(1 - J0^2), which by
        // the formulas above gives a_0 = a_n exactly and e_0 = sqrt(1 - J0^2).
        // The radial component is taken outgoing.  Off by default; the two
        // band draws above are still consumed, so the stream is unchanged.
        // J0 = 0 is excluded: the orbital plane is undefined there.
        const char* jEnv = std::getenv("CREM_INITIAL_ANGULAR_MOMENTUM");
        if (gMicrocanonicalStart) {
            // J0^2 uniform on [0, 1] from the tangential band draw, the
            // radial direction from the radial one (the ensemble holds both
            // senses equally); see gMicrocanonicalStart.  Same clamp as
            // below: J0 = 0 leaves the orbital plane undefined.
            const double j0 = std::clamp(
                std::sqrt(std::max(0.0, (bandTangential - 0.88) / 0.24)),
                1.0e-3, 1.0);
            const double sense = bandRadial < 0.0 ? -1.0 : 1.0;
            radialSpeed = sense * circularSpeed * std::sqrt(1.0 - j0*j0);
            tangentialSpeed = circularSpeed * j0;
        } else if (gInitialAngularMomentumFraction > 0.0 || jEnv) {
            const double j0 = std::clamp(gInitialAngularMomentumFraction > 0.0
                ? gInitialAngularMomentumFraction : std::atof(jEnv), 1.0e-3, 1.0);
            radialSpeed = circularSpeed * std::sqrt(1.0 - j0*j0);
            tangentialSpeed = circularSpeed * j0;
        }
    }
    const Vec3 relativeVelocity{radialSpeed, tangentialSpeed, 0.0};
    s.firstVelocity = relativeVelocity * (secondMass / (firstMass + secondMass));
    s.secondVelocity = relativeVelocity * (-firstMass / (firstMass + secondMass));
    // CREM_COM_DRIFT: give the WHOLE pair a common velocity, in units of c,
    // normal to the orbital plane.  Off by default; any nonzero value is a
    // numerical experiment, the same shape as --zpf-scale's "anything other
    // than 1 is not the physical field".
    //
    // The bound initial conditions are otherwise prepared at exactly zero
    // total momentum, so the two velocities are equal and opposite.  A common
    // drift is what makes both share a velocity SENSE, and it is not a
    // cosmetic relabelling of the frame for the dipole sector: the motional
    // electric dipole is p_i = gamma (v_i x mu_i)/c^2, so with v_1 = -v_2 the
    // drift-free pair has para's two p cancel and ortho's add, while a common
    // drift contributes the same v_drift x mu_i to both and therefore reverses
    // which channel adds.  That is the asymmetry this switch exists to expose;
    // it is deliberately applied normal to the plane so the internal orbit is
    // untouched and the drift enters as a boost rather than as a perturbed
    // orbit.
    //
    // SCOPE, measured, and the reason to read this before trusting a result
    // from it: the drift reaches the mechanical seed run and the carried
    // dipoles, but NOT the secular collapse estimator, which is frame-locked
    // to the pair's zero-momentum frame twice over -- estimateCremCollapse
    // holds centreOfMassVelocity at zero by construction ("starts at the true
    // zero and only ever moves because a photon kicked it"), and
    // orbitAveragedBmtAngularVelocities rebuilds every quadrature node's
    // velocities from the orbital elements as +-relativeVelocity*(m/M), with
    // no drift term.  So a common drift is projected straight back out of the
    // collapse integral.  Measured at 0.30 c: the Kaplan-Meier collapse time
    // does not move at all (147.818 ps para and 147.819 -> 147.820 ps ortho,
    // against a 12-run sigma/mean of 1e-5) -- STAMP: level 2, floor on,
    // s_max 0.30, deterministic emission, 12 runs, budget not recorded.
    // What is load-bearing here is the DIFFERENCE being zero, which is
    // configuration-independent in the way the argument below needs; the
    // absolute 147.8 is not comparable with today's defaults --
    // while the pair's total motional
    // dipole changes by 86x.  A null collapse-time result from this switch is
    // therefore a statement about the estimator's scope, NOT about physics,
    // and must not be reported as one.  Making it a real measurement means
    // seeding centreOfMassVelocity from the initial state and carrying the
    // drift into the quadrature -- both of which touch that documented
    // zero-momentum assumption deliberately.
    if(const char* driftText=std::getenv("CREM_COM_DRIFT")) {
        const double drift=std::atof(driftText)*c;
        if(std::isfinite(drift)&&drift!=0.0) {
            const Vec3 driftVelocity{0.0,0.0,drift};
            s.firstVelocity=s.firstVelocity+driftVelocity;
            s.secondVelocity=s.secondVelocity+driftVelocity;
        }
    }

    s.firstDipole = randomDirection() * firstMagneticMoment;
    // SPIN QUANTIZATION, third floor of --ground-state-floor and the one that
    // gives the channels a dynamical difference instead of a label.
    //
    // Sampled normally, the mutual angle is drawn from a RANGE -- para gets
    // cos >= 0.5, ortho everything below -- and that range is why the one
    // exact mechanism the model owns does not survive.  The M1 power is
    // computed coherently from the total moment m = mu1 + mu2, so at cos = -1
    // it cancels EXACTLY (measured: 0.0000e+00, not merely small) while at
    // cos = +1 it interferes constructively.  That is the same shape as the
    // QED selection rule, where C|n gamma> = (-1)^n against
    // C|Ps> = (-1)^(L+S) closes the leading channel for one spin state and
    // pushes it an order of alpha higher.  But averaged over the sampled
    // range the M1 share came out 1.875e-3 for para against 1.903e-3 for
    // ortho -- a difference consistent with zero.  The mechanism exists at
    // the endpoint and is washed out by the sampling.
    //
    // Quantizing S removes the range: S=0 and S=1 are exact states, so the
    // moments are exactly aligned or exactly anti-aligned, not somewhere in
    // a band.  Opposite charges invert the spin-moment relation, which is why
    // ANTI-parallel spins (para, S=0) give ALIGNED moments -- see the README's
    // Sonda 4, where that reversal is derived and measured.
    //
    // Like the other imported facts this is IMPORTED.  It does not derive the
    // photon count: 2 against 3 is a statement about the final state's
    // C-parity, and this model has no annihilation dynamics at all -- no
    // contact channel and no rate, established separately.  What it buys is
    // that the channel difference becomes a property of the configuration
    // rather than of the --phenomenon switch.
    //
    // Gated on gSpinQuantization, which is OFF by default and independent of
    // --ground-state-floor.  It used to ride on that flag, which also zeroes
    // the emission hazard at n=1 and so stopped every trajectory before the
    // collision boundary -- meaning the one configuration that realizes this
    // asymmetry was exactly the one that could never be run to annihilation.
    // See gSpinQuantization's comment for the measured cost of the band.
    // THE MUTUAL ANGLE IS NOW SAMPLED FREELY, and this is a deliberate
    // removal of TWO impositions rather than one.  Both of the old branches
    // decided the configuration in advance:
    //
    //   quantized  second moment set to +-first, i.e. cos = +-1 exactly;
    //   band       a rejection loop that redrew until cos landed on the side
    //              of 0.5 the selected channel wanted.
    //
    // The second was not the free alternative to the first: it imposed a
    // threshold instead of a point.  A model whose quantization is supposed
    // to COME OUT of the dynamics cannot be handed either.  So the direction
    // is drawn uniformly and the channel is a CLASSIFICATION of what was
    // drawn (dipoleAlignment >= 0.5 below), not an input to it.
    //
    // What this costs, stated because it is not small.  The exact
    // cancellation |mu1+mu2| = 0 that made the coherent M1 channel a real
    // para/ortho asymmetry is a property of cos = -1, and a uniform draw
    // reaches it with probability zero.  Audit 91 measures the damage.
    //
    // Reproducibility: randomDirection consumes two draws from the shared
    // mt19937_64, and the quantized branch consumed NONE for the second
    // moment.  Every seeded number quoted in earlier audit sections therefore
    // moves.  gSpinQuantization (now OFF by default, --spin-quantization)
    // restores the old branch for reproducing them.
    // CHANNEL CONDITIONING (audit 143).  With both impositions gone, menu 1
    // and menu 2 sampled the identical ensemble and the menu entry was a
    // label.  They are two ensembles again, and by CONDITIONING rather than
    // imposition: the direction is drawn exactly as the free draw draws it,
    // and a draw is kept only if the model's OWN classifier -- the same
    // dipoleAlignment >= 0.5 used below -- puts it in the requested channel.
    // Nothing is aligned by hand and no cosine is set, so the accepted states
    // are a sub-ensemble of what menu 5 produces, not the cos = +-1 import
    // audit 91 removed.  Menu 5 (scenario 1) is untouched and keeps the free
    // draw with identification after the fact.
    //
    // The acceptance rates are the measured shares, about 24.7% for para and
    // 75.3% for ortho, so this costs about four draws per para state and 1.3
    // per ortho one; the cap exists so a pathological moment magnitude cannot
    // spin here forever, and falling through it leaves the free draw's state,
    // which the classifier below then labels honestly.
    //
    // Every seeded number quoted for menus 1 and 2 moves, because the loop
    // consumes draws from the shared stream.  CREM_FREE_CHANNEL_DRAW restores
    // the unconditioned behaviour for reproducing them.
    if(gSpinQuantization && (sampledScenario==2||sampledScenario==3)) {
        const double sign = sampledScenario==2 ? 1.0 : -1.0;
        s.secondDipole = s.firstDipole
            * (sign*secondMagneticMoment/firstMagneticMoment);
    } else {
        s.secondDipole = randomDirection() * secondMagneticMoment;
        static const bool freeChannelDraw=
            std::getenv("CREM_FREE_CHANNEL_DRAW")!=nullptr;
        if(!freeChannelDraw&&(sampledScenario==2||sampledScenario==3)) {
            const bool wantPara = sampledScenario==2;
            const double scale=firstMagneticMoment*secondMagneticMoment;
            for(int attempt=0;attempt<10000;++attempt) {
                const double alignment=scale>0.0
                    ?dot(s.firstDipole,s.secondDipole)/scale:0.0;
                if((alignment>=0.5)==wantPara) break;
                s.secondDipole = randomDirection() * secondMagneticMoment;
            }
        }
    }

    // DISCRETE-SYMMETRY TEST HOOK (audit 623; off unless CREM_SYMMETRY_TEST is
    // set).  'P' mirrors the prepared state, r_i, v_i -> -r_i, -v_i, leaving
    // the axial moments alone; 'M' reverses both moments, which together with
    // the antiparticle --pair and a reversed external field is C at fixed
    // spins.  Sign flips are exact in floating point, so an image run can be
    // compared bit for bit.
    if(const char* symmetry=std::getenv("CREM_SYMMETRY_TEST")) {
        if(std::strchr(symmetry,'P')) {
            s.firstPosition=-s.firstPosition; s.secondPosition=-s.secondPosition;
            s.firstVelocity=-s.firstVelocity; s.secondVelocity=-s.secondVelocity;
        }
        if(std::strchr(symmetry,'M')) {
            s.firstDipole=-s.firstDipole; s.secondDipole=-s.secondDipole;
        }
    }
    const double relativeEnergy = 0.5 * reducedMass * relativeVelocity.squaredNorm()
                                - pairCoulombStrength / initialSeparation;
    const double orbitalAngularMomentum =
        reducedMass * cross(Vec3{initialSeparation, 0, 0}, relativeVelocity).norm();
    const double specificEnergy = relativeEnergy / reducedMass;
    const double specificAngularMomentum = orbitalAngularMomentum / reducedMass;
    const double attractionParameter = pairCoulombStrength / reducedMass;
    const double eccentricity = std::sqrt(std::max(0.0, 1.0 + 2.0 * specificEnergy
        * specificAngularMomentum*specificAngularMomentum
        / (attractionParameter*attractionParameter)));
    const double predictedClosestApproach = specificAngularMomentum == 0.0 ? 0.0
        : specificAngularMomentum*specificAngularMomentum
          / (attractionParameter * (1.0 + eccentricity));
    const double dipoleAlignment = dot(s.firstDipole, s.secondDipole)
                                 / (firstMagneticMoment*secondMagneticMoment);
    Phenomenon phenomenon;
    if (radialSpeed < 0.0 && predictedClosestApproach < nuclearCutoff) {
        phenomenon = Phenomenon::DirectCollision;
    } else if (relativeEnergy >= 0.0) {
        phenomenon = Phenomenon::Scattering;
    } else if (dipoleAlignment >= 0.5) {
        phenomenon = Phenomenon::ParaPositronium;
    } else {
        phenomenon = Phenomenon::OrthoPositronium;
    }

    const double defaultObservationTime = phenomenon == Phenomenon::DirectCollision ? 4.0e-16
                                        : phenomenon == Phenomenon::Scattering ? 2.0e-15
                                        : 1.50e-15;
    const double observationTime = options.observationTime > 0.0
                                 ? options.observationTime : defaultObservationTime;
    // Visual mode is a finite-resolution preview. Its looser local tolerance
    // remains substantially smaller than a screen pixel at the displayed
    // scale, while endpoint diagnostics continue to expose accumulated drift.
    const bool directCollision=phenomenon==Phenomenon::DirectCollision;
    // The visual point-particle picture cannot resolve the interior of the
    // configured charge cloud. Stop a direct-collision animation at that
    // model boundary; beam statistics retain the smaller nuclear cutoff.
    const double trajectoryCutoff=options.terminalSeparation>0.0
        ?options.terminalSeparation
        :(directCollision?collisionBoundaryRadius:nuclearCutoff);
    // Audit 624: a bound start is the same state for every seed (sharp
    // preparation), so its photon stream takes the seed explicitly;
    // CREM_MECHANICAL_STATE_STREAM=1 restores the state-only stream.  Unbound
    // starts (experiment 5) keep their stream, bit for bit.
    if(relativeEnergy<0.0&&std::getenv("CREM_MECHANICAL_STATE_STREAM")==nullptr)
        options.photonStreamSeed=(seed^0x6240000000000624ULL)|1ULL;
    MechanicalTrajectoryResult run = runMechanicalTrajectory(
        s, observationTime, trajectoryCutoff, options);
    const double timeToCutoff = run.outcome == SimulationOutcome::ReachedCutoff
                              ? run.elapsedTime : std::numeric_limits<double>::infinity();
    return {std::move(run.frames), {relativeEnergy, orbitalAngularMomentum,
            predictedClosestApproach, dipoleAlignment, timeToCutoff, phenomenon, seed},
            run.outcome, run.stopReason, run.minimumSeparation, run.elapsedTime,
            run.finalRadiatedEnergy, run.maximumBeta};
}
