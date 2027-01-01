#pragma once

// Coupled orbit-averaged classical spin-orbit transport.
//
// Self-contained and order-independent.  It names what it needs through a
// using-directive on positronium::parameters and using-declarations for the
// object types, rather than reopening namespace positronium: the header is
// still textually included inside positronium.cpp's anonymous namespace,
// where reopening a named namespace would create {anonymous}::positronium and
// hide the real one from every later lookup.
//
// It deliberately advances the three angular-momentum reservoirs together:
//
//     J = L_orbit + mu_1/gamma_1 + mu_2/gamma_2.
//
// The magnetic moments follow the same orbit-averaged Thomas-BMT angular
// velocities as the resolved mechanical integrator.  The orbital vector is
// then the conservative reaction required by the same reduced model, rather
// than an independently averaged scalar torque.  Torque from a configured
// external/ZPF field is tracked separately and changes the pair's J instead
// of being spuriously fed into L.  Radiation and photon kicks remain separate
// dissipative operators in crem_collapse.hpp.

#include "electrodynamics.hpp"
#include "pair_configuration.hpp"
#include "physical_constants.hpp"
#include "state.hpp"
#include "state_validity_interpolation.hpp"
#include "vector3.hpp"
#include "zero_point_field.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>

namespace two_body = positronium::kinematics;

using positronium::objects::Vec3;
using positronium::objects::State;
using positronium::objects::StateHistory;
using positronium::objects::DipoleTensor;
using positronium::objects::cross;
using positronium::objects::dot;
using namespace positronium::parameters;

struct OrbitAveragedBmtAngularVelocities {
    Vec3 first;
    Vec3 second;
    // Part driven by configured external/ZPF fields.  It changes the
    // particles' J because the source of that field is outside the reduced
    // two-body system; only the remainder receives an orbital reaction.
    Vec3 firstExternal;
    Vec3 secondExternal;
    // < |d2(mu1+mu2)/dt2|^2 >, the orbit average of the SQUARED coherent
    // second derivative of the pair's total moment -- the quantity the M1
    // Larmor power is actually proportional to.  It is accumulated here, at
    // each phase node, rather than reconstructed downstream from the averaged
    // rates above, because those are two different numbers: < |mu''|^2 > is
    // not |mu''(<omega>)|^2.  See the accumulation below for why the gap is
    // not a refinement but the leading term.
    double coherentSecondDerivativeSquared=0.0;
    // < osculatingOrbitalFrequency >, the orbit average of the SAME
    // instantaneous frequency the ZPF band is tuned to at every node, and the
    // rate at which the pair's integrated orbital phase actually grows.  It is
    // NOT the mean motion: osculatingOrbitalFrequency goes as r^-3/2, so it
    // swings by ((1+e)/(1-e))^3/2 around an eccentric orbit -- 595x at
    // e^2=0.945 -- and its time average comes out 1.5978 n there, not n.  The
    // two coincide only for a circle.  advanceCoupledSecularSpinOrbit advances
    // zeroPointPhase by this, so the secular path accumulates the same
    // integrated phase the mechanical path does one step at a time.
    double averagedOrbitalFrequency=0.0;
    int phaseNodes=0;
    bool valid=false;
};

struct SecularSpinOrbitState {
    Vec3 orbitalAngularMomentum;
    Vec3 firstDipole;
    Vec3 secondDipole;
    // Mirrors State::zeroPointPhase for the orbit-averaged treatment: the
    // ZPF sampled inside orbitAveragedBmtAngularVelocities needs the
    // pair's REAL accumulated phase (advanced by the mean motion below,
    // the same quantity osculatingOrbitalFrequency*dt advances it by on
    // the mechanical path), not a phase frozen at 0 for every checkpoint.
    double zeroPointPhase=0.0;
    // Unit vector towards periapsis.  L fixes only the orbital plane; for an
    // eccentric orbit the apsidal line is additional physical data because
    // the strongest r^-3 fields are sampled preferentially near periapsis.
    // A zero vector is accepted as a backwards-compatible "unspecified"
    // value and replaced by a deterministic in-plane direction.
    Vec3 periapsisDirection;
};
// Audit 695 (print only): called after every substep of advanceCoupledSecularSpinOrbit with the
// time advanced within the call and the state reached; empty unless CREM_PAIR_QM1S_TRACE is set.
inline thread_local std::function<void(double,const SecularSpinOrbitState&)> gSpinSubstepTrace;

struct SecularSpinOrbitAdvance {
    SecularSpinOrbitState state;
    bool completed=false;
    int substeps=0;
    double maximumSubstepAngle=0.0;
    double relativeAngularMomentumResidual=
        std::numeric_limits<double>::infinity();
    Vec3 externalAngularMomentumTransfer;
    // Total rotation of the apsidal line about L applied by
    // orbitAveragedApsidalRate over the call, radians.
    double apsidalAngle=0.0;
};

// Rodrigues rotation.  THE (1.0-cosine) IS NOT A CANCELLATION BUG, and the
// standard rewrites of it -- 2 sin^2(angle/2), or a Taylor branch below some
// small angle -- are measured no-ops here.  Twice now an audit has flagged it
// on sight, so the reason is written down.
//
// The TERM's relative error really is catastrophic: against the exact series
// it is 5.2e-09 at 1e-04 rad and 100% below 1e-08.  It does not reach the
// RESULT, for two reasons that compound.
//
// First, the subtraction itself is exact.  Sterbenz's lemma makes a-b exact
// whenever b/2 <= a <= 2b, and cos(angle) is within [0.5,2] of 1 for every
// angle this is called at, so 1.0-cosine introduces no rounding of its own --
// 2e6 sampled angles in [1e-16,1e-08] gave zero inexact subtractions.  What
// the versine carries is only the error already in the computed cosine.
//
// Second, that error cancels identically.  The versine enters multiplied by
// dot(axis,dipole) and added to dipole*cosine, and the axis-parallel
// component is reconstructed as c+(1-c)=1, which holds BIT-EXACTLY for
// whatever c was computed, however inaccurate c itself is.  So the versine's
// large relative error is the relative error of a small correction whose
// ABSOLUTE error is bounded by one rounding of the result.
//
// Measured against a cancellation-free long-double reference, over 20000
// random axis/vector pairs at each angle from 5e-02 down to 1e-12: this form,
// the half-angle form and the Taylor form agree to the last printed digit,
// all at 1.1e-16 to 3.2e-16 relative, and norm preservation is identical to
// the last digit.  The Taylor branch would be strictly worse than a no-op:
// it puts a C0 discontinuity at its switchover into a function the adaptive
// integrator differences, which is the failure this file's own history in
// retarded_charge_kinematics.hpp documents at length.
//
// Angles here are not small in any case: advanceCoupledSecularSpinOrbit caps
// the rotation per substep at CREM_SPIN_SUBSTEP (0.05 rad) and sizes dt to
// hit it, which is the whole point of a secular integrator.
inline Vec3 rotateDipoleByAngularVelocity(const Vec3& dipole,
                                   const Vec3& angularVelocity,
                                   double elapsedTime) {
    if(elapsedTime==0.0) return dipole;
    const double angularSpeed=angularVelocity.norm();
    if(!(angularSpeed>0.0)) return dipole;
    const Vec3 axis=angularVelocity/angularSpeed;
    const double angle=angularSpeed*elapsedTime;
    const double cosine=std::cos(angle);
    const double sine=std::sin(angle);
    return dipole*cosine+cross(axis,dipole)*sine
        +axis*(dot(axis,dipole)*(1.0-cosine));
}

// Project a preferred apsidal direction into the plane normal to L.  Keeping
// this operation in one place prevents the secular quadrature and the
// mechanically resolved checkpoint orbit from silently choosing different
// planes or different periapsides.
inline Vec3 orbitPlaneDirection(const Vec3& orbitalAngularMomentum,
                         const Vec3& preferredDirection) {
    const double orbitalNorm=orbitalAngularMomentum.norm();
    if(!(orbitalNorm>0.0)||!std::isfinite(orbitalNorm)) return {};
    const Vec3 normal=orbitalAngularMomentum/orbitalNorm;
    if(isFinite(preferredDirection)) {
        const Vec3 projected=preferredDirection
            -normal*dot(preferredDirection,normal);
        const double projectedNorm=projected.norm();
        if(projectedNorm>1.0e-14*std::max(1.0,preferredDirection.norm()))
            return projected/projectedNorm;
    }
    const Vec3 seed=std::abs(normal.x)<0.9
        ?Vec3{1.0,0.0,0.0}:Vec3{0.0,1.0,0.0};
    const Vec3 fallback=cross(seed,normal);
    const double fallbackNorm=fallback.norm();
    return fallbackNorm>0.0?fallback/fallbackNorm:Vec3{};
}

// Minimal-rotation transport of the apsidal line when spin exchange or a
// photon tilts L.  This introduces no rotation about the new normal; the
// physical in-plane precession is applied separately, from
// orbitAveragedApsidalRate, inside advanceCoupledSecularSpinOrbit.  Photon
// kicks use this transport alone.  Projection at the end removes round-off.
inline Vec3 transportOrbitPlaneDirection(const Vec3& direction,
                                   const Vec3& oldAngularMomentum,
                                   const Vec3& newAngularMomentum) {
    const double oldNorm=oldAngularMomentum.norm();
    const double newNorm=newAngularMomentum.norm();
    if(!(oldNorm>0.0)||!(newNorm>0.0))
        return orbitPlaneDirection(newAngularMomentum,direction);
    const Vec3 oldNormal=oldAngularMomentum/oldNorm;
    const Vec3 newNormal=newAngularMomentum/newNorm;
    const Vec3 radial=orbitPlaneDirection(oldAngularMomentum,direction);
    const Vec3 rotationAxisVector=cross(oldNormal,newNormal);
    const double sine=rotationAxisVector.norm();
    const double cosine=std::clamp(dot(oldNormal,newNormal),-1.0,1.0);
    Vec3 transported=radial;
    // (1.0-cosine) again, and safe for the reason spelled out above
    // rotateDipoleByAngularVelocity; here the cosine is a dot product of two
    // unit normals rather than a std::cos, which changes where its error
    // comes from but not that it cancels against radial*cosine.  The
    // projection on return renormalizes on top of that.
    if(sine>1.0e-15) {
        const Vec3 axis=rotationAxisVector/sine;
        transported=radial*cosine+cross(axis,radial)*sine
            +axis*(dot(axis,radial)*(1.0-cosine));
    }
    return orbitPlaneDirection(newAngularMomentum,transported);
}

// LARMOR PRECESSION OF THE ORBIT IN THE EXTERNAL FIELD (audit 499, default;
// CREM_NO_SECULAR_LARMOR=1 restores the spin-only response of audit 470f).
// With the centre of mass at rest the Lorentz forces of a uniform B add
// kappa (v x B) to the relative acceleration, kappa = q1 m2/(M m1) +
// q2 m1/(M m2), so by Larmor's theorem the relative orbit turns rigidly at
// omega_L = -kappa B/2 (B^2 terms dropped): e B/(2 m_e) for hydrogen, exactly
// zero for positronium.  The mechanical path has it through the Lorentz force;
// the secular path needs it twice -- (1) the orbit (L and the periapsis) turns
// about B, and (2) the orbit's extra velocity omega_L x r enters the
// -beta x E term of Thomas-BMT, which supplies the +alpha^2/6 of the bound
// electron's g factor (audit 498: -26.6 -> -17.70 ppm, measured -17.709(13)
// ppm, Tiedeman & Robinson 1977).
inline Vec3 secularLarmorAngularVelocity() {
    static const bool off=std::getenv("CREM_NO_SECULAR_LARMOR")!=nullptr;
    if(off||!(gExternalMagneticField.norm()>0.0)) return {};
    const double totalMass=firstMass+secondMass;
    const double kappa=firstCharge*secondMass/(totalMass*firstMass)
        +secondCharge*firstMass/(totalMass*secondMass);
    return gExternalMagneticField*(-0.5*kappa);
}
// Audit 801 (diagnostic only, CREM_SECULAR_NODES in the 699 measurement): when true, every node takes its velocities from
// the Kepler momentum p = mu v_rel relativistically, v_i = +-p/sqrt(m_i^2 + p^2/c^2), and its time weight times mu_eff/mu,
// mu_eff = 1/(1/(gamma_1 m_1) + 1/(gamma_2 m_2)) (dt = mu_eff r^2 dphi/L on the same geometry).  Never set by the transport.
// Audit 802: variant 2 (S) puts the nodes on the one-body Sommerfeld orbit of the same L and the Sommerfeld energy W = mu c^2 + E_S:
// u = u0 (1 + eps cos psi), psi = gamma phi, gamma^2 = 1 - K^2/(L c)^2; nodes uniform in that orbit's eccentric anomaly, momentum
// p_phi = L/r, p_r = L u0 eps gamma sin psi, velocities as in R, time weight dt/dE = mu_eff r^2 sqrt(1 - eps^2)/(L gamma (1 - eps cos E)) x n_K.
inline thread_local int gSecularNodeVariant=0;   // 0 Kepler, 1 relativistic velocities (801), 2 Sommerfeld orbit (802)
inline OrbitAveragedBmtAngularVelocities orbitAveragedBmtAngularVelocities(
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole,
        double reducedMass,double accumulatedZeroPointPhase=0.0,
        Vec3 periapsisDirection={},int phaseNodeOverride=0) {
    OrbitAveragedBmtAngularVelocities result;
    if(!(semiMajorAxis>0.0)||!(reducedMass>0.0)
       ||!std::isfinite(semiMajorAxis)||!std::isfinite(reducedMass)
       ||!isFinite(orbitalAngularMomentum)||!isFinite(firstDipole)
       ||!isFinite(secondDipole)||!isFinite(periapsisDirection)) return result;
    const double orbitalNorm=orbitalAngularMomentum.norm();
    if(!(orbitalNorm>0.0)) return result;
    // The secular state carries a and the full orbital L, hence it also
    // carries the eccentricity; treating |L| as orientation-only silently
    // replaced every osculating ellipse by a circle.  For the relative
    // Coulomb problem
    //
    //     L^2 = mu K a (1-e^2),       K = k |q1 q2|.
    //
    // A value above the circular limit is not an ellipse with this energy.
    // The wider collapse estimator already defines that over-circular seam as
    // e=0: spin exchange can change L while this conservative sub-operator
    // holds a fixed, and adding a new spin-energy equation here would be a
    // different physical model.  Preserve that explicit projection only for
    // L>=L_circular; throughout the physical elliptic domain |L| now determines
    // the actual eccentricity instead of being discarded.
    const double circularAngularMomentumSquared=
        reducedMass*pairCoulombStrength*semiMajorAxis;
    if(!(circularAngularMomentumSquared>0.0)
       ||!std::isfinite(circularAngularMomentumSquared)) return result;
    const double oneMinusEccentricitySquared=
        orbitalNorm*orbitalNorm/circularAngularMomentumSquared;
    if(!(oneMinusEccentricitySquared>0.0)
       ||!std::isfinite(oneMinusEccentricitySquared)) return result;
    const double boundedOneMinusEccentricitySquared=
        std::min(1.0,oneMinusEccentricitySquared);
    const double eccentricity=std::sqrt(std::max(
        0.0,1.0-boundedOneMinusEccentricitySquared));
    const double eccentricityComplement=
        std::sqrt(boundedOneMinusEccentricitySquared);
    const Vec3 normal=orbitalAngularMomentum/orbitalNorm;
    const Vec3 radialHat=orbitPlaneDirection(
        orbitalAngularMomentum,periapsisDirection);
    const double radialNorm=radialHat.norm();
    if(!(radialNorm>0.0)) return result;
    const Vec3 tangentialHat=cross(normal,radialHat);
    const double meanMotion=std::sqrt(pairCoulombStrength
        /(reducedMass*semiMajorAxis*semiMajorAxis*semiMajorAxis));
    if(!std::isfinite(meanMotion)||!(meanMotion>0.0)) return result;

    const double totalMassHere=firstMass+secondMass;
    if(!(totalMassHere>0.0)) return result;
    // Uniform eccentric-anomaly nodes form a periodic trapezoidal quadrature.
    // The factor dM/dE=1-e*cos(E) below converts it to a uniform-in-time
    // average.  Sampling E instead of mean anomaly also resolves periapsis:
    // at e^2=0.945 the old 64 midpoint samples in M skipped the narrow peak,
    // whereas this grid contains E=0 exactly.  The analyticity strip narrows
    // as e approaches one, so refine only eccentric orbits.  Nested powers of
    // two avoid the aliasing seen with unrelated node counts, and a circle
    // keeps the historical 64 evaluations.
    //
    // The schedule's CONSTANT is set by the M1 average below, not by the rate
    // average this function is named for, because the two integrands are not
    // equally peaked.  omega itself rises as (1-e cos E)^-3 towards periapsis,
    // but |mu''|^2 carries omega' as well and rises as (1-e cos E)^-8: at
    // e^2=0.945 that is 2.7e12 between apoapsis and periapsis against 4.6e4
    // for the rate.  Measured refinement ladder for the M1 average at that
    // eccentricity (validation's m1-secular-orbit-average prints it):
    //
    //     64      128     256     512     1024    2048   nodes
    //     -70.8%  -29.5%  -8.6%   -2.2%   -0.57%  -0.14% against the limit
    //     0.71    1.97    3.28    3.80    3.95           convergence order
    //
    // so the old 32/sqrt(1-e) constant, which selects 256 here, sat in the
    // pre-asymptotic regime where the order ratio has not yet reached 4 and
    // the value is still climbing by tens of percent per refinement.  Doubling
    // the constant to 64 selects 512 and lands inside the asymptotic regime;
    // the cap is raised to 2048 for the near-parabolic tail.  Circular orbits
    // are unaffected (target 64, unchanged), so the extra cost falls only on
    // the eccentric orbits that need it.
    const double targetPhaseNodes=
        64.0/std::sqrt(std::max(1.0-eccentricity,1.0e-12));
    int phaseNodes=64;
    while(phaseNodes<2048&&phaseNodes<targetPhaseNodes) phaseNodes*=2;
    // Validation refines this deliberately to measure the quadrature's own
    // convergence -- see the m1-secular-orbit-average check.
    if(phaseNodeOverride>=8) phaseNodes=phaseNodeOverride;
    result.phaseNodes=phaseNodes;
    Vec3 firstOmegaSum,secondOmegaSum;
    Vec3 firstExternalOmegaSum,secondExternalOmegaSum;
    const Vec3 larmor=secularLarmorAngularVelocity();
    double orbitalFrequencySum=0.0;
    // Instantaneous rates kept per node, not just their running sum: the M1
    // power below needs omega(E) itself and its derivative, neither of which
    // survives averaging.
    std::vector<Vec3> firstOmegaNodes(static_cast<std::size_t>(phaseNodes));
    std::vector<Vec3> secondOmegaNodes(static_cast<std::size_t>(phaseNodes));
    std::vector<double> timeWeightNodes(
        static_cast<std::size_t>(phaseNodes));
    for(int node=0;node<phaseNodes;++node) {
        const double eccentricAnomaly=2.0*pi*node
            /static_cast<double>(phaseNodes);
        const double cosine=std::cos(eccentricAnomaly);
        const double sine=std::sin(eccentricAnomaly);
        double timeWeight=1.0-eccentricity*cosine;
        if(!(timeWeight>0.0)||!std::isfinite(timeWeight)) return result;
        const Vec3 relativePosition=
            radialHat*(semiMajorAxis*(cosine-eccentricity))
            +tangentialHat*(semiMajorAxis*eccentricityComplement*sine);
        const Vec3 relativeVelocity=
            (radialHat*(-semiMajorAxis*meanMotion*sine)
             +tangentialHat*(semiMajorAxis*meanMotion
                 *eccentricityComplement*cosine))/timeWeight;
        State sample{};
        sample.firstPosition=
            relativePosition*(secondMass/totalMassHere);
        sample.secondPosition=
            relativePosition*(-firstMass/totalMassHere);
        sample.firstVelocity=
            relativeVelocity*(secondMass/totalMassHere);
        sample.secondVelocity=
            relativeVelocity*(-firstMass/totalMassHere);
        if(gSecularNodeVariant==1) {   // audit 801 diagnostic
            const Vec3 momentum=relativeVelocity*(firstMass*secondMass/totalMassHere);
            const double p2=momentum.squaredNorm()/(c*c);
            const double e1=std::sqrt(firstMass*firstMass+p2), e2=std::sqrt(secondMass*secondMass+p2);
            sample.firstVelocity=momentum*(1.0/e1);
            sample.secondVelocity=momentum*(-1.0/e2);
            timeWeight*=(1.0/(1.0/e1+1.0/e2))/(firstMass*secondMass/totalMassHere);
        }
        if(gSecularNodeVariant==2) {   // audit 802 diagnostic: Sommerfeld orbit
            const double mu=firstMass*secondMass/totalMassHere, K=pairCoulombStrength, cc=c*c;
            const double alpha=K/(hbar*c), Lh=orbitalNorm/hbar;
            const double nEff=std::sqrt(mu*K*semiMajorAxis)/hbar;
            const double den=nEff-Lh+std::sqrt(Lh*Lh-alpha*alpha);
            const double W=mu*cc/std::sqrt(1.0+alpha*alpha/(den*den));
            const double A=orbitalNorm*orbitalNorm*cc-K*K;   // gamma^2 L^2 c^2
            const double gam=std::sqrt(A/(orbitalNorm*orbitalNorm*cc));
            const double disc=std::max(0.0,W*W*K*K-A*(mu*mu*cc*cc-W*W));
            const double u0=W*K/A, eps=std::sqrt(disc)/(W*K);
            const double comp=std::sqrt(std::max(0.0,1.0-eps*eps));
            const double r=(1.0-eps*cosine)/(u0*comp*comp);
            const double beta=eps/(1.0+comp);
            const double psi=eccentricAnomaly+2.0*std::atan2(beta*sine,1.0-beta*cosine);
            const double phi=psi/gam;
            const Vec3 radialDir=radialHat*std::cos(phi)+tangentialHat*std::sin(phi);
            const Vec3 tangentialDir=tangentialHat*std::cos(phi)-radialHat*std::sin(phi);
            const Vec3 momentum=radialDir*(orbitalNorm*u0*eps*gam*std::sin(psi))+tangentialDir*(orbitalNorm/r);
            const double p2=momentum.squaredNorm()/cc;
            const double e1=std::sqrt(firstMass*firstMass+p2), e2=std::sqrt(secondMass*secondMass+p2);
            const Vec3 relPos=radialDir*r;
            sample.firstPosition=relPos*(secondMass/totalMassHere);
            sample.secondPosition=relPos*(-firstMass/totalMassHere);
            sample.firstVelocity=momentum*(1.0/e1);
            sample.secondVelocity=momentum*(-1.0/e2);
            const double muEff=1.0/(1.0/e1+1.0/e2);
            timeWeight=muEff*r*r*comp/(orbitalNorm*gam*(1.0-eps*cosine))*meanMotion;
        }
        if(!(sample.firstVelocity.norm()<c)
           ||!(sample.secondVelocity.norm()<c)) return result;
        // firstDipole/secondDipole (the arguments, and what
        // SecularSpinOrbitState/rotateDipoleByAngularVelocity actually
        // transport) are the PROPER moments: a fixed-magnitude vector
        // precessing under pure rotation is only self-consistent with BMT
        // physics if it is the rest-frame moment BMT actually describes.
        // Copying that value into the lab slot directly (as this used to)
        // skipped the boost the node's own nonzero firstVelocity/
        // secondVelocity calls for -- synchronizeCovariantDipoles derives
        // the lab dipole AND the induced electric dipole
        // (dipole~(v x mu)/c^2) that localRelativisticFields below needs to
        // see the same tensor allExternalForces/retardedExternalForces
        // would reconstruct from this same proper moment and velocity.
        sample.firstProperDipole=firstDipole;
        sample.secondProperDipole=secondDipole;
        sample.zeroPointPhase=accumulatedZeroPointPhase;
        synchronizeCovariantDipoles(sample);
        const StateHistory sampleHistory{State{sample}};
        const LocalElectromagneticFields fields=
            localRelativisticFields(sample,sampleHistory);
        ElectromagneticField externalAtFirst{gExternalElectricField,gExternalMagneticField};   // E: audit 1409
        ElectromagneticField externalAtSecond{gExternalElectricField,gExternalMagneticField};
        if(gZeroPointField.active()) {
            Vec3 firstElectric,firstMagnetic,secondElectric,secondMagnetic;
            const double orbitalFrequency=osculatingOrbitalFrequency(sample);
            const double orbitalFrequencyDerivative=
                osculatingOrbitalFrequencyDerivative(sample);
            gZeroPointField.sample(sample.firstPosition,orbitalFrequency,
                orbitalFrequencyDerivative,
                accumulatedZeroPointPhase,firstElectric,firstMagnetic);
            gZeroPointField.sample(sample.secondPosition,orbitalFrequency,
                orbitalFrequencyDerivative,
                accumulatedZeroPointPhase,secondElectric,secondMagnetic);
            externalAtFirst.electric+=firstElectric;
            externalAtFirst.magnetic+=firstMagnetic;
            externalAtSecond.electric+=secondElectric;
            externalAtSecond.magnetic+=secondMagnetic;
        }
        // The band frequency this node's ZPF was actually sampled at, both
        // here and inside localRelativisticFields (which reads it off the
        // same sample), time-weighted into the orbit average the phase
        // advance needs.
        orbitalFrequencySum+=
            osculatingOrbitalFrequency(sample)*timeWeight;
        // CREM_DEBUG_FIELDSYM: para is mirror-symmetric in position, velocity
        // and moment, so the two local fields should have equal magnitude and
        // the two precession rates with them.  Printed at one node so the
        // symmetry can be checked rather than argued.
        if(std::getenv("CREM_DEBUG_FIELDSYM")&&node==0) {
            static int fieldSymSamples=0;
            if(fieldSymSamples++<3)
                std::cerr<<"FIELDSYM |B1|="<<fields.atFirst.magnetic.norm()
                    <<" |B2|="<<fields.atSecond.magnetic.norm()
                    <<" ratio="<<fields.atFirst.magnetic.norm()
                        /std::max(fields.atSecond.magnetic.norm(),1.0e-300)
                    <<" |E1|="<<fields.atFirst.electric.norm()
                    <<" |E2|="<<fields.atSecond.electric.norm()
                    <<" |p1|="<<sample.firstElectricDipole.norm()
                    <<" |p2|="<<sample.secondElectricDipole.norm()
                    <<" p1.p2/|p||p|="<<dot(sample.firstElectricDipole,
                        sample.secondElectricDipole)
                        /std::max(sample.firstElectricDipole.norm()
                                 *sample.secondElectricDipole.norm(),1.0e-300)
                    <<'\n';
        }
        const Vec3 firstOmega=thomasBmtEffectiveField(
            sample.firstVelocity,fields.atFirst,firstGFactor)
                *(-firstCharge/firstMass);
        const Vec3 secondOmega=thomasBmtEffectiveField(
            sample.secondVelocity,fields.atSecond,secondGFactor)
                *(-secondCharge/secondMass);
        firstOmegaNodes[static_cast<std::size_t>(node)]=firstOmega;
        secondOmegaNodes[static_cast<std::size_t>(node)]=secondOmega;
        timeWeightNodes[static_cast<std::size_t>(node)]=timeWeight;
        firstOmegaSum+=firstOmega*timeWeight;
        secondOmegaSum+=secondOmega*timeWeight;
        firstExternalOmegaSum+=thomasBmtEffectiveField(
            sample.firstVelocity,externalAtFirst,firstGFactor)
                *(-firstCharge/firstMass*timeWeight);
        secondExternalOmegaSum+=thomasBmtEffectiveField(
            sample.secondVelocity,externalAtSecond,secondGFactor)
                *(-secondCharge/secondMass*timeWeight);
        static const bool noLarmorShiftDebug=std::getenv("CREM_DEBUG_NO_LARMOR_SHIFT")!=nullptr;   // 658 diag
        if(larmor.norm()>0.0&&!noLarmorShiftDebug) {
            // Audit 499: the orbit's Larmor velocity in the Thomas-BMT field
            // (partner's fields kept at the unshifted velocities; the
            // partner's own Larmor shift changes them by m_e/M of this).
            const Vec3 relativeShift=cross(larmor,relativePosition);
            const Vec3 firstShift=relativeShift*(secondMass/totalMassHere);
            const Vec3 secondShift=relativeShift*(-firstMass/totalMassHere);
            const Vec3 firstLarmorOmega=(thomasBmtEffectiveField(
                    sample.firstVelocity+firstShift,fields.atFirst,firstGFactor)
                -thomasBmtEffectiveField(
                    sample.firstVelocity,fields.atFirst,firstGFactor))
                *(-firstCharge/firstMass);
            const Vec3 secondLarmorOmega=(thomasBmtEffectiveField(
                    sample.secondVelocity+secondShift,fields.atSecond,secondGFactor)
                -thomasBmtEffectiveField(
                    sample.secondVelocity,fields.atSecond,secondGFactor))
                *(-secondCharge/secondMass);
            firstOmegaNodes[static_cast<std::size_t>(node)]+=firstLarmorOmega;
            secondOmegaNodes[static_cast<std::size_t>(node)]+=secondLarmorOmega;
            firstOmegaSum+=firstLarmorOmega*timeWeight;
            secondOmegaSum+=secondLarmorOmega*timeWeight;
            firstExternalOmegaSum+=firstLarmorOmega*timeWeight;
            secondExternalOmegaSum+=secondLarmorOmega*timeWeight;
        }
    }
    // --- Orbit-averaged coherent M1 second derivative, < |mu''|^2 > ---
    //
    // For a moment of fixed magnitude carried by a precession omega(t),
    // mu' = omega x mu exactly, hence
    //
    //     mu'' = omega' x mu + omega x (omega x mu).
    //
    // Both terms matter, and the FIRST is normally the larger one.  omega
    // varies over the orbit on the orbital timescale, so |omega'| ~ n |omega|
    // with n the mean motion, making the two terms' ratio |omega'x mu| /
    // |omega x (omega x mu)| ~ n/|omega|.  For a spin-orbit precession -- a
    // fine-structure-scale rate -- n/|omega| is large, so dropping omega' does
    // not lose a correction, it loses the leading term.
    //
    // The average that the M1 Larmor power needs is < |mu''|^2 >, taken over
    // the orbit, and NOT |mu''|^2 rebuilt from the orbit-averaged rates above.
    // The two differ for the usual Jensen reason and the gap is not small
    // here: the power is quartic in omega, while omega itself swings by
    // (1+e)^3/(1-e)^3 between apoapsis and periapsis for an r^-3 field, so an
    // average taken before squaring discards precisely the periapsis spike
    // that dominates the emission.  Both particles are summed at each phase
    // node BEFORE squaring, so the coherence between mu1'' and mu2'' -- and
    // its correlation with orbital phase -- is kept; summing two separately
    // averaged powers would discard exactly that cross term.
    //
    // omega' is taken on the same periodic node ring, by central difference in
    // eccentric anomaly and the chain rule dE/dt = n/(1-e cos E): the nodes
    // are uniform in E and the ring is closed, so the difference is spectrally
    // clean and needs no extra field evaluations.
    const double nodeCount=static_cast<double>(phaseNodes);
    const double eccentricAnomalyStep=2.0*pi/nodeCount;
    double secondDerivativeSquaredSum=0.0;
    for(int node=0;node<phaseNodes;++node) {
        const std::size_t here=static_cast<std::size_t>(node);
        const std::size_t next=static_cast<std::size_t>(
            (node+1)%phaseNodes);
        const std::size_t previous=static_cast<std::size_t>(
            (node+phaseNodes-1)%phaseNodes);
        const double timeWeight=timeWeightNodes[here];
        if(!(timeWeight>0.0)) return result;
        const double eccentricAnomalyRate=meanMotion/timeWeight;
        const Vec3 firstOmegaRate=
            (firstOmegaNodes[next]-firstOmegaNodes[previous])
                *(eccentricAnomalyRate/(2.0*eccentricAnomalyStep));
        const Vec3 secondOmegaRate=
            (secondOmegaNodes[next]-secondOmegaNodes[previous])
                *(eccentricAnomalyRate/(2.0*eccentricAnomalyStep));
        const Vec3 totalSecondDerivative=
            cross(firstOmegaRate,firstDipole)
            +cross(firstOmegaNodes[here],
                cross(firstOmegaNodes[here],firstDipole))
            +cross(secondOmegaRate,secondDipole)
            +cross(secondOmegaNodes[here],
                cross(secondOmegaNodes[here],secondDipole));
        if(!isFinite(totalSecondDerivative)) return result;
        secondDerivativeSquaredSum+=
            totalSecondDerivative.squaredNorm()*timeWeight;
    }
    result.coherentSecondDerivativeSquared=
        secondDerivativeSquaredSum/nodeCount;

    result.averagedOrbitalFrequency=
        orbitalFrequencySum/static_cast<double>(phaseNodes);
    result.first=firstOmegaSum*(1.0/static_cast<double>(phaseNodes));
    result.second=secondOmegaSum*(1.0/static_cast<double>(phaseNodes));
    result.firstExternal=
        firstExternalOmegaSum*(1.0/static_cast<double>(phaseNodes));
    result.secondExternal=
        secondExternalOmegaSum*(1.0/static_cast<double>(phaseNodes));
    result.valid=isFinite(result.first)&&isFinite(result.second)
        &&isFinite(result.firstExternal)&&isFinite(result.secondExternal)
        &&std::isfinite(result.coherentSecondDerivativeSquared)
        &&result.coherentSecondDerivativeSquared>=0.0
        &&std::isfinite(result.averagedOrbitalFrequency)
        &&result.averagedOrbitalFrequency>0.0;
    return result;
}

// Orbit-averaged rotation of the apsidal line about L.
//
// The skipped orbits used to carry the apsidal line only by parallel
// transport with the plane (transportOrbitPlaneDirection), i.e. with no
// in-plane rotation at all.  The resolved engine turns it, and audit
// section 76 measured by how much, per orbit at e=0.3 (degrees):
//
//     a/a_pair   Darwin/1PN   magnetic para 40   magnetic ortho 40
//     1          +0.0106      -0.0017            +0.0144
//     0.1        +0.1049      -0.1638            +0.5772
//
// so for ortho the magnetic part already exceeds the relativistic one at
// the Bohr radius, with the opposite sign for para.
//
// The rate is the secular Gauss equation for the Laplace-Runge-Lenz vector
//
//     e = v x h / K - r/|r|,     de/dt = (f x h + v x (r x f)) / K,
//
// with K = k/mu, h = r x v and f the perturbing relative acceleration
// F1/m1 - F2/m2, averaged in time over the same Kepler ellipse and the same
// eccentric-anomaly nodes as orbitAveragedBmtAngularVelocities.  The
// in-plane component of <de/dt> perpendicular to e, divided by |e|, is the
// angular velocity of the apsidal line about the orbit normal.  Its other
// components change |e| and tilt the plane; those are NOT applied here,
// because the secular state already fixes e through |L| and the plane
// through J = L + S.
//
// f is split in two so either part can be read alone:
//
//   relativistic  darwinForces plus the 1PN kinetic correction of
//                 d(gamma m v)/dt = F, i.e. -F v^2/(2c^2) - v (v.F)/c^2 per
//                 particle with F the Coulomb force.  The Darwin interaction
//                 alone gives 3/4 of the engine's precession; with the
//                 kinetic term the average is pi k^2/(c^2 L^2) per orbit, the
//                 value the retarded engine was measured to follow (0.0106
//                 against 0.01053 degrees at a_pair, 0.1049 against 0.1053
//                 at 0.1 a_pair, e=0.3).
//
//   magnetic      retardedExternalForces with the moments minus the same
//                 call without them, i.e. the production force assembly
//                 itself.  NOT the instantaneous pairDipoleForce +
//                 chargeDipoleForces pair: its dipole-dipole sector agrees,
//                 but its spin-orbit sector is 4/3 of the retarded one, so it
//                 overstates the ortho rate by 30% (0.0186 against the
//                 measured 0.0144 degrees per orbit at a_pair).  A one-state
//                 history, as in orbitAveragedBmtAngularVelocities, instead of
//                 causalInitialHistory: 8x cheaper, and it moves the average
//                 by 6e-5 at a_pair, 6e-4 at 0.1 a_pair, 0.5-1% at 0.01 a_pair
//                 for e=0.3 (9% at 0.01 a_pair, e=0.9, where the precession
//                 exceeds a revolution per orbit and first-order averaging
//                 has no meaning left anyway).
//
// Radiation reaction does not enter.  A configured external field or the
// ZPF cancels from the magnetic difference except through the moments' own
// coupling to it.
//
// For a circle the apsidal line is undefined and the quotient by |e| is
// numerically unsafe, so below e=1e-4 both rates are reported as zero.
struct OrbitAveragedApsidalRate {
    double relativistic=0.0;   // rad/s about L/|L|
    double magnetic=0.0;       // rad/s about L/|L|
    int phaseNodes=0;
    bool valid=false;
    double total() const { return relativistic+magnetic; }
};

inline OrbitAveragedApsidalRate orbitAveragedApsidalRate(
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole,
        double reducedMass,Vec3 periapsisDirection={}) {
    OrbitAveragedApsidalRate result;
    if(!(semiMajorAxis>0.0)||!(reducedMass>0.0)
       ||!std::isfinite(semiMajorAxis)||!std::isfinite(reducedMass)
       ||!isFinite(orbitalAngularMomentum)||!isFinite(firstDipole)
       ||!isFinite(secondDipole)||!isFinite(periapsisDirection)) return result;
    const double orbitalNorm=orbitalAngularMomentum.norm();
    if(!(orbitalNorm>0.0)) return result;
    const double circularAngularMomentumSquared=
        reducedMass*pairCoulombStrength*semiMajorAxis;
    if(!(circularAngularMomentumSquared>0.0)
       ||!std::isfinite(circularAngularMomentumSquared)) return result;
    const double oneMinusEccentricitySquared=std::min(1.0,
        orbitalNorm*orbitalNorm/circularAngularMomentumSquared);
    if(!(oneMinusEccentricitySquared>0.0)) return result;
    const double eccentricity=
        std::sqrt(std::max(0.0,1.0-oneMinusEccentricitySquared));
    if(eccentricity<1.0e-4) {
        result.valid=true;
        return result;
    }
    const double eccentricityComplement=std::sqrt(oneMinusEccentricitySquared);
    const Vec3 normal=orbitalAngularMomentum/orbitalNorm;
    const Vec3 radialHat=orbitPlaneDirection(
        orbitalAngularMomentum,periapsisDirection);
    if(!(radialHat.norm()>0.0)) return result;
    const Vec3 tangentialHat=cross(normal,radialHat);
    const double meanMotion=std::sqrt(pairCoulombStrength
        /(reducedMass*semiMajorAxis*semiMajorAxis*semiMajorAxis));
    if(!std::isfinite(meanMotion)||!(meanMotion>0.0)) return result;
    const double attraction=pairCoulombStrength/reducedMass;
    const double totalMassHere=firstMass+secondMass;
    // Half the node schedule of the BMT average: the perturbing forces here
    // are smooth r^-2..r^-4 profiles.  Measured for ortho moments at 40
    // degrees, a_pair and 0.1 a_pair, e from 0.001 to 0.3: 16, 32, 64 and
    // 128 nodes agree to 1e-6 relative, and the rate tends to a finite limit
    // as e falls (1.2397e-2 degrees per orbit at a_pair), so the quotient by
    // |e| is well conditioned down to the 1e-4 cut above.
    const double targetPhaseNodes=
        32.0/std::sqrt(std::max(1.0-eccentricity,1.0e-12));
    int phaseNodes=32;
    while(phaseNodes<2048&&phaseNodes<targetPhaseNodes) phaseNodes*=2;
    result.phaseNodes=phaseNodes;
    double relativisticSum=0.0,magneticSum=0.0;
    for(int node=0;node<phaseNodes;++node) {
        const double eccentricAnomaly=2.0*pi*node
            /static_cast<double>(phaseNodes);
        const double cosine=std::cos(eccentricAnomaly);
        const double sine=std::sin(eccentricAnomaly);
        const double timeWeight=1.0-eccentricity*cosine;
        if(!(timeWeight>0.0)) return result;
        const Vec3 relativePosition=
            radialHat*(semiMajorAxis*(cosine-eccentricity))
            +tangentialHat*(semiMajorAxis*eccentricityComplement*sine);
        const Vec3 relativeVelocity=
            (radialHat*(-semiMajorAxis*meanMotion*sine)
             +tangentialHat*(semiMajorAxis*meanMotion
                 *eccentricityComplement*cosine))/timeWeight;
        State sample{};
        sample.firstPosition=relativePosition*(secondMass/totalMassHere);
        sample.secondPosition=relativePosition*(-firstMass/totalMassHere);
        sample.firstVelocity=relativeVelocity*(secondMass/totalMassHere);
        sample.secondVelocity=relativeVelocity*(-firstMass/totalMassHere);
        if(!(sample.firstVelocity.norm()<c)
           ||!(sample.secondVelocity.norm()<c)) return result;
        sample.firstProperDipole=firstDipole;
        sample.secondProperDipole=secondDipole;
        synchronizeCovariantDipoles(sample);
        const Vec3 specificAngularMomentum=
            cross(relativePosition,relativeVelocity);
        const auto apsidalProjection=[&](const Vec3& force1,
                                         const Vec3& force2) {
            const Vec3 perturbation=force1/firstMass-force2/secondMass;
            const Vec3 eccentricityRate=
                (cross(perturbation,specificAngularMomentum)
                 +cross(relativeVelocity,
                     cross(relativePosition,perturbation)))/attraction;
            return dot(eccentricityRate,tangentialHat)*timeWeight;
        };
        const MutualForces darwin=darwinForces(sample);
        const MutualForces coulombHere=coulombForces(sample);
        const auto kinetic=[](const Vec3& force,const Vec3& velocity) {
            return force*(-velocity.squaredNorm()/(2.0*c*c))
                -velocity*(dot(velocity,force)/(c*c));
        };
        relativisticSum+=apsidalProjection(
            darwin.first+kinetic(coulombHere.first,sample.firstVelocity),
            darwin.second+kinetic(coulombHere.second,sample.secondVelocity));
        if(gDipoleForceEnabled&&(firstDipole.squaredNorm()>0.0
                                 ||secondDipole.squaredNorm()>0.0)) {
            // Built from the kinematics alone: synchronizeCovariantDipoles
            // restores a zero proper moment from the lab one, so zeroing
            // only the proper slots of a copy would leave the moments in.
            State bare{};
            bare.firstPosition=sample.firstPosition;
            bare.secondPosition=sample.secondPosition;
            bare.firstVelocity=sample.firstVelocity;
            bare.secondVelocity=sample.secondVelocity;
            synchronizeCovariantDipoles(bare);
            const StateHistory sampleHistory{State{sample}};
            const StateHistory bareHistory{State{bare}};
            const MutualForces withMoments=
                retardedExternalForces(sample,sampleHistory);
            const MutualForces withoutMoments=
                retardedExternalForces(bare,bareHistory);
            magneticSum+=apsidalProjection(
                withMoments.first-withoutMoments.first,
                withMoments.second-withoutMoments.second);
        }
    }
    const double nodeCount=static_cast<double>(phaseNodes);
    result.relativistic=relativisticSum/(nodeCount*eccentricity);
    result.magnetic=magneticSum/(nodeCount*eccentricity);
    result.valid=std::isfinite(result.relativistic)
        &&std::isfinite(result.magnetic);
    return result;
}

// SINGLET SPIN TRANSPORT (audit 355; default for p-Ps with quantized spins,
// CREM_NO_SINGLET_TRANSPORT=1 disables).  Every spin-spin coupling (contact
// and tensor) is symmetric under 1 <-> 2, and the singlet is the only
// antisymmetric two-spin state, so in QM it stays a singlet at every l.
// Classically it does not: e- and e+ have opposite gyromagnetic ratios, so in
// the partner's (tensor) field the two parallel moments precess in opposite
// senses and w = (|mu1 + mu2|/2 mu)^2 oscillates (audit 354).  Under this rule
// both moments of a singlet turn with the common mean rate
// (omega1 + omega2)/2: the orbital part, identical for both, is untouched, the
// opposite partner parts cancel.  L follows as J - S, so J is conserved.
// Set per trajectory by estimateCremCollapse; thread_local because the
// statistical runs share a process.
inline thread_local bool gSingletSpinTransport=false;

inline void applySingletSpinTransport(OrbitAveragedBmtAngularVelocities& rates) {
    if(!gSingletSpinTransport||!rates.valid) return;
    const Vec3 mean=(rates.first+rates.second)*0.5;
    rates.first=mean;
    rates.second=mean;
}

// S-STATE ISOTROPY (audit 357; default, CREM_NO_S_STATE_ISOTROPY=1 disables).
// Below |L| = hbar (l = 0 on the Langer lattice) the state has no preferred
// orbital plane, so the anisotropic (tensor) part of the partner's dipole
// field averages to zero over orientations; classically it does not, and in
// o-Ps it turned S against L and walked |L| from 0.500 to 0.632 hbar in 5 ns
// at n = 1 (audit 356), where QM has only l = 0.  The partner part of each
// rate is linear in the partner's moment, omega_i = omega_i^orb + A_i m_j;
// it is replaced by its isotropic part (tr A_i / 3) m_j.  omega_i^orb comes
// from a call with both moments ~0, tr A_i from three calls with both moments
// along x, y, z.
// gSStateIsotropyEnabled lets the validation suite run the raw classical
// transport (mutual-angle-libration) next to the rule (s-state-isotropy).
inline bool gSStateIsotropyEnabled=true;
// gExactSStateSpinFlow: the s-state spin flow of audit 385, OPT-IN
// (CREM_SPIN_S_STATE_EXACT=1).  Not the default: one step of up to pi of the
// common turn splits the remainder badly (2.9e-4 against the substepped
// path, which converges to 4e-9; pre-registered 1e-6), and with an external
// field the result does not converge in the bound at all.  The validation
// suite sets it to print that comparison.
inline bool gExactSStateSpinFlow=std::getenv("CREM_SPIN_S_STATE_EXACT")!=nullptr;
inline bool sStateIsotropyActive(const Vec3& orbitalAngularMomentum) {
    static const bool on=std::getenv("CREM_NO_S_STATE_ISOTROPY")==nullptr;
    // CREM_S_STATE_THRESHOLD (audit 389, test): the rule's threshold in hbar
    // (default 1).  On the Langer grid (hbar/2, 3hbar/2, ...) any value in
    // (1/2, 3/2) selects the same states.
    static const double threshold=std::getenv("CREM_S_STATE_THRESHOLD")
        ?std::atof(std::getenv("CREM_S_STATE_THRESHOLD")):1.0;
    return on&&gSStateIsotropyEnabled
        &&orbitalAngularMomentum.norm()<hbar*threshold*(1.0-1.0e-9);
}

// Time-averaged CONTACT DENSITY of a Kepler orbit, <n> = <3 eps^2 /
// (4 pi (r^2 + eps^2)^(5/2))> with eps = magneticDipoleRadius() -- the
// classical counterpart of |psi(0)|^2 (audits 324, 342), on the same Plummer
// kernel the moment field's contact term uses.  Isotropic, so only a and e
// enter.  Nodes clustered at periapsis as in orbitAveragedDipoleEnergy.
inline double orbitAveragedContactDensity(double semiMajorAxis,
                                          double eccentricity) {
    if(!(semiMajorAxis>0.0)||!(eccentricity>=0.0)||!(eccentricity<1.0))
        return 0.0;
    const double softening=magneticDipoleRadius();
    const int nodes=static_cast<int>(std::clamp(
        512.0/std::sqrt(std::max(1.0-eccentricity,1.0e-12)),512.0,20001.0));
    double density=0.0,weight=0.0;
    for(int node=0;node<nodes;++node) {
        const double u=(node+0.5)/nodes;
        const double anomaly=pi*u*u*u*u;
        const double step=4.0*pi*u*u*u/nodes;
        const double timeWeight=1.0-eccentricity*std::cos(anomaly);
        const double r=semiMajorAxis*timeWeight;
        const double rhoSquared=r*r+softening*softening;
        density+=timeWeight*step*3.0*softening*softening
            /(4.0*pi*std::pow(rhoSquared,2.5));
        weight+=timeWeight*step;
    }
    return weight>0.0?density/weight:0.0;
}

// QR CONTACT IN THE SPIN SECTOR (audit 378, default; CREM_ORBIT_CONTACT_SPIN=1
// restores the orbit-averaged Plummer contact).  Annihilation (audit 361) and
// the hyperfine level (360) take the Fermi contact from the Quigga-Rosner
// density n_QR = hbar/(2 pi a_B^3 n^3 L) for |L| < hbar and none for l >= 1;
// the spin transport and the spin-energy bookkeeping used the moment field's
// Plummer magnetization term averaged over the orbit, 6.4-7.4e-4 n_QR at
// l = 0 and nonzero at l >= 1 (audit 377).  One density now: below hbar the
// isotropic partner part of the precession is the Fermi term with n_QR,
//     omega_i = -gamma_i (2/3) mu0 n_QR m_j,
// and at |L| >= hbar the orbit-averaged Fermi-Plummer part is removed.
// Gated with the s-state isotropy rule (the validation's raw-transport pass
// turns both off).
inline bool qrContactSpinRule() {
    static const bool on=std::getenv("CREM_ORBIT_CONTACT_SPIN")==nullptr;
    return on&&gSStateIsotropyEnabled;
}
inline double quiggaRosnerContactDensity(double semiMajorAxis,
                                         double orbitalAngularMomentum) {
    if(!(semiMajorAxis>0.0)||!(orbitalAngularMomentum>0.0)
       ||orbitalAngularMomentum>=hbar*(1.0-1.0e-9)) return 0.0;
    const double bohr=pairBohrRadius(activePair);
    const double level=std::sqrt(semiMajorAxis/bohr);
    return hbar/(2.0*pi*bohr*bohr*bohr*level*level*level
                 *orbitalAngularMomentum);
}
// BORN'S CORRESPONDENCE RULE FOR <r^-3> (audit 519, the author's P2).
// Classically <r^-2> = sqrt(mu k)/(a^(3/2) L) on the Kepler orbit and
// <r^-3> = -(mu k/L) d<r^-2>/dL; Born (1924) replaces the derivative in the
// action by the central difference over one quantum about L:
//   <r^-3>_Born = (mu k/(L hbar)) [<r^-2>(L - hbar/2) - <r^-2>(L + hbar/2)]
//              = (mu k)^(3/2)/(a^(3/2) L (L^2 - hbar^2/4)),
// at Langer's L = (l + 1/2) hbar exactly QM's 1/(a_B^3 n^3 l(l + 1/2)(l + 1))
// (the derivative there gives l(l + 1)/(l + 1/2)^2 of it: 8/9 at l = 1).
// No finite value at l = 0 (L - hbar/2 = 0, the radial orbit), as in QM.
inline double classicalInverseSquareRadius(double semiMajorAxis,
                                           double orbitalAngularMomentum) {
    const double mu=firstMass*secondMass/(firstMass+secondMass);
    return std::sqrt(mu*pairCoulombStrength)
        /(semiMajorAxis*std::sqrt(semiMajorAxis)*orbitalAngularMomentum);
}
inline double bornInverseCubeRadius(double semiMajorAxis,
                                    double orbitalAngularMomentum) {
    if(!(semiMajorAxis>0.0)||!(orbitalAngularMomentum>0.5*hbar)) return 0.0;
    const double mu=firstMass*secondMass/(firstMass+secondMass);
    return mu*pairCoulombStrength/(orbitalAngularMomentum*hbar)
        *(classicalInverseSquareRadius(semiMajorAxis,
              orbitalAngularMomentum-0.5*hbar)
          -classicalInverseSquareRadius(semiMajorAxis,
              orbitalAngularMomentum+0.5*hbar));
}
// The same rule in the transport (audit 519; default since 520,
// CREM_NO_BORN_INVERSE_CUBE=1 restores the classical <r^-3>):
// every internal precession rate on the orbit (spin-orbit with Thomas, the
// partner's dipole field) is r^-3, so the internal part of the orbit-averaged
// BMT rates (total minus external) is scaled by <r^-3>_Born/<r^-3>_classical
// = L^2/(L^2 - hbar^2/4) at the current |L| >= hbar; the s band (no finite
// <r^-3>, no spin-orbit since 472) is left alone.  Applied after the contact
// rule above hbar.
inline void applyBornInverseCube(OrbitAveragedBmtAngularVelocities& rates,
                                 const Vec3& orbitalAngularMomentum) {
    static const bool on=std::getenv("CREM_NO_BORN_INVERSE_CUBE")==nullptr;
    const double L=orbitalAngularMomentum.norm();
    if(!on||!rates.valid||L<hbar*(1.0-1.0e-9)) return;
    const double ratio=L*L/(L*L-0.25*hbar*hbar);
    rates.first=rates.firstExternal+(rates.first-rates.firstExternal)*ratio;
    rates.second=rates.secondExternal+(rates.second-rates.secondExternal)*ratio;
}
// QUADRUPOLE RULE FOR THE PARTNER DIPOLE FIELD (audit 525, opt-in
// CREM_RULE_DIPOLE_TENSOR=1; a closed experiment since audit 531 -- no effect
// where the rates come from the level energy (526, 528, 530), failed for Ps
// without a channel, 529).  The orbit average of the partner's dipole
// field is classically (mu0/4pi) <r^-3> (-3/2)(L^L^ - 1/3) m_j (r^ in the plane,
// <r^r^> = (1 - L^L^)/2).  QM's r^r^ within l has the anisotropic coefficient
// kappa = l(l + 1)/(2 (L_l - 1)(L_l + 1)) instead of 1/2 (the replacement of
// audit 521): 2 kappa = 1.6 at l = 1, 0 at l = 0 -- the s-state isotropy of
// import 9 is its l = 0 case.  At l >= 1 the rule tensor has a negative
// eigenvalue along a definite L^ (-0.2 at l = 1): its classical meaning is the
// average over the cone of L, which the engine does not carry.  Applied at
// |L| >= hbar after the contact and Born rules: the partner part is made
// 2 kappa times the classical one (analytic correction).
inline void applyRuleDipoleTensor(OrbitAveragedBmtAngularVelocities& rates,
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole) {
    static const bool on=std::getenv("CREM_RULE_DIPOLE_TENSOR")!=nullptr;
    const double L=orbitalAngularMomentum.norm();
    if(!on||!rates.valid||L<hbar*(1.0-1.0e-9)||!(semiMajorAxis>0.0)) return;
    const int l=std::max(1,static_cast<int>(std::lround(L/hbar-0.5)));
    const double twoKappa=l*(l+1.0)/(l*(l+1.0)-0.75);
    static const bool born=std::getenv("CREM_NO_BORN_INVERSE_CUBE")==nullptr;
    const double R=born?L*L/(L*L-0.25*hbar*hbar):1.0;
    const double mu=firstMass*secondMass/(firstMass+secondMass);
    const double muk=mu*pairCoulombStrength;
    const double r3=muk*std::sqrt(muk)
        /(semiMajorAxis*std::sqrt(semiMajorAxis)*L*L*L);   // 1/b^3
    const Vec3 Lh=orbitalAngularMomentum*(1.0/L);
    const auto field=[&](const Vec3& m){
        return (Lh*dot(Lh,m)-m*(1.0/3.0))*(-1.5e-7*r3); };
    const double scale=(twoKappa-1.0)*R;
    rates.first+=field(secondDipole)*(-firstGyromagneticRatioOf()*scale);
    rates.second+=field(firstDipole)*(-secondGyromagneticRatioOf()*scale);
}
// ADIABATIC HYPERFINE TRANSPORT (audit 526; default, CREM_NO_HFS_ADIABATIC=1
// restores the classical BMT rates of the heavy spin).
// The hyperfine precession (MHz) is ~200x slower than the fine-structure
// precession of L and s about J (GHz), so the heavy spin sees the field
// averaged over that cone: its projection on J.  That projection is the one
// import 22 evaluates for the energy (Born squares, (S.r^)^2 = 1/4 by the
// projection rule of 521, Born <r^-3>), so the heavy spin's internal rate is
// replaced by Omega_h = a J_e, a = A_j (j + 1/2)/(hbar |F_e|): A_j the
// import-22 constant per unit <I.J>, J_e the engine's fine-structure axis
// (L + s_light), F_e = J_e + I_e (see below).
// The light spin and the orbit keep their rates (the reaction goes through
// the conserved J of the transport).  Pairs that are not particle-
// antiparticle, |L| >= hbar.
inline double hyperfineConstantPerIJ(double semiMajorAxis,int l,double j,
        double qLight,double qHeavy,double mLight,double gLight,
        double muHeavy) {
    const double mu=firstMass*secondMass/(firstMass+secondMass);
    const double JJ=j*(j+1.0), LL=l*(l+1.0);
    const double LJ=0.5*(JJ+LL-0.75), SJ=0.5*(JJ+0.75-LL), SL=0.5*(JJ-LL-0.75);
    const double L2=LL, Ll=l+0.5;   // (S.r^)^2 by the projection rule (521), 1/4 for spin 1/2
    const double sr2=0.75/3.0-(SL*(SL+0.5)-0.75*L2/3.0)/(2.0*(Ll-1.0)*(Ll+1.0));
    const double bracket=LJ/mu+gLight/(2.0*mLight)*(3.0*sr2-SJ);
    return -(qHeavy<0.0?-1.0:1.0)*2.0e-7*muHeavy*qLight
        *bornInverseCubeRadius(semiMajorAxis,(l+0.5)*hbar)*hbar*bracket/JJ;
}
// Light-spin rules of the transport for pairs that are not particle-
// antiparticle, |L| >= hbar (audits 526, 528):
//  * ADIABATIC HYPERFINE (526; default, CREM_NO_HFS_ADIABATIC=1 restores the
//    classical BMT rates): the heavy spin precesses in the field averaged over
//    the fine-structure cone, Omega_h = a J_e, with the Hamiltonian reaction
//    a I_e on the light spin (the conserved J then turns the orbit about I, |L|
//    kept); the transport conserves J_e + I, so I and J_e beat about F_e at
//    a |F_e|, set to A_j k/hbar -- the Bohr frequency of F = j +- 1/2 at the
//    Langer midpoint |F| = k = j + 1/2 -- hence a = A_j k/(hbar |F_e|).  The
//    light spin's classical rate from the heavy dipole field is removed.
//  * FINE-STRUCTURE MIDPOINT (528; default, CREM_NO_FS_MIDPOINT=1 restores
//    it): s and L precess about J_e = L + s at xi |J_e| with the engine's
//    lengths (audit 527: 7.8 ... 14.3 GHz in 2p, depending on the L-s angle);
//    the spin-orbit part of the light spin's rate is scaled by
//    (l + 1/2) hbar/|J_e|, so that the beat is xi (l + 1/2) = the j = l + 1/2
//    <-> l - 1/2 interval at the midpoint |J| = (l + 1/2) hbar for every angle.
// One switch for every fermion pair (audit 659): the Hamiltonian transport of
// 658 and the ledger of 657 on F_tr (e+e-) / F_H (other pairs).  DEFAULT since
// audit 660 (the author's decision); CREM_NO_PAIR_TRANSPORT=1 restores the
// state before (then CREM_PS_TRANSPORT_LEVEL / CREM_H_HAMILTONIAN_TRANSPORT
// switch the parts on).
inline bool pairTransportSwitch() {
    static const bool on=std::getenv("CREM_NO_PAIR_TRANSPORT")==nullptr;
    return on;
}
inline bool hydrogenHamiltonianSwitch() {   // audit 658, see hydrogenHamiltonianTransport
    static const bool on=std::getenv("CREM_H_HAMILTONIAN_TRANSPORT")!=nullptr;
    return on||pairTransportSwitch();
}
// Audit 658 (4): the hyperfine coefficient continuous in |J_e| -- linear
// through the Langer points |J_e| = k hbar, c(k hbar) = A_k k/hbar (k = l,
// l + 1; rule Q's k only labels the end points).  value: c, slope: dc/d|J_e|.
inline void hydrogenHyperfineCoefficient(double semiMajorAxis,int l,double Je,
        double qLight,double qHeavy,double mLight,double gLight,double muHeavy,
        double& value,double& slope) {
    const double c0=hyperfineConstantPerIJ(semiMajorAxis,l,l-0.5,qLight,qHeavy,
        mLight,gLight,muHeavy)*l/hbar;
    const double c1=hyperfineConstantPerIJ(semiMajorAxis,l,l+0.5,qLight,qHeavy,
        mLight,gLight,muHeavy)*(l+1.0)/hbar;
    slope=(c1-c0)/hbar;
    value=c0+slope*(Je-l*hbar);
}
inline void applyAdiabaticHyperfine(OrbitAveragedBmtAngularVelocities& rates,
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole) {
    static const bool hfsOn=std::getenv("CREM_NO_HFS_ADIABATIC")==nullptr;
    static const bool fsOn=std::getenv("CREM_NO_FS_MIDPOINT")==nullptr;
    const double L=orbitalAngularMomentum.norm();
    if((!hfsOn&&!fsOn)||!rates.valid||L<hbar*(1.0-1.0e-9)
       ||!(semiMajorAxis>0.0)) return;
    if(std::abs(firstMass-secondMass)<=1.0e-9*firstMass) return;
    const bool firstLight=firstMass<secondMass;
    const Vec3& lightMoment=firstLight?firstDipole:secondDipole;
    const Vec3& heavyMoment=firstLight?secondDipole:firstDipole;
    if(!(lightMoment.norm()>0.0)||!(heavyMoment.norm()>0.0)) return;
    const double qLight=firstLight?firstCharge:secondCharge;
    const double qHeavy=firstLight?secondCharge:firstCharge;
    const double mLight=firstLight?firstMass:secondMass;
    const double gLight=std::abs(firstLight?firstGFactor:secondGFactor);
    const int l=std::max(1,static_cast<int>(std::lround(L/hbar-0.5)));
    const Vec3 Lh=orbitalAngularMomentum*(1.0/L);
    const Vec3 sHat=lightMoment*((qLight<0.0?-1.0:1.0)/lightMoment.norm());
    const int k=std::clamp(static_cast<int>(std::lround(
        (Lh*(l+0.5)+sHat).norm())),l,l+1);           // rule Q, import 21
    const Vec3 Je=orbitalAngularMomentum+sHat*(0.5*hbar);
    if(!(Je.norm()>0.0)) return;
    // the light spin's rate from the heavy dipole field, as the transport has
    // it after the Born rule and, if on, the quadrupole rule (525)
    static const bool born=std::getenv("CREM_NO_BORN_INVERSE_CUBE")==nullptr;
    static const bool quad=std::getenv("CREM_RULE_DIPOLE_TENSOR")!=nullptr;
    const double R=born?L*L/(L*L-0.25*hbar*hbar):1.0;
    const double scale=R*(quad?l*(l+1.0)/(l*(l+1.0)-0.75):1.0);
    const double mu=firstMass*secondMass/(firstMass+secondMass), muk=mu*pairCoulombStrength;
    const double r3=muk*std::sqrt(muk)/(semiMajorAxis*std::sqrt(semiMajorAxis)*L*L*L);
    const Vec3 heavyField=(Lh*dot(Lh,heavyMoment)-heavyMoment*(1.0/3.0))*(-1.5e-7*r3);
    const double gammaLight=firstLight?firstGyromagneticRatioOf():secondGyromagneticRatioOf();
    const Vec3 heavyTerm=heavyField*(-gammaLight*scale);
    Vec3& light=firstLight?rates.first:rates.second;
    const Vec3& lightExternal=firstLight?rates.firstExternal:rates.secondExternal;
    Vec3& heavy=firstLight?rates.second:rates.first;
    const Vec3& heavyExternal=firstLight?rates.secondExternal:rates.firstExternal;
    const Vec3 spinOrbit=light-lightExternal-heavyTerm;
    const double fsScale=fsOn?(l+0.5)*hbar/Je.norm():1.0;
    if(hfsOn) {
        const double A=hyperfineConstantPerIJ(semiMajorAxis,l,k-0.5,qLight,
            qHeavy,mLight,gLight,heavyMoment.norm());
        const Vec3 Fe=Je+heavyMoment*((qHeavy<0.0?-1.0:1.0)*0.5*hbar
            /heavyMoment.norm());
        const double a=A*k/(hbar*Fe.norm());
        if(hydrogenHamiltonianSwitch()) {
            // Audit 658 (3, 4): the gradient of G = c(|J_e|)(|F_e| - |J_e|).
            double cv,cs;
            hydrogenHyperfineCoefficient(semiMajorAxis,l,Je.norm(),qLight,qHeavy,
                mLight,gLight,heavyMoment.norm(),cv,cs);
            const Vec3 Fh=Fe*(1.0/Fe.norm()), Jh=Je*(1.0/Je.norm());
            heavy=heavyExternal+Fh*cv;
            light=lightExternal+spinOrbit*fsScale+(Fh-Jh)*cv
                +Jh*(cs*(Fe.norm()-Je.norm()));
        } else {
            heavy=heavyExternal+Je*a;
            light=lightExternal+spinOrbit*fsScale+(Fe-Je)*a;
        }
    } else {
        light=lightExternal+spinOrbit*fsScale+heavyTerm;
    }
}
// THE ENERGY THE HYDROGEN TRANSPORT'S RATES ARE THE GRADIENT OF (audit 658,
// diagnostic), Omega_i = dF/dS_i term by term for the rules above: the
// fine-structure midpoint (528) rotates s and L about J_e at a rate that does
// not depend on |J_e|, Phi = w_SO (l + 1/2) hbar |J_e|/|L| (w_SO the spin-orbit
// rate along L^); the adiabatic hyperfine (526) is a (J_e . I_e); the external
// rates give U_Z = Omega_1,ext . S_1 + Omega_2,ext . S_2 (the orbit's Larmor
// term omega_L . L is added by the caller).  rates: as the transport has them
// BEFORE applyAdiabaticHyperfine.  Not valid where those rules do not act.
struct HydrogenTransportEnergy {
    bool valid=false;
    double fineStructure=0.0, hyperfine=0.0, zeeman=0.0;
    double perpendicular=0.0;   // |w_SO part not along L^| / |w_SO|
    double interval=0.0;        // Phi' hbar: the generator's j = l + 1/2 - (l - 1/2) interval
    int k=0;
};
inline HydrogenTransportEnergy hydrogenTransportEnergy(
        const OrbitAveragedBmtAngularVelocities& rates,double semiMajorAxis,
        const Vec3& orbitalAngularMomentum,const Vec3& firstDipole,
        const Vec3& secondDipole) {
    HydrogenTransportEnergy r;
    static const bool hfsOn=std::getenv("CREM_NO_HFS_ADIABATIC")==nullptr;
    static const bool fsOn=std::getenv("CREM_NO_FS_MIDPOINT")==nullptr;
    const double L=orbitalAngularMomentum.norm();
    if(!hfsOn||!fsOn||!rates.valid||L<hbar*(1.0-1.0e-9)||!(semiMajorAxis>0.0)) return r;
    if(std::abs(firstMass-secondMass)<=1.0e-9*firstMass) return r;
    const bool firstLight=firstMass<secondMass;
    const Vec3& lightMoment=firstLight?firstDipole:secondDipole;
    const Vec3& heavyMoment=firstLight?secondDipole:firstDipole;
    if(!(lightMoment.norm()>0.0)||!(heavyMoment.norm()>0.0)) return r;
    const double qLight=firstLight?firstCharge:secondCharge;
    const double qHeavy=firstLight?secondCharge:firstCharge;
    const double mLight=firstLight?firstMass:secondMass;
    const double gLight=std::abs(firstLight?firstGFactor:secondGFactor);
    const int l=std::max(1,static_cast<int>(std::lround(L/hbar-0.5)));
    const Vec3 Lh=orbitalAngularMomentum*(1.0/L);
    const Vec3 sHat=lightMoment*((qLight<0.0?-1.0:1.0)/lightMoment.norm());
    const Vec3 iHat=heavyMoment*((qHeavy<0.0?-1.0:1.0)/heavyMoment.norm());
    const int k=std::clamp(static_cast<int>(std::lround(
        (Lh*(l+0.5)+sHat).norm())),l,l+1);
    const Vec3 Je=orbitalAngularMomentum+sHat*(0.5*hbar);
    const Vec3 Ie=iHat*(0.5*hbar);
    static const bool born=std::getenv("CREM_NO_BORN_INVERSE_CUBE")==nullptr;
    static const bool quad=std::getenv("CREM_RULE_DIPOLE_TENSOR")!=nullptr;
    const double R=born?L*L/(L*L-0.25*hbar*hbar):1.0;
    const double scale=R*(quad?l*(l+1.0)/(l*(l+1.0)-0.75):1.0);
    const double mu=firstMass*secondMass/(firstMass+secondMass), muk=mu*pairCoulombStrength;
    const double r3=muk*std::sqrt(muk)/(semiMajorAxis*std::sqrt(semiMajorAxis)*L*L*L);
    const Vec3 heavyField=(Lh*dot(Lh,heavyMoment)-heavyMoment*(1.0/3.0))*(-1.5e-7*r3);
    const double gammaLight=firstLight?firstGyromagneticRatioOf():secondGyromagneticRatioOf();
    const Vec3& light=firstLight?rates.first:rates.second;
    const Vec3& lightExternal=firstLight?rates.firstExternal:rates.secondExternal;
    const Vec3& heavyExternal=firstLight?rates.secondExternal:rates.firstExternal;
    const Vec3 spinOrbit=light-lightExternal-heavyField*(-gammaLight*scale);
    const double w=dot(spinOrbit,Lh);
    r.perpendicular=(spinOrbit-Lh*w).norm()/std::max(std::abs(w),1.0e-300);
    r.fineStructure=w*(l+0.5)*hbar*Je.norm()/L;
    r.interval=w*(l+0.5)*hbar*hbar/L;
    const double A=hyperfineConstantPerIJ(semiMajorAxis,l,k-0.5,qLight,
        qHeavy,mLight,gLight,heavyMoment.norm());
    const double a=A*k/(hbar*(Je+Ie).norm());
    if(hydrogenHamiltonianSwitch()) {
        double cv,cs;
        hydrogenHyperfineCoefficient(semiMajorAxis,l,Je.norm(),qLight,qHeavy,
            mLight,gLight,heavyMoment.norm(),cv,cs);
        r.hyperfine=cv*((Je+Ie).norm()-Je.norm());
    } else r.hyperfine=a*dot(Je,Ie);
    r.zeeman=dot(lightExternal,sHat*(0.5*hbar))+dot(heavyExternal,Ie);
    r.k=k;
    r.valid=true;
    return r;
}
// Pair born with a singlet/triplet channel (spins prepared, import 7, or the
// Born channel, import 15); read by the level energy (crem_collapse.hpp) and,
// since audit 530, by the transport.
inline thread_local bool gSingletChannelEligible=false;
// The level energies E_J (J = l - 1, l, l + 1) of a particle-antiparticle
// triplet at l >= 1 -- import 18 at the Born point, <S12> from the projection
// rule (521); the singlet of the same l is at 0 (rule B, the triplet centroid).
// |m1|, |m2| are the moments.  Shared by the transport (530/544) and the field
// eigenstates of import 23 (audit 547).
inline void positroniumTripletLevels(double semiMajorAxis,int l,double n1,
        double n2,double E[3]) {
    const double r3=bornInverseCubeRadius(semiMajorAxis,(l+0.5)*hbar);
    const double g=std::abs(firstGFactor);
    const double aSO=(2.0*g-1.0)*pairCoulombStrength*hbar*hbar*r3
        /(2.0*firstMass*firstMass*c*c);
    const double bT=1.0e-7*n1*n2*r3;
    for(int i=0;i<3;++i) {
        const int J=l-1+i;
        const double LS=0.5*(J*(J+1.0)-l*(l+1.0)-2.0);
        const double Ll=l+0.5, L2=l*(l+1.0);   // projection rule (521), S^2 = 2
        const double P=2.0/3.0-(LS*(LS+0.5)-2.0*L2/3.0)/(2.0*(Ll-1.0)*(Ll+1.0));
        E[i]=aSO*LS+bT*(6.0*P-4.0);
    }
}
// SPIN RATE OF THE Ps TRIPLET FROM THE LEVEL ENERGY (audit 530; default,
// CREM_NO_PS_SPIN_RULE=1 restores the classical BMT rates).  For a particle-
// antiparticle triplet with a channel at l >= 1 the level energy of import 18,
// E_J = a <L.S>_J + b <S12>_J, depends on J alone.  A classical H(|J|) turns S
// and L rigidly about J at omega = H'(|J|)/hbar; H is the parabola through
// (J + 1/2, E_J), J = l - 1, l, l + 1 (Langer points), whose slope at the
// midpoints |J| = l, l + 1 is exactly E(J) - E(J - 1) -- the midpoint rule of
// 526/528 for three levels.  The internal rates of both spins are replaced by
// omega J^_e (J_e = L + S, engine lengths); the orbit follows through the
// conserved J.  (Transport classical before: 3.42 / 5.02 GHz against the
// measured 5.487 / 4.388 GHz, audit 529.)
inline void applyPositroniumSpinRule(OrbitAveragedBmtAngularVelocities& rates,
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole) {
    static const bool on=std::getenv("CREM_NO_PS_SPIN_RULE")==nullptr
        &&std::getenv("CREM_NO_P_STATE_QM_SPIN")==nullptr;
    const double L=orbitalAngularMomentum.norm();
    if(!on||!gSingletChannelEligible||!rates.valid||L<hbar*(1.0-1.0e-9)
       ||!(semiMajorAxis>0.0)) return;
    if(!(std::abs(firstMass-secondMass)<=1.0e-9*firstMass
         &&firstCharge*secondCharge<0.0)) return;
    const double n1=firstDipole.norm(), n2=secondDipole.norm();
    if(!(n1>0.0)||!(n2>0.0)) return;
    const Vec3 s1=firstDipole*((firstCharge<0.0?-1.0:1.0)/n1);
    const Vec3 s2=secondDipole*((secondCharge<0.0?-1.0:1.0)/n2);
    const int l=std::max(1,static_cast<int>(std::lround(L/hbar-0.5)));
    double E[3], X[3];
    positroniumTripletLevels(semiMajorAxis,l,n1,n2,E);
    for(int i=0;i<3;++i) X[i]=l-1+i+0.5;
    // parabola through (X_i, E_i): value and slope at x
    const double d01=(E[1]-E[0])/(X[1]-X[0]), d12=(E[2]-E[1])/(X[2]-X[1]);
    const double curvature=(d12-d01)/(X[2]-X[0]);
    const auto level=[&](double x,double& value,double& slope) {
        value=E[0]+d01*(x-X[0])+curvature*(x-X[0])*(x-X[1]);
        slope=d01+curvature*((x-X[0])+(x-X[1]));
    };
    // IN AN EXTERNAL FIELD (audit 544; default, CREM_NO_PS_FIELD_RULES=1
    // restores 530/534): the level energy in the form of the s band, where the
    // contact K n1.n2 = E_S + Delta E (3 + n1.n2)/4 (rule B: P_T = (3 +
    // <sigma1.sigma2>)/4); at l >= 1 Delta E -> H(|J'|) - E_S with the singlet
    // E_S = 0 (rule B: <L.S> = <S12> = 0, the triplet centroid) and J' = L +
    // hbar s^ (the triplet's spin length; with |S| = hbar s the relative mode
    // picked up H' cos(s^, J^), audit 542).  F = E_S + (H - E_S) w_T gives
    //   Omega_i = w_T H'(|J'|) (J'^ - (J'^.s^) s^)/s + (H/(2 hbar)) n_j,
    // the first term turning s^ about J' (J = L + S conserved, L = J - S), the
    // second the restoring precession of the relative mode at (E_J - E_S)/hbar
    // that keeps the field from mixing 1P_1 in without limit (the engine
    // before: 13 x QM at 0.01 T, audits 542, 543).  Without a field the
    // relative mode of a channel pair stays zero, so the rule is gated on the
    // field (B = 0 bit for bit); prepared singlets keep their own transport.
    static const bool fieldRules=std::getenv("CREM_NO_PS_FIELD_RULES")==nullptr;
    const Vec3 spinSum=s1+s2;
    const double spinSumNorm=spinSum.norm();
    if(fieldRules&&!gSingletSpinTransport&&gExternalMagneticField.norm()>0.0
       &&0.5*spinSumNorm>1.0e-6) {
        const Vec3 sHat=spinSum*(1.0/spinSumNorm);
        const Vec3 Jp=orbitalAngularMomentum+sHat*hbar;
        const double xp=Jp.norm()/hbar;
        if(!(xp>0.0)) return;
        const Vec3 JpHat=Jp*(1.0/(xp*hbar));
        double H,slope;
        level(xp,H,slope);
        const double wT=0.25*(3.0+dot(s1,s2));
        const Vec3 turn=(JpHat-sHat*dot(JpHat,sHat))
            *(wT*slope/hbar*2.0/spinSumNorm);
        rates.first=rates.firstExternal+turn+s2*(0.5*H/hbar);
        rates.second=rates.secondExternal+turn+s1*(0.5*H/hbar);
        return;
    }
    if(!(dot(s1,s2)>=0.0)) {
        // SINGLET (audit 534; CREM_NO_PS_SINGLET_RULE=1 keeps the classical
        // rates): the singlet level energy does not depend on the orientation
        // of the spins (rule B: <L.S> = 0, <S12> = 0, contact by S alone, 533),
        // so the rate from the level energy is zero for both -- the S = 0 case
        // of the rule; external rates stay (the field part of the singlet
        // transport, audit 355, is a separate rule).
        static const bool singletRule=
            std::getenv("CREM_NO_PS_SINGLET_RULE")==nullptr;
        if(singletRule) {
            rates.first=rates.firstExternal;
            rates.second=rates.secondExternal;
        }
        return;
    }
    const Vec3 Je=orbitalAngularMomentum+(s1+s2)*(0.5*hbar);
    const double x=Je.norm()/hbar;
    if(!(x>0.0)) return;
    const double slope=d01+curvature*((x-X[0])+(x-X[1]));
    const Vec3 omega=Je*(slope/(hbar*hbar*x));
    rates.first=rates.firstExternal+omega;
    rates.second=rates.secondExternal+omega;
}
// THE ENERGY THE Ps SPIN RULE'S RATES ARE THE GRADIENT OF (audit 656,
// diagnostic): Omega_i = (2/hbar) dF/dn_i for the branches above -- no field
// F = H(|J_e|); in a field F = (H(|J'|) - E_S) w_T + s U_Z (with 541a's
// s-weighted Zeeman, U_Z = (hbar/2)(Omega1_ext.n1 + Omega2_ext.n2)); the
// singlet branch F = U_Z.  NaN where the rule does not act.
inline double positroniumTransportEnergy(double semiMajorAxis,
        const Vec3& orbitalAngularMomentum,const Vec3& firstDipole,
        const Vec3& secondDipole,const Vec3& firstExternal,
        const Vec3& secondExternal,double* zeemanPart=nullptr) {
    const double nan=std::numeric_limits<double>::quiet_NaN();
    static const bool on=std::getenv("CREM_NO_PS_SPIN_RULE")==nullptr
        &&std::getenv("CREM_NO_P_STATE_QM_SPIN")==nullptr;
    const double L=orbitalAngularMomentum.norm();
    if(!on||!gSingletChannelEligible||gSingletSpinTransport
       ||L<hbar*(1.0-1.0e-9)||!(semiMajorAxis>0.0)) return nan;
    if(!(std::abs(firstMass-secondMass)<=1.0e-9*firstMass
         &&firstCharge*secondCharge<0.0)) return nan;
    const double n1=firstDipole.norm(), n2=secondDipole.norm();
    if(!(n1>0.0)||!(n2>0.0)) return nan;
    const Vec3 s1=firstDipole*((firstCharge<0.0?-1.0:1.0)/n1);
    const Vec3 s2=secondDipole*((secondCharge<0.0?-1.0:1.0)/n2);
    const int l=std::max(1,static_cast<int>(std::lround(L/hbar-0.5)));
    double E[3], X[3];
    positroniumTripletLevels(semiMajorAxis,l,n1,n2,E);
    for(int i=0;i<3;++i) X[i]=l-1+i+0.5;
    const double d01=(E[1]-E[0])/(X[1]-X[0]), d12=(E[2]-E[1])/(X[2]-X[1]);
    const double curvature=(d12-d01)/(X[2]-X[0]);
    const auto level=[&](double x) {
        return E[0]+d01*(x-X[0])+curvature*(x-X[0])*(x-X[1]); };
    static const bool fieldRules=std::getenv("CREM_NO_PS_FIELD_RULES")==nullptr;
    const Vec3 spinSum=s1+s2;
    const double spinSumNorm=spinSum.norm();
    if(fieldRules&&gExternalMagneticField.norm()>0.0&&0.5*spinSumNorm>1.0e-6) {
        const Vec3 Jp=orbitalAngularMomentum+spinSum*(hbar/spinSumNorm);
        const double s=0.5*spinSumNorm, wT=0.25*(3.0+dot(s1,s2));
        const double UZ=0.5*hbar*(dot(firstExternal,s1)+dot(secondExternal,s2));
        if(zeemanPart) *zeemanPart=s*UZ;
        return level(Jp.norm()/hbar)*wT+s*UZ;
    }
    const double UZ=0.5*hbar*(dot(firstExternal,s1)+dot(secondExternal,s2));
    if(zeemanPart) *zeemanPart=UZ;
    if(!(dot(s1,s2)>=0.0)) return UZ;
    const Vec3 Je=orbitalAngularMomentum+spinSum*(0.5*hbar);
    return level(Je.norm()/hbar)+UZ;
}
inline void applyContactAboveHbar(OrbitAveragedBmtAngularVelocities& rates,
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole,double reducedMass) {
    const double orbitalNorm=orbitalAngularMomentum.norm();
    if(!rates.valid||!qrContactSpinRule()||orbitalNorm<hbar*(1.0-1.0e-9))
        return;
    const double circularSquared=
        reducedMass*pairCoulombStrength*semiMajorAxis;
    if(!(circularSquared>0.0)) return;
    const double eccentricity=std::sqrt(std::max(0.0,
        1.0-orbitalNorm*orbitalNorm/circularSquared));
    const double density=orbitAveragedContactDensity(semiMajorAxis,
        std::min(eccentricity,0.999999));
    const double fermi=(2.0/3.0)*mu0*density;
    rates.first-=secondDipole*(-firstGyromagneticRatioOf()*fermi);
    rates.second-=firstDipole*(-secondGyromagneticRatioOf()*fermi);
}

// NO SPIN-ORBIT AT l = 0 (audit 470 opt-in, DEFAULT since audit 472;
// CREM_S_STATE_SPIN_ORBIT=1 restores the classical orbital part).  Quantum
// mechanics has no spin-orbit coupling in an s state, but the rule above
// used to keep the classical orbital part of the precession (the L = hbar/2
// orbit's spin-orbit, 1.65e12 rad/s in Ps 1s, 4.4e12 in hydrogen) and
// replace only the partner part.  In hydrogen the two rates differ
// (electron 4.4e12, proton 1.3e10 rad/s), so it scrambled the hyperfine
// orientation within picoseconds (audit 470).  Now only the external/ZPF
// precession and the Fermi contact remain at l = 0.
inline bool sStateNoSpinOrbit() {
    static const bool on=std::getenv("CREM_S_STATE_SPIN_ORBIT")==nullptr;
    return on;
}
// Ps TRIPLET IN AN EXTERNAL FIELD (audit 541; default, CREM_NO_PS_FIELD_RULES=1
// restores the plain BMT external rates).  For a particle-antiparticle triplet
// with a channel in the s band, two rules on the external sector:
//  (a) the Zeeman energy of the pair weighted by sqrt(P_T) = s = |n1 + n2|/2
//      (the S/T0 mixing element is 4Z sqrt(P_S P_T) in QM, 2Z sqrt(P_S)
//      classically; with it the stationary m = 0 state is Breit-Rabi exactly,
//      audit 539): Omega_i' = s Omega_i + (2/hbar) U_Z (n1 + n2)/(4s);
//  (b) damping from the decay of the singlet component -- the classical
//      counterpart of the evolution conditioned on survival, dw/dt =
//      -(Gamma_p - Gamma_o) w (1 - w) exactly for two levels (audit 540):
//      Omega_1 += kappa n1 x n2, Omega_2 += kappa n2 x n1, kappa =
//      (Gamma_p - Gamma_o)/4; in the external sector, so J is not conserved by
//      it and L is untouched.
// The rule's external rates from the plain BMT external rates (base1, base2)
// and the current moments; false when the rule does not apply.
inline bool positroniumFieldRuleExternal(const Vec3& base1,const Vec3& base2,
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole,Vec3& out1,Vec3& out2) {
    static const bool on=std::getenv("CREM_NO_PS_FIELD_RULES")==nullptr;
    if(!on||!gSingletChannelEligible||gSingletSpinTransport
       ||!(gExternalMagneticField.norm()>0.0)) return false;
    if(!(std::abs(firstMass-secondMass)<=1.0e-9*firstMass
         &&firstCharge*secondCharge<0.0)) return false;
    // Audit 544: also at |L| >= hbar (the Zeeman part, with the 2P level energy
    // of applyPositroniumSpinRule); no damping there -- the contact density of
    // l >= 1 is zero.
    const bool sBand=orbitalAngularMomentum.norm()<hbar*(1.0-1.0e-9);
    const double m1=firstDipole.norm(), m2=secondDipole.norm();
    if(!(m1>0.0)||!(m2>0.0)) return false;
    const Vec3 n1=firstDipole*((firstCharge<0.0?-1.0:1.0)/m1);
    const Vec3 n2=secondDipole*((secondCharge<0.0?-1.0:1.0)/m2);
    const Vec3 sum=n1+n2;
    const double s=0.5*sum.norm();
    if(!(s>1.0e-6)) return false;                 // the singlet: not this rule
    const double UZ=0.5*hbar*(dot(base1,n1)+dot(base2,n2));
    const Vec3 common=sum*((2.0/hbar)*UZ/(4.0*s));
    double kappa=0.0;
    if(sBand) {
        const double density=quiggaRosnerContactDensity(semiMajorAxis,
            orbitalAngularMomentum.norm());
        const double gammaPara=geometricAnnihilationRateCoefficient()  // 681, 1050
            *density*paraRateQedFactor();
        const double epsilon=4.0*(pi*pi-9.0)*fineStructureConstant/(9.0*pi)
            *orthoRateQedFactor()/paraRateQedFactor()    // audit 575
            +leptonPairRateRatio()/paraRateQedFactor();  // audit 1387; 1428: every particle-antiparticle pair with a lighter lepton
        kappa=0.25*gammaPara*(1.0-epsilon);
    }
    out1=base1*s+common+cross(n1,n2)*kappa;
    out2=base2*s+common+cross(n2,n1)*kappa;
    return true;
}
inline void applyPositroniumFieldRules(OrbitAveragedBmtAngularVelocities& rates,
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole) {
    if(!rates.valid) return;
    Vec3 first,second;
    if(!positroniumFieldRuleExternal(rates.firstExternal,rates.secondExternal,
           semiMajorAxis,orbitalAngularMomentum,firstDipole,secondDipole,
           first,second)) return;
    rates.first+=first-rates.firstExternal;
    rates.second+=second-rates.secondExternal;
    rates.firstExternal=first;
    rates.secondExternal=second;
}
// CONTACT TORQUE FROM THE WHOLE LEVEL ENERGY (audit 537; default,
// CREM_NO_SPIN_CONTACT_LEVEL=1 restores the magnetic contact alone).  In the
// s band of a particle-antiparticle pair with a channel the level splitting is
// the magnetic contact (4/7 of the Ps HFS) plus the virtual annihilation of the
// triplet (import 16, 3/7); the latter is a step in the energy and gave no
// torque, so the relative mode of the spins precessed at 4/7 Delta E/hbar and
// the field mixed the o-Ps m = 0 state 6x too strongly (audits 535, 536).  The
// rate from the whole level energy (slope at the midpoint |S| = hbar between
// S = 0 and S = 1, as in 526-530) scales the contact part by
// f = 1 + (2 pi alpha hbar^3/(m^2 c))/((8/3) mu0 |m1||m2|) -- the formulas of the
// energy, the density cancels; 7/4 for Ps.
inline double sStateContactTorqueFactor() {
    static const bool on=std::getenv("CREM_NO_SPIN_CONTACT_LEVEL")==nullptr
        &&std::getenv("CREM_NO_VIRTUAL_ANNIHILATION_ENERGY")==nullptr;
    if(!on||!gSingletChannelEligible) return 1.0;
    if(!(std::abs(firstMass-secondMass)<=1.0e-9*firstMass
         &&firstCharge*secondCharge<0.0)) return 1.0;
    const double magnetic=(8.0/3.0)*mu0*firstMagneticMoment*secondMagneticMoment;
    if(!(magnetic>0.0)) return 1.0;
    return 1.0+2.0*pi*fineStructureConstant*hbar*hbar*hbar
        /(firstMass*firstMass*c)/magnetic;
}
inline void applySStateIsotropy(OrbitAveragedBmtAngularVelocities& rates,
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole,double reducedMass,
        double zeroPointPhase,const Vec3& periapsisDirection) {
    if(!rates.valid||!sStateIsotropyActive(orbitalAngularMomentum)) return;
    const double m1=firstDipole.norm(), m2=secondDipole.norm();
    if(!(m1>0.0)||!(m2>0.0)) return;
    const double tiny=1.0e-12;
    const auto orbital=orbitAveragedBmtAngularVelocities(semiMajorAxis,
        orbitalAngularMomentum,firstDipole*tiny,secondDipole*tiny,reducedMass,
        zeroPointPhase,periapsisDirection);
    if(!orbital.valid) return;
    const Vec3 orbitalFirst=sStateNoSpinOrbit()?orbital.firstExternal:orbital.first;
    const Vec3 orbitalSecond=sStateNoSpinOrbit()?orbital.secondExternal:orbital.second;
    if(qrContactSpinRule()) {
        // Audit 378: the isotropic partner part is the Fermi term with the
        // Quigga-Rosner density (see qrContactSpinRule).
        const double fermi=(2.0/3.0)*mu0*quiggaRosnerContactDensity(
            semiMajorAxis,orbitalAngularMomentum.norm())
            *sStateContactTorqueFactor();
        const Vec3 shift1=(orbitalFirst
            +secondDipole*(-firstGyromagneticRatioOf()*fermi))-rates.first;
        const Vec3 shift2=(orbitalSecond
            +firstDipole*(-secondGyromagneticRatioOf()*fermi))-rates.second;
        rates.first+=shift1;
        rates.second+=shift2;
        return;
    }
    double trace1=0.0,trace2=0.0;
    const Vec3 axes[3]={{1,0,0},{0,1,0},{0,0,1}};
    for(const Vec3& axis: axes) {
        const auto probe=orbitAveragedBmtAngularVelocities(semiMajorAxis,
            orbitalAngularMomentum,axis*m1,axis*m2,reducedMass,
            zeroPointPhase,periapsisDirection);
        if(!probe.valid) return;
        trace1+=dot(axis,probe.first-orbital.first)/m2;   // A_1 m_2 along axis
        trace2+=dot(axis,probe.second-orbital.second)/m1; // A_2 m_1 along axis
    }
    const Vec3 shift1=(orbitalFirst+secondDipole*(trace1/3.0))-rates.first;
    const Vec3 shift2=(orbitalSecond+firstDipole*(trace2/3.0))-rates.second;
    rates.first+=shift1;
    rates.second+=shift2;
}

// FAST SECULAR RATES (audit 388; CREM_SPIN_SLOW_RATES=1 restores the old
// evaluation).  Purely numerical: the same rates at a lower cost.
inline bool fastSecularRates() {
    static const bool on=std::getenv("CREM_SPIN_SLOW_RATES")==nullptr;
    return on;
}

// The orbit-averaged rates with the s-state rule applied.  Under the QR rule
// applySStateIsotropy replaces first/second entirely by the orbital part (the
// average with the moments scaled by 1e-12) plus the Fermi term, so the full
// average is needed only for valid and averagedOrbitalFrequency, which do not
// depend on the moments: one average instead of two (audit 388).  The
// moment-dependent extras of the result (the coherent M1 power) then belong
// to the scaled moments; advanceCoupledSecularSpinOrbit does not read them.
inline OrbitAveragedBmtAngularVelocities secularRatesWithSStateRule(
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole,double reducedMass,
        double zeroPointPhase,const Vec3& periapsisDirection) {
    if(fastSecularRates()&&sStateIsotropyActive(orbitalAngularMomentum)
       &&qrContactSpinRule()&&firstDipole.norm()>0.0
       &&secondDipole.norm()>0.0) {
        const double tiny=1.0e-12;
        OrbitAveragedBmtAngularVelocities rates=
            orbitAveragedBmtAngularVelocities(semiMajorAxis,
                orbitalAngularMomentum,firstDipole*tiny,secondDipole*tiny,
                reducedMass,zeroPointPhase,periapsisDirection);
        if(!rates.valid) return rates;
        if(sStateNoSpinOrbit()) {
            rates.first=rates.firstExternal;
            rates.second=rates.secondExternal;
        }
        const double fermi=(2.0/3.0)*mu0*quiggaRosnerContactDensity(
            semiMajorAxis,orbitalAngularMomentum.norm())
            *sStateContactTorqueFactor();
        rates.first+=secondDipole*(-firstGyromagneticRatioOf()*fermi);
        rates.second+=firstDipole*(-secondGyromagneticRatioOf()*fermi);
        return rates;
    }
    OrbitAveragedBmtAngularVelocities rates=orbitAveragedBmtAngularVelocities(
        semiMajorAxis,orbitalAngularMomentum,firstDipole,secondDipole,
        reducedMass,zeroPointPhase,periapsisDirection);
    if(!rates.valid) return rates;
    applySStateIsotropy(rates,semiMajorAxis,orbitalAngularMomentum,
        firstDipole,secondDipole,reducedMass,zeroPointPhase,
        periapsisDirection);
    return rates;
}

// HAMILTONIAN HYDROGEN TRANSPORT (audit 658; opt-in CREM_H_HAMILTONIAN_TRANSPORT=1,
// pairs that are not particle-antiparticle, |L| >= hbar).  The rates of the
// rules 519 / 526 / 528 and the external ones are the gradient of
// F_H = Phi(|J_e|) + a (J_e . I_e) + U_Z + omega_L . L (hydrogenTransportEnergy)
// except for two terms (658 stage A): (1) the singlet rule 355 turns both spins
// at their mean rate -- symmetric couplings of Ps, not of e / p in 2P, where s
// couples to L first; it is not applied; (2) audit 499's spin rate from the
// orbit's Larmor velocity depends on the orbit's orientation, so U_ext =
// S_1.Omega_1,ext + S_2.Omega_2,ext exerts the reaction torque
// dL/dt = -dU_ext/dtheta on the orbit, which the transport did not apply
// (a steady 0.9 ueV/ns in 2P at 1 T).  Its part perpendicular to L is added
// to J here (central differences of rigid orbit rotations); the part along L
// (periapsis dependence) is left out.  Ps: omega_L = 0, unchanged.
inline bool hydrogenHamiltonianTransport(const Vec3& orbitalAngularMomentum) {
    return hydrogenHamiltonianSwitch()&&!(std::abs(firstMass-secondMass)<=1.0e-9*firstMass
                 &&firstCharge*secondCharge<0.0)
        &&orbitalAngularMomentum.norm()>=hbar*(1.0-1.0e-9);
}
inline Vec3 externalOrbitReactionTorque(double semiMajorAxis,
        const Vec3& orbitalAngularMomentum,const Vec3& firstDipole,
        const Vec3& secondDipole,double reducedMass,double zeroPointPhase,
        const Vec3& periapsisDirection) {
    if(!(gExternalMagneticField.norm()>0.0)) return {};
    const double L=orbitalAngularMomentum.norm();
    if(!(L>0.0)) return {};
    const Vec3 Lh=orbitalAngularMomentum*(1.0/L);
    const Vec3 S1=firstDipole*(1.0/firstGyromagneticRatioOf());
    const Vec3 S2=secondDipole*(1.0/secondGyromagneticRatioOf());
    const auto energy=[&](const Vec3& axis,double angle,bool& ok) {
        const Vec3 Lr=rotateDipoleByAngularVelocity(orbitalAngularMomentum,axis,angle);
        const Vec3 pr=orbitPlaneDirection(Lr,
            rotateDipoleByAngularVelocity(periapsisDirection,axis,angle));
        const auto r=orbitAveragedBmtAngularVelocities(semiMajorAxis,Lr,
            firstDipole,secondDipole,reducedMass,zeroPointPhase,pr);
        ok=ok&&r.valid;
        return dot(r.firstExternal,S1)+dot(r.secondExternal,S2);
    };
    const Vec3 e1=orbitPlaneDirection(orbitalAngularMomentum,periapsisDirection);
    const Vec3 e2=cross(Lh,e1);
    const double eps=1.0e-4;
    bool ok=true;
    const double d1=(energy(e1,eps,ok)-energy(e1,-eps,ok))/(2.0*eps);
    const double d2=(energy(e2,eps,ok)-energy(e2,-eps,ok))/(2.0*eps);
    if(!ok) return {};
    if(std::getenv("CREM_DEBUG_H_REACTION")) {
        static int n=0;
        if(n++<6) { bool k=true; std::fprintf(stderr,"H_REACTION U %.6e dU/dth %.3e %.3e |tau|/|L| %.3e rad/s\n",
            energy(e1,0.0,k),d1,d2,std::sqrt(d1*d1+d2*d2)/L); }
    }
    return (e1*d1+e2*d2)*(-1.0);
}
// The singlet rule off for the duration of one advance (658 (1)).
struct SingletTransportSuspension {
    bool saved, active;
    explicit SingletTransportSuspension(bool on)
        :saved(gSingletSpinTransport),active(on) { if(active) gSingletSpinTransport=false; }
    ~SingletTransportSuspension() { if(active) gSingletSpinTransport=saved; }
};
inline SecularSpinOrbitAdvance advanceCoupledSecularSpinOrbit(
        const SecularSpinOrbitState& initial,double semiMajorAxis,
        double reducedMass,double elapsedTime,
        // CREM_SPIN_SUBSTEP overrides the per-substep rotation bound, so
        // the mutual-angle libration can be tested for step convergence.
        double maximumRotationPerSubstep=
            std::getenv("CREM_SPIN_SUBSTEP")
            ?std::atof(std::getenv("CREM_SPIN_SUBSTEP")):0.05,
        int maximumSubsteps=65536) {
    SecularSpinOrbitAdvance result;
    result.state=initial;
    const bool hamiltonianH=isFinite(initial.orbitalAngularMomentum)
        &&hydrogenHamiltonianTransport(initial.orbitalAngularMomentum);   // audit 658
    const SingletTransportSuspension singletSuspension(hamiltonianH);
    if(isFinite(initial.orbitalAngularMomentum)
       &&isFinite(initial.periapsisDirection)
       &&initial.orbitalAngularMomentum.norm()>0.0) {
        result.state.periapsisDirection=orbitPlaneDirection(
            initial.orbitalAngularMomentum,initial.periapsisDirection);
    }
    if(elapsedTime==0.0) {
        result.completed=isFinite(initial.orbitalAngularMomentum)
            &&isFinite(initial.firstDipole)&&isFinite(initial.secondDipole)
            &&std::isfinite(initial.zeroPointPhase)
            &&isFinite(initial.periapsisDirection)
            &&result.state.periapsisDirection.norm()>0.0;
        result.relativeAngularMomentumResidual=result.completed?0.0:
            std::numeric_limits<double>::infinity();
        return result;
    }
    if(!(elapsedTime>0.0)||!(semiMajorAxis>0.0)||!(reducedMass>0.0)
       ||!(maximumRotationPerSubstep>0.0)||maximumSubsteps<1
       ||!std::isfinite(elapsedTime)||!std::isfinite(semiMajorAxis)
       ||!std::isfinite(reducedMass)
       ||!std::isfinite(maximumRotationPerSubstep)
       ||!isFinite(initial.orbitalAngularMomentum)
       ||!isFinite(initial.firstDipole)||!isFinite(initial.secondDipole)
       ||!std::isfinite(initial.zeroPointPhase)
       ||!isFinite(initial.periapsisDirection)
       ||!(result.state.periapsisDirection.norm()>0.0)) {
        return result;
    }
    const double firstGyromagneticRatio=firstGyromagneticRatioOf();
    const double secondGyromagneticRatio=secondGyromagneticRatioOf();
    if(!(std::abs(firstGyromagneticRatio)>0.0)
       ||!(std::abs(secondGyromagneticRatio)>0.0)) return result;

    const auto spinTotal=[&](const Vec3& first,const Vec3& second) {
        return first/firstGyromagneticRatio
            +second/secondGyromagneticRatio;
    };
    // The ZPF phase advances at the orbit-averaged OSCULATING orbital
    // frequency, which is what the mechanical path integrates one step at a
    // time (electrodynamics.hpp advances State::zeroPointPhase by
    // osculatingOrbitalFrequency(s)*dt), and what every node of the
    // quadrature tunes its own ZPF band to.
    //
    // This used to advance by the MEAN MOTION instead, with a comment
    // asserting that was "exactly the quantity osculatingOrbitalFrequency*dt
    // advances State::zeroPointPhase by on the mechanical path".  It is not,
    // and only a circle hides the difference: osculatingOrbitalFrequency is
    // built from the instantaneous separation, sqrt(K/(mu r^3)), so it goes
    // as r^-3/2 while the mean motion is fixed at a^-3/2.  Around the
    // validation's own eccentric reference (e^2=0.945) the instantaneous
    // value runs from 0.361 n at apoapsis to 214.7 n at periapsis, a swing of
    // 595x, and its TIME AVERAGE is 1.5978 n -- so the secular path was
    // accumulating ZPF phase ~60% slower than the mechanical path does over
    // the same elapsed time, putting the two on different realizations of the
    // same field.  Taking the average from the same orbit walk that samples
    // the field costs nothing and makes them agree by construction; at e=0 it
    // reduces to the mean motion identically, so circular orbits are
    // unchanged.
    // Taken per substep from the rates below rather than computed here: it
    // depends on the eccentricity, which the transported orbital angular
    // momentum changes as the substeps proceed.
    const Vec3 initialAngularMomentum=
        initial.orbitalAngularMomentum
        +spinTotal(initial.firstDipole,initial.secondDipole);
    Vec3 transportedAngularMomentum=initialAngularMomentum;
    const double angularMomentumScale=std::max(
        initial.orbitalAngularMomentum.norm()
            +initial.firstDipole.norm()/std::abs(firstGyromagneticRatio)
            +initial.secondDipole.norm()/std::abs(secondGyromagneticRatio),
        1.0e-300);

    // EXACT s-STATE SPIN FLOW (audit 385, opt-in CREM_SPIN_S_STATE_EXACT=1;
    // NOT accurate as it stands -- see gExactSStateSpinFlow).  Below
    // |L| = hbar with the s-state
    // isotropy rule and the QR contact (audits 357, 378) the spin rates are
    // the common L.S part along L plus the Heisenberg partner part
    // omega_i = c_i m_j, c_i = -gamma_i (2/3) mu0 n_QR, i.e.
    // dS_i/dt = kappa S x S_i with kappa = c_1 gamma_2 = c_2 gamma_1: both
    // spins turn about S at kappa|S| and S is unchanged.  L.S and S1.S2
    // commute, so in the frame turning about J both are rotations about the
    // same fixed S and the whole flow is exact:
    //   S_i(t) = R_J(A|J| t) R_S((kappa - A)|S| t) S_i(0).
    // The step is then bounded only by what is left (external field, the
    // non-common orbital part -- assumed small, which audit 385 found false
    // for the splitting) and by pi of the common turn per step,
    // instead of 0.05 rad of the total rate (~773 substeps per half
    // checkpoint at 3s, audit 381).  The periapsis turns with R_J.
    static const bool legacyRotationForExact=
        std::getenv("CREM_SPIN_LEGACY_ROTATION")!=nullptr;
    const auto exactSState=[&](const Vec3& orbital) {
        return gExactSStateSpinFlow&&!legacyRotationForExact
            &&qrContactSpinRule()&&sStateIsotropyActive(orbital);
    };
    const auto partnerFermi=[&](const Vec3& orbital) {
        return (2.0/3.0)*mu0*quiggaRosnerContactDensity(semiMajorAxis,
                                                        orbital.norm())
            *sStateContactTorqueFactor();
    };
    // Rate that bounds the step: total rate, or for the exact s-state flow
    // the remainder plus the common turn scaled to pi per step.
    const auto boundingSpeed=[&](const OrbitAveragedBmtAngularVelocities& r,
            const Vec3& orbital,const Vec3& first,const Vec3& second,
            const Vec3& total) {
        const double plain=std::max(r.first.norm(),r.second.norm());
        const double orbitalNorm=orbital.norm();
        if(!exactSState(orbital)||!(orbitalNorm>0.0)) return plain;
        const Vec3 hat=orbital/orbitalNorm;
        const double fermi=partnerFermi(orbital);
        const Vec3 own1=r.first-second*(-firstGyromagneticRatio*fermi);
        const Vec3 own2=r.second-first*(-secondGyromagneticRatio*fermi);
        const double along=dot((own1+own2)*0.5,hat);
        const Vec3 common=hat*along;
        const Vec3 rest1=own1-common;
        const Vec3 rest2=own2-common;
        const double commonTurn=std::abs(along)*total.norm()/orbitalNorm;
        return std::max({rest1.norm(),rest2.norm(),
            commonTurn*maximumRotationPerSubstep/pi});
    };
    // Audit 658 (diagnostic): F_H after each stage of a substep.
    static const int substepTrace=std::getenv("CREM_DEBUG_H_SUBSTEP")
        ?std::atoi(std::getenv("CREM_DEBUG_H_SUBSTEP")):0;
    static int substepTraced=0;
    const auto traceFH=[&](const char* tag,const Vec3& Lv,const Vec3& d1,const Vec3& d2,
            const Vec3& peri,double extra) {
        if(substepTraced>=substepTrace) return;
        auto r=secularRatesWithSStateRule(semiMajorAxis,Lv,d1,d2,reducedMass,
            result.state.zeroPointPhase,peri);
        applyContactAboveHbar(r,semiMajorAxis,Lv,d1,d2,reducedMass);
        applyBornInverseCube(r,Lv);
        applyRuleDipoleTensor(r,semiMajorAxis,Lv,d1,d2);
        const auto h=hydrogenTransportEnergy(r,semiMajorAxis,Lv,d1,d2);
        if(!h.valid) return;
        std::fprintf(stderr,"H_SUB %s FH %.15e k %d x %.6e\n",tag,
            h.fineStructure+h.hyperfine+h.zeeman+dot(secularLarmorAngularVelocity(),Lv),h.k,extra);
    };
    double advanced=0.0;
    while(advanced<elapsedTime&&result.substeps<maximumSubsteps) {
        traceFH("start",result.state.orbitalAngularMomentum,result.state.firstDipole,
            result.state.secondDipole,result.state.periapsisDirection,0.0);
        const double remaining=elapsedTime-advanced;
        OrbitAveragedBmtAngularVelocities startRates=
            secularRatesWithSStateRule(
                semiMajorAxis,result.state.orbitalAngularMomentum,
                result.state.firstDipole,result.state.secondDipole,
                reducedMass,result.state.zeroPointPhase,
                result.state.periapsisDirection);
        if(!startRates.valid) return result;
        applyContactAboveHbar(startRates,semiMajorAxis,
            result.state.orbitalAngularMomentum,result.state.firstDipole,
            result.state.secondDipole,reducedMass);
        applyBornInverseCube(startRates,result.state.orbitalAngularMomentum);
        applyRuleDipoleTensor(startRates,semiMajorAxis,
            result.state.orbitalAngularMomentum,result.state.firstDipole,
            result.state.secondDipole);
        applyAdiabaticHyperfine(startRates,semiMajorAxis,
            result.state.orbitalAngularMomentum,result.state.firstDipole,
            result.state.secondDipole);
        applyPositroniumSpinRule(startRates,semiMajorAxis,
            result.state.orbitalAngularMomentum,result.state.firstDipole,
            result.state.secondDipole);
        applySingletSpinTransport(startRates);
        Vec3 baseFirstExternal=startRates.firstExternal;
        Vec3 baseSecondExternal=startRates.secondExternal;
        applyPositroniumFieldRules(startRates,semiMajorAxis,
            result.state.orbitalAngularMomentum,result.state.firstDipole,
            result.state.secondDipole);
        const double startSpeed=boundingSpeed(startRates,
            result.state.orbitalAngularMomentum,result.state.firstDipole,
            result.state.secondDipole,transportedAngularMomentum);
        // With the external sector split off (503, 538) the midpoint check
        // below sees the internal rate alone, which can exceed the total
        // |internal + external| that bounded dt when the two partly cancel;
        // the retry then halved dt after Strang's first external half and the
        // substep fell back to first order (audit 538: o-Ps 1S at 1 T).  The
        // bound uses |internal| + |external| of each spin instead.
        double boundSpeed=startSpeed;
        if(gExternalMagneticField.norm()>0.0)
            boundSpeed=std::max({boundSpeed,
                (startRates.first-startRates.firstExternal).norm()
                    +startRates.firstExternal.norm(),
                (startRates.second-startRates.secondExternal).norm()
                    +startRates.secondExternal.norm()});
        double dt=remaining;
        if(boundSpeed>0.0)
            dt=std::min(dt,maximumRotationPerSubstep/boundSpeed);
        if(!(dt>0.0)||!std::isfinite(dt)) return result;
        // EXTERNAL-FIELD SPLITTING (audit 503).  In a uniform external field
        // the transport below (J moved by the external torque at the
        // midpoint, spins rotated by their own rules, L = J - S) let |L|
        // absorb the mismatch: -2.6 % in 0.2 ns at 10 T, +32 % with the
        // Larmor term of 499.  The external part is now taken out of the
        // rates, the internal transport conserves J exactly, and the external
        // rotation -- spins by their external rates, the orbit (L and the
        // periapsis) rigidly by omega_L -- is applied after it as an exact
        // rotation (first-order splitting between the two sectors).  Under
        // the singlet transport (both spins at the MEAN rate) the external
        // part is the mean external rate for both, so the lock is kept.
        const bool splitExternal=gExternalMagneticField.norm()>0.0;
        // STRANG SPLITTING (audit 538; CREM_SPLIT_LIE=1 restores the first-
        // order splitting of 503).  The internal midpoint used to be evaluated
        // in a state the external rotation had not yet reached, which made the
        // scheme first order: in Ps 1S at 1 T the o-Ps m = 0 mixing came out
        // 2.5x too large at the default angle bound.  Now the spins (and the
        // orbit by omega_L) turn by the external rates for dt/2, the internal
        // step runs from there with its rates re-evaluated, and the second
        // external half follows -- second order.
        static const bool lieSplit=std::getenv("CREM_SPLIT_LIE")!=nullptr;
        const bool strang=splitExternal&&!lieSplit;
        double externalDone=0.0;   // external rotation already applied in this substep
        // The external rotation, sub-cycled when the Ps field rules make the
        // external rates depend on the moments (audit 541: at 3 T one frozen
        // half step lost 17 % of the survival); the rule is cheap, the orbit
        // average is not, so only this sector is refined (midpoint per cycle).
        const auto rotateExternal=[&](Vec3& d1,Vec3& d2,const Vec3& base1,
                const Vec3& base2,const Vec3& frozen1,const Vec3& frozen2,
                const Vec3& orbital,double span) {
            Vec3 probe1,probe2;
            if(!(span>0.0)) return;
            if(!positroniumFieldRuleExternal(base1,base2,semiMajorAxis,orbital,
                   d1,d2,probe1,probe2)) {
                d1=rotateDipoleByAngularVelocity(d1,frozen1,span);
                d2=rotateDipoleByAngularVelocity(d2,frozen2,span);
                return;
            }
            const int cycles=16; const double h=span/cycles;
            for(int k=0;k<cycles;++k) {
                Vec3 r1,r2,h1,h2;
                if(!positroniumFieldRuleExternal(base1,base2,semiMajorAxis,
                       orbital,d1,d2,r1,r2)) { r1=frozen1; r2=frozen2; }
                h1=rotateDipoleByAngularVelocity(d1,r1,0.5*h);
                h2=rotateDipoleByAngularVelocity(d2,r2,0.5*h);
                if(!positroniumFieldRuleExternal(base1,base2,semiMajorAxis,
                       orbital,h1,h2,r1,r2)) { r1=frozen1; r2=frozen2; }
                d1=rotateDipoleByAngularVelocity(d1,r1,h);
                d2=rotateDipoleByAngularVelocity(d2,r2,h);
            }
        };
        if(strang) {
            externalDone=0.5*dt;
            const Vec3 firstExt=gSingletSpinTransport
                ?(startRates.firstExternal+startRates.secondExternal)*0.5
                :startRates.firstExternal;
            const Vec3 secondExt=gSingletSpinTransport
                ?firstExt:startRates.secondExternal;
            const Vec3 larmorHalf=secularLarmorAngularVelocity();
            rotateExternal(result.state.firstDipole,result.state.secondDipole,
                baseFirstExternal,baseSecondExternal,firstExt,secondExt,
                result.state.orbitalAngularMomentum,0.5*dt);
            if(larmorHalf.norm()>0.0) {
                result.state.orbitalAngularMomentum=
                    rotateDipoleByAngularVelocity(
                        result.state.orbitalAngularMomentum,larmorHalf,0.5*dt);
                result.state.periapsisDirection=orbitPlaneDirection(
                    result.state.orbitalAngularMomentum,
                    rotateDipoleByAngularVelocity(
                        result.state.periapsisDirection,larmorHalf,0.5*dt));
                if(!(result.state.periapsisDirection.norm()>0.0))
                    return result;
            }
            transportedAngularMomentum=result.state.orbitalAngularMomentum
                +spinTotal(result.state.firstDipole,result.state.secondDipole);
            traceFH("ext1",result.state.orbitalAngularMomentum,result.state.firstDipole,
                result.state.secondDipole,result.state.periapsisDirection,0.5*dt);
            startRates=secularRatesWithSStateRule(
                semiMajorAxis,result.state.orbitalAngularMomentum,
                result.state.firstDipole,result.state.secondDipole,
                reducedMass,result.state.zeroPointPhase,
                result.state.periapsisDirection);
            if(!startRates.valid) return result;
            applyContactAboveHbar(startRates,semiMajorAxis,
                result.state.orbitalAngularMomentum,result.state.firstDipole,
                result.state.secondDipole,reducedMass);
            applyBornInverseCube(startRates,result.state.orbitalAngularMomentum);
            applyRuleDipoleTensor(startRates,semiMajorAxis,
                result.state.orbitalAngularMomentum,result.state.firstDipole,
                result.state.secondDipole);
            applyAdiabaticHyperfine(startRates,semiMajorAxis,
                result.state.orbitalAngularMomentum,result.state.firstDipole,
                result.state.secondDipole);
            applyPositroniumSpinRule(startRates,semiMajorAxis,
                result.state.orbitalAngularMomentum,result.state.firstDipole,
                result.state.secondDipole);
            applySingletSpinTransport(startRates);
            baseFirstExternal=startRates.firstExternal;
            baseSecondExternal=startRates.secondExternal;
            applyPositroniumFieldRules(startRates,semiMajorAxis,
                result.state.orbitalAngularMomentum,result.state.firstDipole,
                result.state.secondDipole);
        }
        const auto stripExternal=[&](OrbitAveragedBmtAngularVelocities& r) {
            if(!splitExternal) return;
            if(gSingletSpinTransport) {
                const Vec3 mean=(r.firstExternal+r.secondExternal)*0.5;
                r.firstExternal=mean;
                r.secondExternal=mean;
            }
            r.first=r.first-r.firstExternal;
            r.second=r.second-r.secondExternal;
            r.firstExternal={};
            r.secondExternal={};
        };
        stripExternal(startRates);

        // Explicit midpoint in the slowly changing precession field, with
        // exact rotations for both the predictor and the accepted update.
        // If the midpoint field rises sharply, shrink and retry before
        // accepting so the angle bound remains a real bound, not an estimate.
        const auto externalTorque=[&](
                const OrbitAveragedBmtAngularVelocities& rates,
                const Vec3& first,const Vec3& second) {
            return cross(rates.firstExternal,first)/firstGyromagneticRatio
                +cross(rates.secondExternal,second)/secondGyromagneticRatio;
        };
        // Audit 499 (exact form since audit 503): the orbit -- L and the
        // periapsis -- turns rigidly about B at omega_L, applied as an exact
        // rotation per substep (a torque in the midpoint update walked |L|
        // over the 1e3 radians of a 10 T run and closed the channel).
        const Vec3 larmor=secularLarmorAngularVelocity();
        const Vec3 startExternalTorque=
            externalTorque(startRates,result.state.firstDipole,
                            result.state.secondDipole)
            +(hamiltonianH?externalOrbitReactionTorque(semiMajorAxis,
                result.state.orbitalAngularMomentum,result.state.firstDipole,
                result.state.secondDipole,reducedMass,result.state.zeroPointPhase,
                result.state.periapsisDirection):Vec3{});   // 658 (2)
        Vec3 firstMid,secondMid,orbitalMid,midpointAngularMomentum;
        Vec3 midpointFirstExternal,midpointSecondExternal;
        Vec3 baseMidFirstExternal,baseMidSecondExternal;
        Vec3 periapsisMidpoint;
        OrbitAveragedBmtAngularVelocities midpointRates;
        for(int retry=0;retry<24;++retry) {
            firstMid=rotateDipoleByAngularVelocity(
                result.state.firstDipole,startRates.first,0.5*dt);
            secondMid=rotateDipoleByAngularVelocity(
                result.state.secondDipole,startRates.second,0.5*dt);
            midpointAngularMomentum=transportedAngularMomentum
                +startExternalTorque*(0.5*dt);
            orbitalMid=midpointAngularMomentum-spinTotal(firstMid,secondMid);
            Vec3 periapsisMid=transportOrbitPlaneDirection(
                result.state.periapsisDirection,
                result.state.orbitalAngularMomentum,orbitalMid);

            periapsisMidpoint=periapsisMid;
            midpointRates=secularRatesWithSStateRule(
                semiMajorAxis,orbitalMid,firstMid,secondMid,reducedMass,
                result.state.zeroPointPhase
                    +startRates.averagedOrbitalFrequency*(0.5*dt),
                periapsisMid);
            if(!midpointRates.valid) return result;
            applyContactAboveHbar(midpointRates,semiMajorAxis,orbitalMid,
                firstMid,secondMid,reducedMass);
            applyBornInverseCube(midpointRates,orbitalMid);
            applyRuleDipoleTensor(midpointRates,semiMajorAxis,orbitalMid,
                firstMid,secondMid);
            applyAdiabaticHyperfine(midpointRates,semiMajorAxis,orbitalMid,
                firstMid,secondMid);
            applyPositroniumSpinRule(midpointRates,semiMajorAxis,orbitalMid,
                firstMid,secondMid);
            applySingletSpinTransport(midpointRates);
            baseMidFirstExternal=midpointRates.firstExternal;
            baseMidSecondExternal=midpointRates.secondExternal;
            applyPositroniumFieldRules(midpointRates,semiMajorAxis,orbitalMid,
                firstMid,secondMid);
            midpointFirstExternal=gSingletSpinTransport
                ?(midpointRates.firstExternal+midpointRates.secondExternal)*0.5
                :midpointRates.firstExternal;
            midpointSecondExternal=gSingletSpinTransport
                ?midpointFirstExternal:midpointRates.secondExternal;
            stripExternal(midpointRates);
            const double midpointAngle=dt*boundingSpeed(midpointRates,
                orbitalMid,firstMid,secondMid,midpointAngularMomentum);
            if(midpointAngle<=1.05*maximumRotationPerSubstep) break;
            dt*=0.5;
            if(retry==23||!(dt>0.0)) return result;
        }

        const Vec3 firstBefore=result.state.firstDipole;
        const Vec3 secondBefore=result.state.secondDipole;
        // EXACT L.S PART (audit 358; CREM_SPIN_LEGACY_ROTATION=1 restores the
        // plain midpoint rotation).  Rotating each spin about its own rate
        // while L follows as J - S turns S about L_mid rather than about J,
        // and for the L.S-type part -- rate parallel to L, common to both
        // spins -- that walks |L| systematically, ~ theta^3 per substep
        // (0.02-0.04 hbar/ns at n = 1, e = 0.87 with theta = 0.05; audit 357).
        // That part has an exact solution.  With dS_i/dt = A L x S_i and
        // L = J - S (S = S1 + S2), the TOTAL spin and L precess about J at
        // rate A|J| with |L| fixed; each spin separately also carries
        // -A S x S_i.  In the frame turning about J at A|J|, L and S are fixed
        // and each spin precesses about S at -A|S|, so exactly
        //   S_i(t) = R_J(A|J| t) R_S(-A|S| t) S_i(0).
        // (Turning each spin about J alone -- the first version of this
        // block -- drops -A S x S_i and moved the validation's para libration
        // from cos 0.799 to 0.476; audit 358.)  The common rate along L_mid,
        // omega_c = Lhat (Lhat . (omega1+omega2)/2), A = |omega_c| / |L_mid|,
        // is applied this way, and only the remainder delta_i = omega_i -
        // omega_c is rotated per spin, half before and half after (Strang).
        static const bool legacySpinRotation=
            std::getenv("CREM_SPIN_LEGACY_ROTATION")!=nullptr;
        Vec3 firstAfter,secondAfter;
        const double orbitalMidNorm=orbitalMid.norm();
        const double totalNorm=transportedAngularMomentum.norm();
        if(legacySpinRotation||!(orbitalMidNorm>0.0)||!(totalNorm>0.0)) {
            firstAfter=rotateDipoleByAngularVelocity(
                firstBefore,midpointRates.first,dt);
            secondAfter=rotateDipoleByAngularVelocity(
                secondBefore,midpointRates.second,dt);
        } else {
            const Vec3 orbitalHat=orbitalMid/orbitalMidNorm;
            // Audit 385: in the exact s-state flow the Heisenberg partner
            // part is taken out first (it has a component along L, which
            // must not enter the common L.S rate) and joins the turn about S.
            Vec3 firstRates=midpointRates.first, secondRates=midpointRates.second;
            double heisenberg=0.0;
            if(exactSState(orbitalMid)) {
                const double fermi=partnerFermi(orbitalMid);
                firstRates-=secondMid*(-firstGyromagneticRatio*fermi);
                secondRates-=firstMid*(-secondGyromagneticRatio*fermi);
                heisenberg=-firstGyromagneticRatio*fermi
                    *secondGyromagneticRatio;
            }
            const double commonAlong=
                dot((firstRates+secondRates)*0.5,orbitalHat);
            const Vec3 commonRate=orbitalHat*commonAlong;
            const Vec3 firstRest=firstRates-commonRate;
            const Vec3 secondRest=secondRates-commonRate;
            const Vec3 totalHat=transportedAngularMomentum/totalNorm;
            const Vec3 exactRate=totalHat*(commonAlong*totalNorm/orbitalMidNorm);
            firstAfter=rotateDipoleByAngularVelocity(firstBefore,firstRest,0.5*dt);
            secondAfter=rotateDipoleByAngularVelocity(secondBefore,secondRest,0.5*dt);
            // About the total spin at -A|S| (the rate vector is -A S) ...
            const Vec3 spinNow=spinTotal(firstAfter,secondAfter);
            const Vec3 relativeRate=
                spinNow*(-commonAlong/orbitalMidNorm+heisenberg);
            firstAfter=rotateDipoleByAngularVelocity(firstAfter,relativeRate,dt);
            secondAfter=rotateDipoleByAngularVelocity(secondAfter,relativeRate,dt);
            // ... then about J at A|J|.
            firstAfter=rotateDipoleByAngularVelocity(firstAfter,exactRate,dt);
            secondAfter=rotateDipoleByAngularVelocity(secondAfter,exactRate,dt);
            firstAfter=rotateDipoleByAngularVelocity(firstAfter,firstRest,0.5*dt);
            secondAfter=rotateDipoleByAngularVelocity(secondAfter,secondRest,0.5*dt);
        }
        if(!isFinite(firstAfter)||!isFinite(secondAfter)) return result;
        const Vec3 midpointExternalTorque=
            externalTorque(midpointRates,firstMid,secondMid)
            +(hamiltonianH?externalOrbitReactionTorque(semiMajorAxis,
                orbitalMid,firstMid,secondMid,reducedMass,
                result.state.zeroPointPhase
                    +startRates.averagedOrbitalFrequency*(0.5*dt),
                periapsisMidpoint):Vec3{});   // 658 (2)
        Vec3 angularMomentumAfter=
            transportedAngularMomentum+midpointExternalTorque*dt;
        // |L| ON ITS CONSTRAINT (audit 634; CREM_SPIN_LEGACY_L_NORM=1 restores
        // the free remainder).  The per-spin remainder rotation leaves
        // |J - S| off |L| by O(theta^3) per substep (audit 633: -1.8e-10 hbar
        // per orbit in Ps 2P at 0.05 rad), while the exact flow keeps |L|
        // (dL/dt is perpendicular to L for any H(L, S_i)).  Both spins are
        // turned together about J^ x S^ until |J - S| is |L| before the
        // substep: J and each |S_i| stay exact, the turn is O(theta^3).
        static const bool legacyLNorm=
            std::getenv("CREM_SPIN_LEGACY_L_NORM")!=nullptr;
        if(!legacyLNorm&&!legacySpinRotation) {
            const double targetL=result.state.orbitalAngularMomentum.norm();
            const Vec3 spinAfterTotal=spinTotal(firstAfter,secondAfter);
            const double Jn=angularMomentumAfter.norm(), Sn=spinAfterTotal.norm();
            // Audit 642: with the spins (anti)parallel to zero total, S ~ 0
            // to round-off, |J - S| = |L| holds by itself and J^ x S^ and both
            // cosines are noise -- the turn was an arbitrary rigid rotation of
            // the pair (hydrogen with antiparallel e / p spins left its j
            // basin, 641).  The constraint acts only on a resolved S.
            if(Jn>0.0&&Sn>1.0e-6*hbar&&targetL>0.0) {
                const double cosNow=std::clamp(dot(angularMomentumAfter,spinAfterTotal)
                    /(Jn*Sn),-1.0,1.0);
                const double cosTarget=(Jn*Jn+Sn*Sn-targetL*targetL)/(2.0*Jn*Sn);
                const Vec3 axis=cross(angularMomentumAfter,spinAfterTotal);
                const double axisNorm=axis.norm();
                if(std::abs(cosTarget)<=1.0&&axisNorm>1.0e-300*Jn*Sn) {
                    const double turn=std::acos(cosTarget)-std::acos(cosNow);
                    const Vec3 rotation=axis*(turn/axisNorm);
                    firstAfter=rotateDipoleByAngularVelocity(firstAfter,rotation,1.0);
                    secondAfter=rotateDipoleByAngularVelocity(secondAfter,rotation,1.0);
                }
            }
        }
        Vec3 orbitalAfter=
            angularMomentumAfter-spinTotal(firstAfter,secondAfter);
        if(!isFinite(orbitalAfter)||!(orbitalAfter.norm()>1.0e-300))
            return result;
        Vec3 periapsisAfter=transportOrbitPlaneDirection(
            result.state.periapsisDirection,
            result.state.orbitalAngularMomentum,orbitalAfter);
        // Audit 385: with the exact s-state flow L turns about J by up to pi
        // per step, where the shortest-arc transport above is not the motion;
        // the periapsis turns with L about J instead.
        if(exactSState(orbitalMid)&&orbitalMid.norm()>0.0
           &&transportedAngularMomentum.norm()>0.0) {
            const Vec3 hat=orbitalMid/orbitalMid.norm();
            const double fermi=partnerFermi(orbitalMid);
            const double along=dot(
                (midpointRates.first-secondMid*(-firstGyromagneticRatio*fermi)
                 +midpointRates.second-firstMid*(-secondGyromagneticRatio*fermi))
                *0.5,hat);
            const Vec3 turn=transportedAngularMomentum
                *(along/orbitalMid.norm());
            periapsisAfter=orbitPlaneDirection(orbitalAfter,
                rotateDipoleByAngularVelocity(
                    result.state.periapsisDirection,turn,dt));
        }
        if(!(periapsisAfter.norm()>0.0)) return result;

        // In-plane apsidal precession, evaluated once per substep at the
        // midpoint state and applied as a rotation about the new normal.  It
        // does not bound the substep: the rotation is exact for a constant
        // rate, and the spin rates above depend on the apsidal direction by
        // at most 0.3% (audit section 76d), so a large apsidal angle per
        // substep does not degrade the spin transport.
        // CREM_NO_APSIDAL_PRECESSION restores the pure parallel transport.
        static const bool apsidalPrecession=
            std::getenv("CREM_NO_APSIDAL_PRECESSION")==nullptr;
        if(apsidalPrecession) {
            const OrbitAveragedApsidalRate apsidal=orbitAveragedApsidalRate(
                semiMajorAxis,orbitalMid,firstMid,secondMid,reducedMass,
                periapsisMidpoint);
            if(!apsidal.valid) return result;
            const Vec3 normalAfter=orbitalAfter/orbitalAfter.norm();
            const double apsidalAngle=apsidal.total()*dt;
            periapsisAfter=orbitPlaneDirection(orbitalAfter,
                rotateDipoleByAngularVelocity(periapsisAfter,
                    normalAfter*apsidal.total(),dt));
            if(!(periapsisAfter.norm()>0.0)) return result;
            result.apsidalAngle+=apsidalAngle;
        }

        // CREM_DEBUG_ALIGN: the mutual angle obeys
        // d(mu1.mu2)/dt = (omega1-omega2).(mu1 x mu2), so an exactly collinear
        // pair is a FIXED POINT of the transport whichever way it is collinear.
        // What separates para from ortho is therefore not which torque acts but
        // whether that fixed point is stable, and the quantity that decides it
        // is the rate DIFFERENCE.  Printed against the rates themselves so a
        // difference that is merely small can be told from one that vanishes.
        if(std::getenv("CREM_DEBUG_ALIGN")) {
            // The value is the sample COUNT: six is enough to see the
            // departure start, but telling a bounded libration from a
            // one-way drift needs the whole trajectory.
            static const int alignLimit=
                std::max(1,std::atoi(std::getenv("CREM_DEBUG_ALIGN")));
            static int alignSamples=0;
            if(alignSamples++<alignLimit) {
                const Vec3 rateDifference=
                    midpointRates.first-midpointRates.second;
                const Vec3 momentCross=cross(firstBefore,secondBefore);
                const double firstNorm=firstBefore.norm();
                const double secondNorm=secondBefore.norm();
                std::cerr<<"ALIGN cos="
                    <<dot(firstBefore,secondBefore)
                        /std::max(firstNorm*secondNorm,1.0e-300)
                    <<" |w1|="<<midpointRates.first.norm()
                    <<" |w2|="<<midpointRates.second.norm()
                    <<" |w1-w2|="<<rateDifference.norm()
                    <<" rel="<<rateDifference.norm()
                        /std::max(midpointRates.first.norm(),1.0e-300)
                    <<" |mu1xmu2|/mumu="<<momentCross.norm()
                        /std::max(firstNorm*secondNorm,1.0e-300)
                    <<" dcos/dt="<<dot(rateDifference,momentCross)
                        /std::max(firstNorm*secondNorm,1.0e-300)
                    // (mu1+mu2).Lhat is the classical stand-in for the
                    // antisymmetric spin-orbit operator (S1-S2).L, the only
                    // term that can mix singlet with triplet at all.  Printed
                    // normalized by one moment, so para starts at 2 and ortho
                    // sits at 0, and any departure is the libration moving it.
                    <<" mL="<<dot(firstBefore+secondBefore,
                        orbitalAfter/std::max(orbitalAfter.norm(),1.0e-300))
                        /std::max(firstNorm,1.0e-300)
                    // mL is a PROJECTION, so it moves when Lhat turns as well
                    // as when the moments do.  |m| separates the two: the sum
                    // of the moments is what the channel weight reads, and it
                    // cannot jump when only the axis has rotated.  Lhat is
                    // printed with it so a sign change can be attributed.
                    <<" m="<<(firstBefore+secondBefore).norm()
                        /std::max(firstNorm,1.0e-300)
                    <<" Lhat="<<orbitalAfter.x/std::max(orbitalAfter.norm(),1.0e-300)
                    <<","<<orbitalAfter.y/std::max(orbitalAfter.norm(),1.0e-300)
                    <<","<<orbitalAfter.z/std::max(orbitalAfter.norm(),1.0e-300)
                    <<'\n';
            }
        }
        // CREM_DEBUG_SPINPAIR: the two moments and the orbital vector in full,
        // so the libration of the mutual angle can be integrated as an ACTION
        // (audit 129).  For two spins of fixed length the canonical pair is
        // (s cos theta, psi) with psi the relative azimuth about the total
        // spin, so the action needs both -- the angle alone, which
        // CREM_DEBUG_ALIGN prints, cannot give it.
        if(std::getenv("CREM_DEBUG_SPINPAIR")) {
            static const int spinPairLimit=
                std::max(1,std::atoi(std::getenv("CREM_DEBUG_SPINPAIR")));
            static int spinPairSamples=0;
            if(spinPairSamples++<spinPairLimit)
                std::cerr<<"SPINPAIR dt="<<dt
                    <<" mu1="<<firstBefore.x<<","<<firstBefore.y<<","
                    <<firstBefore.z
                    <<" mu2="<<secondBefore.x<<","<<secondBefore.y<<","
                    <<secondBefore.z
                    <<" L="<<orbitalAfter.x<<","<<orbitalAfter.y<<","
                    <<orbitalAfter.z
                    <<" ratio1="<<firstGyromagneticRatio
                    <<" ratio2="<<secondGyromagneticRatio<<'\n';
        }
        // CREM_DEBUG_PROJECTION: is the projection of a moment on the axis it
        // precesses about -- the net field the PARTNER produces, as the
        // orbit-averaged BMT rate sees it -- quantized (audit 114)?  The
        // projection on that axis is what a Thomas-BMT rotation leaves
        // invariant, so this trace is also the adiabatic invariant's own
        // history.  Lhat is printed beside it because the axis is not the
        // orbital normal in general.
        if(std::getenv("CREM_DEBUG_PROJECTION")) {
            static const int projectionLimit=
                std::max(1,std::atoi(std::getenv("CREM_DEBUG_PROJECTION")));
            static int projectionSamples=0;
            if(projectionSamples++<projectionLimit) {
                const auto projection=[](const Vec3& moment,const Vec3& axis) {
                    const double scale=moment.norm()*axis.norm();
                    return scale>0.0?dot(moment,axis)/scale:0.0;
                };
                const Vec3 pairSpin=spinTotal(firstBefore,secondBefore);
                const double firstLength=firstBefore.norm();
                const double secondLength=secondBefore.norm();
                const double coherent=(firstBefore+secondBefore).norm()
                    /std::max(firstLength+secondLength,1.0e-300);
                std::cerr<<"PROJ dt="<<dt
                    <<" cos12="<<dot(firstBefore,secondBefore)
                        /std::max(firstLength*secondLength,1.0e-300)
                    <<" S1_hbar="<<(firstBefore
                        /firstGyromagneticRatio).norm()/hbar
                    <<" Spair_hbar="<<pairSpin.norm()/hbar
                    <<" identity="<<coherent*coherent
                        +pairSpin.squaredNorm()/(hbar*hbar)
                    <<" L_hbar="<<orbitalAfter.norm()/hbar
                    <<" cos1w="<<projection(firstBefore,
                        midpointRates.first)
                    <<" cos2w="<<projection(secondBefore,midpointRates.second)
                    <<" cos1L="<<projection(firstBefore,orbitalAfter)
                    <<" cos2L="<<projection(secondBefore,orbitalAfter)
                    <<" |w1|="<<midpointRates.first.norm()
                    <<" |w2|="<<midpointRates.second.norm()
                    <<" mu1/mu="<<firstBefore.norm()/firstMagneticMoment
                    <<" S1w_hbar="<<0.5*projection(firstBefore,
                        midpointRates.first)
                    <<'\n';
            }
        }
        result.state.firstDipole=firstAfter;
        result.state.secondDipole=secondAfter;
        result.state.orbitalAngularMomentum=orbitalAfter;
        result.state.periapsisDirection=periapsisAfter;
        // Midpoint rate, matching how the rotations themselves are accepted.
        result.state.zeroPointPhase+=
            midpointRates.averagedOrbitalFrequency*dt;
        transportedAngularMomentum=angularMomentumAfter;
        traceFH("int",result.state.orbitalAngularMomentum,result.state.firstDipole,
            result.state.secondDipole,result.state.periapsisDirection,dt);
        if(splitExternal) {
            // the rest of the substep's external rotation (dt/2 after Strang's
            // first half, or all of dt; if a retry shrank dt, what is left)
            const double dtExternal=std::max(0.0,dt-externalDone);
            rotateExternal(result.state.firstDipole,result.state.secondDipole,
                baseMidFirstExternal,baseMidSecondExternal,
                midpointFirstExternal,midpointSecondExternal,
                result.state.orbitalAngularMomentum,dtExternal);
            if(larmor.norm()>0.0) {
                result.state.orbitalAngularMomentum=
                    rotateDipoleByAngularVelocity(
                        result.state.orbitalAngularMomentum,larmor,dtExternal);
                result.state.periapsisDirection=orbitPlaneDirection(
                    result.state.orbitalAngularMomentum,
                    rotateDipoleByAngularVelocity(
                        result.state.periapsisDirection,larmor,dtExternal));
                if(!(result.state.periapsisDirection.norm()>0.0))
                    return result;
            }
            transportedAngularMomentum=result.state.orbitalAngularMomentum
                +spinTotal(result.state.firstDipole,result.state.secondDipole);
            traceFH("ext2",result.state.orbitalAngularMomentum,result.state.firstDipole,
                result.state.secondDipole,result.state.periapsisDirection,dtExternal);
        }
        if(substepTraced<substepTrace) ++substepTraced;
        result.maximumSubstepAngle=std::max(result.maximumSubstepAngle,
            dt*boundingSpeed(midpointRates,orbitalMid,firstMid,secondMid,
                             midpointAngularMomentum));
        advanced+=dt;
        ++result.substeps;
        if(elapsedTime-advanced
           <=16.0*std::numeric_limits<double>::epsilon()*elapsedTime) {
            advanced=elapsedTime;
        }
        if(gSpinSubstepTrace) gSpinSubstepTrace(advanced,result.state);   // audit 695
    }

    const Vec3 finalAngularMomentum=result.state.orbitalAngularMomentum
        +spinTotal(result.state.firstDipole,result.state.secondDipole);
    result.relativeAngularMomentumResidual=
        (finalAngularMomentum-transportedAngularMomentum).norm()
        /angularMomentumScale;
    result.externalAngularMomentumTransfer=
        transportedAngularMomentum-initialAngularMomentum;
    result.completed=advanced>=elapsedTime
        &&std::isfinite(result.relativeAngularMomentumResidual)
        &&result.maximumSubstepAngle
            <=1.051*maximumRotationPerSubstep;
    return result;
}
