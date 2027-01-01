#pragma once

// The particle pair the engine is configured to simulate: the role-scoped
// globals every force law reads (firstMass/firstCharge/... for "first",
// mirrored for "second", never "electron"/"positron" -- see the comment
// on activePair below for why), the pair-level Coulomb/dipole/reduced-mass
// quantities derived from them, and applyPair/applyPairFromOption, which is
// how --pair changes any of it at startup.
//
// Self-contained and order-independent.  It names what it needs through a
// using-directive on positronium::parameters -- the same one crem_interactions.cpp
// carries, and the readable choice here because nearly every line below
// reaches into that namespace -- rather than reopening namespace positronium.
// That distinction matters: the header is still textually included inside
// crem_interactions.cpp's anonymous namespace, where reopening a named namespace
// would create {anonymous}::positronium and hide the real one from every
// later lookup.
//
// Every global below is `inline`, so including this header from more than one
// translation unit gives the linker one definition rather than several.

#include "particle_species.hpp"
#include "physical_constants.hpp"
#include "vector3.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

using positronium::objects::Vec3;
using namespace positronium::parameters;

// The two ROLES the dynamics integrates, as opposed to the species that fill
// them.  Every force law below refers to "first" and "second"; which particles
// those are is decided here and nowhere else.  Naming them electron/positron
// was accurate only for the default pair and actively misleading for any
// other, since the state fields are role slots, not species.
//
// These are variables, not constants, because --pair chooses the pair at
// startup.  Dropping constexpr costs nothing measurable: on a 30-event beam
// run it moved the wall clock by 0.07%, inside the 0.6% spread between
// repeats, because the inner loop is dominated by the retarded-history search
// and the field solver rather than by folding these scalars.  They are
// constant-initialized to the default pair, so a run that never passes --pair
// is bit-identical to the old build.
inline ParticlePair activePair=defaultPair;
inline ParticleSpecies firstSpecies=activePair.first;
inline ParticleSpecies secondSpecies=activePair.second;
inline double firstMass=firstSpecies.mass;
inline double secondMass=secondSpecies.mass;
inline double firstCharge=firstSpecies.charge;
inline double secondCharge=secondSpecies.charge;
inline double firstGFactor=firstSpecies.gFactor;
inline double secondGFactor=secondSpecies.gFactor;

// Gyromagnetic ratio relating the intrinsic moment to the intrinsic spin,
// mu = gamma S with gamma = g q / (2 m).  The g belongs here and was missing
// from four call sites that wrote q/(2m) instead.
//
// The model carries |mu| = (g/2) * magneton, so the correct ratio returns
// S = hbar/2 exactly, as a spin-1/2 particle must.  Dropping g returned
// 1.00116 hbar, i.e. the reported intrinsic angular momentum was inflated by
// g = 2.0023, and the dipole's response to a radiation-reaction torque,
// d(mu) = gamma tau dt, was weaker by the same factor.
inline double gyromagneticRatio(double charge,double mass,double gFactor) {
    return gFactor*charge/(2.0*mass);
}
inline double firstGyromagneticRatioOf() {
    return gyromagneticRatio(firstCharge,firstMass,firstGFactor);
}
inline double secondGyromagneticRatioOf() {
    return gyromagneticRatio(secondCharge,secondMass,secondGFactor);
}
// Magnitudes differ between roles for every pair except a particle and its
// own antiparticle: the proton carries 1.41e-26 J/T against the electron's
// 9.28e-24, four hundred times smaller.  Code that reached for one role's
// moment while dressing the other was correct only by that accident.
inline double firstMagneticMoment=magneticMoment(firstSpecies);
inline double secondMagneticMoment=magneticMoment(secondSpecies);

// Pair-level quantities.  These three replace the e^2 that used to be written
// out wherever two charges met, and they are NOT interchangeable:
//
//   pairChargeProduct   q1 q2, SIGNED.  Negative for an attracting pair, which
//                       is the only case with bound states.  Belongs in the
//                       Coulomb potential and force, where the sign is the
//                       physics.
//   pairCoulombStrength k|q1 q2|, a magnitude.  Belongs in the Kepler
//                       relations (period, semi-major axis, attraction
//                       parameter), which presuppose attraction.
//   pairDipoleCharge    the effective charge of the pair's electric dipole.
//                       With the centre of mass at rest, m1 r1 + m2 r2 = 0, so
//                       d = q1 r1 + q2 r2 = [(q1 m2 - q2 m1)/(m1+m2)] r.  For
//                       e+e- that collapses to -e and |d| = e|r|, which is why
//                       the old code could write e and be right; for a pair
//                       with unequal masses it does not.
inline double pairChargeProduct=firstCharge*secondCharge;
inline double pairCoulombStrength=coulomb*magnitude(pairChargeProduct);
inline double pairDipoleCharge=
    (firstCharge*secondMass-secondCharge*firstMass)/(firstMass+secondMass);
inline double pairReducedMass=firstMass*secondMass/(firstMass+secondMass);

// Point every role constant at a different pair.  Called once, from argument
// parsing, before anything integrates.
//
// The two conditions below used to be static_asserts on the hard-coded pair.
// As runtime checks they are worth strictly more: they now guard a value the
// USER supplies rather than one a developer edited into the header, and they
// are the reason --pair cannot be used to ask for a system this model has no
// business integrating.  A repelling pair has no bound states at all, so
// every experiment built around capture and inspiral would be meaningless
// rather than merely inaccurate.
inline void applyPair(const ParticlePair& pair) {
    if(!isAttracting(pair))
        throw std::invalid_argument(std::string("pair ")+pair.first.name+"+"
            +pair.second.name+" repels; it has no bound states");
    if(magnitude(magnitude(chargeProduct(pair))-eCharge*eCharge)
        >1.0e-12*eCharge*eCharge)
        throw std::invalid_argument(std::string("pair ")+pair.first.name+"+"
            +pair.second.name+" does not carry opposite unit charges");
    activePair=pair;
    firstSpecies=pair.first;
    secondSpecies=pair.second;
    firstMass=firstSpecies.mass;
    secondMass=secondSpecies.mass;
    firstCharge=firstSpecies.charge;
    secondCharge=secondSpecies.charge;
    firstGFactor=firstSpecies.gFactor;
    secondGFactor=secondSpecies.gFactor;
    firstMagneticMoment=magneticMoment(firstSpecies);
    secondMagneticMoment=magneticMoment(secondSpecies);
    pairChargeProduct=firstCharge*secondCharge;
    pairCoulombStrength=coulomb*magnitude(pairChargeProduct);
    pairDipoleCharge=
        (firstCharge*secondMass-secondCharge*firstMass)/(firstMass+secondMass);
    pairReducedMass=firstMass*secondMass/(firstMass+secondMass);
    // Derived in particle_species.hpp from BOTH moments and the lighter mass,
    // so it has to follow the pair rather than stay at the default's 68.47 fm.
    magneticRegularizationRadius=dipoleRegularizationRadius(pair);
    // Same reason: the boundary is a fraction of the pair's own orbit, and a
    // heavy pair starts inside hydrogen's 529 fm.
    collisionBoundaryRadius=collisionBoundaryOf(pair);
    // Audit 1438: the force path's numerical floor follows the pair (e+e- exactly nuclearCutoff).
    static const bool legacyNuclearCutoff=std::getenv("CREM_LEGACY_NUCLEAR_CUTOFF")!=nullptr;
    pairNuclearCutoffRadius=legacyNuclearCutoff?nuclearCutoff
        :nuclearCutoff*(pairBohrRadius(pair)/pairBohrRadius(defaultPair));
}

// Parse "first,second" as the command line spells it.
inline void applyPairFromOption(const std::string& value) {
    const std::size_t comma=value.find(',');
    if(comma==std::string::npos)
        throw std::invalid_argument(
            "--pair needs two species separated by a comma, e.g. proton,electron");
    const ParticleSpecies* first=speciesByName(value.substr(0,comma));
    const ParticleSpecies* second=speciesByName(value.substr(comma+1));
    if(!first||!second)
        throw std::invalid_argument("unknown species in --pair; known species: "
            +selectableSpeciesList());
    applyPair({*first,*second});
}
// Uniform external magnetic field, zero unless the run asks for one.  Zero is
// the historical behaviour and the default: the model's own list of excluded
// effects named external fields, and every committed result was produced
// without one.
//
// It enters in exactly three places, which are the three the pair can feel it
// through: the instantaneous force sum, the retarded force sum, and the local
// field each particle sees, the last of which carries it into Thomas-BMT
// precession for both roles.
inline Vec3 gExternalMagneticField;

// Audit 1409: uniform external static ELECTRIC field [V/m], zero unless the run asks for one (--external-electric-field, V/cm,
// along +z of the laboratory).  It enters the two force sums (Lorentz force q(E + v x B)), the local field each particle sees (only
// when nonzero, so a zero field leaves every bit as before) and the secular spin branch.  Not included: the hidden momentum of the
// external field (1037, B only), the potential -q E.r in the orbit energy used by the rules, and any Stark effect on photons beyond rule S (audit 1411: 2S quench, starkQuenchRate).
inline Vec3 gExternalElectricField;

// Earth's field is about this, and it is the value the startup question
// offers.  Worth knowing before reading the output: at 50 uT the cyclotron
// rate eB/m is 8.8e6 rad/s against an orbital rate near 3e15 rad/s, so the
// orbit itself is untouched at the ninth decimal.  What the field does reach
// is the dipoles, which precess at the same 8.8e6 rad/s -- about 3e-4 rad over
// a 35 ps collapse.  The effect is real, small, and mostly magnetic.
// The "35 ps" is UNATTRIBUTED -- see the identical note in
// configuration_panel.hpp: it matches no configuration this tree has today
// and carries the order of magnitude only.
inline constexpr double earthScaleMagneticField=50.0e-6;

// PAIR-GENERAL CONTACT SCALES OF THE CREM COLLAPSE (audit 681; default,
// CREM_LEGACY_ELECTRON_CONSTANTS=1 restores the electron's numbers for every
// pair).  Audit 680 found three places that used the electron's constants
// without a pair predicate: the collapse stop at comptonBarrierRadius (193 fm
// -- protonium, a = 57.6 fm, stopped before its first photon, true muonium on
// the electron's barrier after one), and the annihilation rate 4 pi r_e^2 c n
// (hydrogen got an annihilation survival; mu+mu-, p pbar the electron's
// radius).  The stop now uses pointParticleBoundaryOf(pair), as experiments
// 3-5 already did (the same constant for e+e-), and the rate the pair's own
// k |q1 q2|/(m c^2), only for a particle-antiparticle pair.
inline bool legacyElectronConstants() {
    static const bool on=std::getenv("CREM_LEGACY_ELECTRON_CONSTANTS")!=nullptr;
    return on;
}
inline double collapseStopRadius() {
    return legacyElectronConstants()?comptonBarrierRadius
        :pointParticleBoundaryOf(activePair);
}
inline double pairAnnihilationRadius() {
    if(legacyElectronConstants()) return classicalElectronRadius;
    if(!(std::abs(firstMass-secondMass)<=1.0e-9*firstMass
         &&firstCharge*secondCharge<0.0)) return 0.0;
    return coulombConstant*std::abs(firstCharge)*std::abs(secondCharge)
        /(firstMass*speedOfLight*speedOfLight);
}
// GEOMETRIC ANNIHILATION RULE (audit 1050; author's choice, replaces the
// number sigma v = 4 pi r_e^2 c of import #11 item 1 -- same bits).  A
// particle-antiparticle pair in the singlet annihilates when the centres come
// within the sum of the two classical radii, d = r_1 + r_2 (= 2 r_e for e+e-),
// with the flux taken at c:  sigma v = pi d^2 c.  Two postulates (contact
// distance, flux at c) and one condition (particle-antiparticle pair, d = 0
// otherwise -- not derived).  4 pi R^2 c and pi (2R)^2 c differ only by
// powers of two, so the double is bit-identical (chk1050).
inline double pairContactDistance() {
    return 2.0*pairAnnihilationRadius();
}
inline double geometricAnnihilationRateCoefficient() {
    const double d=pairContactDistance();
    return pi*d*d*speedOfLight;
}
// IMPORT 28 (audit 1387; probe 1386): the triplet of a particle-antiparticle
// pair of muon mass (true muonium) annihilates through one virtual photon into
// e+ e- (allowed by C, 1283).  Leading order, no QED factor:
//   Gamma(3S1 -> e+e-) = r_ee x Gamma_LO(1S0 -> 2 gamma),
//   r_ee = (1/3)(1 + x^2/2) sqrt(1 - x^2),  x = m_e/m  (4 m_e^2/M^2 = x^2, M = 2m),
// i.e. alpha^5 m c^2/(6 hbar) at the geometric contact rule, whose k rho is
// exactly alpha^5 m c^2/(2 hbar) (1386).  Zero for every other pair (Ps has no
// lighter charged pair), so their bits are unchanged.  CREM_NO_MUMU_EE=1
// restores 1386 (no channel).  Theory: the leading-order one-photon width of
// the 3S1 state (as for quarkonium -> e+e-); no measurement of mu+ mu- exists.
// GENERAL RULE (audit 1428; default, CREM_NO_LEPTON_GENERAL=1 restores 1387):
// the channel is open for EVERY particle-antiparticle pair of mass m and every
// lighter charged lepton l in {e, mu, tau} (m_l < m), one term per flavour,
//   r_l = (e/|q|)^2 (1/3)(1 + x^2/2) sqrt(1 - x^2),  x = m_l/m,
// (e/|q|)^2 because 3S1 -> gamma* -> l+ l- goes as Q^2 and 1S0 -> 2 gamma as
// Q^4 (exactly 1 for every species here).  No species constant is left: the
// lepton masses are the measured inputs of particle_species.  mu+ mu- keeps
// its bits (only e is lighter); Ps has no lighter lepton (0); protonium and
// true tauonium get e and mu.  Theory (leading order, no strong interaction for
// protonium), no measurement.  flavour: 0 e, 1 mu, 2 tau.
inline double leptonPairFlavourRatio(int flavour) {
    static const bool off=std::getenv("CREM_NO_MUMU_EE")!=nullptr;
    static const bool general=std::getenv("CREM_NO_LEPTON_GENERAL")==nullptr;
    if(off) return 0.0;
    if(!(std::abs(firstMass-secondMass)<=1.0e-9*firstMass
         &&firstCharge*secondCharge<0.0)) return 0.0;
    if(!general) {   // audit 1387: mu+ mu- -> e+ e- only
        if(flavour!=0) return 0.0;
        if(std::abs(firstMass-1.883531627e-28)>1.0e-6*firstMass) return 0.0;
        const double x=electronMass/firstMass;
        return (1.0/3.0)*(1.0+0.5*x*x)*std::sqrt(1.0-x*x);
    }
    const double ml=flavour==0?electronMass:(flavour==1?muon.mass:tau.mass);
    if(!(ml<firstMass*(1.0-1.0e-9))) return 0.0;
    const double x=ml/firstMass;
    const double q=elementaryCharge/std::abs(firstCharge);
    return q*q*(1.0/3.0)*(1.0+0.5*x*x)*std::sqrt(1.0-x*x);
}
inline double leptonPairRateRatio() {
    return leptonPairFlavourRatio(0)+leptonPairFlavourRatio(1)
        +leptonPairFlavourRatio(2);
}
// true when more than one flavour is open (then the final state draws one)
inline bool leptonPairSeveralFlavours() {
    return leptonPairFlavourRatio(1)>0.0||leptonPairFlavourRatio(2)>0.0;
}
