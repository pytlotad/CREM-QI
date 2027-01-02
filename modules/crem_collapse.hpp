#pragma once

// CREM collapse estimator: the orbit-averaged secular integration that turns a
// prepared bound state into a measured classical inspiral time, together with
// the closed-form electrodynamic references it is compared against.
//
// Self-contained and order-independent.  It names what it needs through a
// using-directive on positronium::parameters and using-declarations for the
// object types, rather than reopening namespace positronium: the header is
// still textually included inside positronium.cpp's anonymous namespace,
// where reopening a named namespace would create {anonymous}::positronium and
// hide the real one from every later lookup.
//
// It deliberately contains no ROOT: nothing in this file draws anything, and
// the panels that display these results live in positronium.cpp.

#include <optional>
#include "analysis_reporting.hpp"
#include "crem_trajectory.hpp"
#include "kaplan_meier.hpp"
#include "multipole_photons.hpp"
#include "physical_constants.hpp"
#include "sampling_utilities.hpp"
#include "secular_spin_orbit.hpp"
#include "ps_field_eigen.hpp"
#include "bethe_logarithms.hpp"
#include "simulation_interface.hpp"
#include "state.hpp"
#include "statistics_archive.hpp"
#include "vector3.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <tuple>
#include <vector>

namespace two_body = positronium::kinematics;

using positronium::objects::Vec3;
using positronium::objects::State;
using positronium::objects::StateHistory;
using positronium::objects::AngularPatternMoments;
using positronium::objects::cross;
using positronium::objects::dot;
using namespace positronium::parameters;

// One stochasticElectricDipole photon (modules/electrodynamics.hpp), recorded
// as it would be measured by a fixed, distant lab observer rather than in the
// pair's own instantaneous rest frame S' the emission physics is computed in.
// Diagnostic/plotting only -- see estimateCremCollapse's own comment at the
// point these are filled for why the internal energy/momentum/angular-
// momentum bookkeeping needs no boost (it is already self-consistent in S')
// and this record exists purely to answer the separate, external question
// "what spectrum/angles would a lab detector see", per README point L.
struct LabFramePhoton {
    double energyJoules=0.0;
    // Angle between the photon's LAB-FRAME direction and the recoil axis
    // (direction of centreOfMassVelocity at the instant of emission), radians
    // in [0,pi] -- the only frame-connecting axis available (there is no
    // fixed external reference direction in this model otherwise).  NaN when
    // the recoil speed at emission was too small for that axis to be
    // meaningful (beta below 1e-9): direction aberration is undefined at
    // exactly zero recoil, not zero itself.
    double angleFromRecoilAxisRadians=std::numeric_limits<double>::quiet_NaN();
    // |centreOfMassVelocity|/c at the instant of emission (pre-kick), kept
    // for weighting/diagnostics -- e.g. restricting a histogram to the
    // deep-cascade photons where the lab/source-frame difference is largest.
    double sourceBeta=0.0;
    // Audit 644: complex polarization eps = Re + i Im in the source frame
    // (e1PhotonPolarization); zero for M1 / E2.
    Vec3 polarizationReal{0.0,0.0,0.0};
    Vec3 polarizationImag{0.0,0.0,0.0};
};

// Which of the trajectory's three independent stopping conditions fired.
// See the fields on CremCollapseEstimate for why this is recorded rather
// than left implicit.
enum class CollapseStopCause {
    None,             // still running, censored, or failed
    ComptonBarrier,   // periapsis <= comptonBarrierRadius: the model-validity
                      // limit the project describes itself by
    RetardationLimit, // period/light-crossing <= 150: a NUMERICAL safety
                      // margin, and in practice the majority stopping cause
    GroundStateFloor, // --ground-state-floor only: settled on n=1
    EmissionChannelClosed, // stochastic only: no E1 photon is kinematically
                      // possible any more (|L/hbar - 1| >= n, audit 296),
                      // the model's own final emission state (audit 308)
    SurvivalThreshold // CREM_STOP_BELOW_SURVIVAL=<S> only (audit 381,
                      // measurement): the annihilation survival fell below
                      // S, so the pair has almost surely decayed already
};

struct CremCollapseEstimate {
    // Born channel draw for uncorrelated (free) spins at formation (audit 421):
    // -1 when no draw was made (import 7, or CREM_NO_BORN_SPIN_CHANNEL).
    double bornSingletProbability=-1.0;
    bool bornSingletChosen=false;
    double lifetimeSeconds=std::numeric_limits<double>::quiet_NaN();
    double calibrationSeconds=0.0;
    double meanRadiatedPowerWatts=std::numeric_limits<double>::quiet_NaN();
    // Lab-frame counterparts of the two fields above.  lifetimeSeconds/
    // meanRadiatedPowerWatts are accumulated in S', the pair's own
    // instantaneous rest frame -- correct and self-consistent for internal
    // bookkeeping (see LabFramePhoton's own comment), but centreOfMassVelocity
    // genuinely grows over a stochastic trajectory's photon cascade, and a
    // fixed lab observer's clock runs slow relative to S' by gamma(beta)
    // while that recoil speed is nonzero.  These two fields integrate that
    // dilation through however many discrete recoil kicks occurred, so that
    // "what a lab clock/power-meter would read" (README point N) does not
    // have to be re-derived by consumers of this struct from beta alone --
    // NaN/0 for the continuous (non-stochastic) radiation-reaction models
    // and the mechanical trajectory path, where centreOfMassVelocity never
    // moves and these are identical to the S'-frame fields anyway.
    double lifetimeSecondsLab=std::numeric_limits<double>::quiet_NaN();
    // Centre-of-mass velocity at the stop, from photon recoil alone (plus a
    // seeded drift); the lab boost of the annihilation photons (audit 390).
    Vec3 centreOfMassVelocityAtStop{0.0,0.0,0.0};
    double meanRadiatedPowerWattsLab=std::numeric_limits<double>::quiet_NaN();
    // Lab-frame counterpart of calibrationSeconds, tracked at every exit
    // point that one is (including the censored/failed ones): the
    // right-censored survival sample needs its "still bound as of" bound in
    // the SAME frame convention as the completed-collapse observations
    // (lifetimeSecondsLab) it is combined with, or the Kaplan-Meier estimate
    // would silently mix frames.
    double calibrationSecondsLab=0.0;
    SimulationOutcome calibrationOutcome=SimulationOutcome::NumericalFailure;
    // Emission attempts REFUSED before a photon was accepted, by reason
    // (audit 232).  Each refusal redraws the emission threshold, and with
    // gDeterministicEmission -- the default -- that redraw returns exactly
    // 1.0 again, so one refusal costs one more full hazard unit: at n = 1
    // that is about 614250 orbits, 186.72 ps.  Audit 231 inferred the
    // three-level lifetime spectrum from this mechanism without being able
    // to count it; these are the counters that decide it.  The redraw that
    // follows an ACCEPTED photon is not counted here.
    unsigned long long refusedByCeiling=0;      // e^2 >= 0 ceiling
    unsigned long long refusedByKinematics=0;   // invariant mass would go
                                                // imaginary
    unsigned long long refusedByRecoil=0;       // non-finite recoil velocity
    // Spin-coupling energy exchange (audit 334): the dipole-dipole energy
    // change credited to the orbit, and what could not be credited because
    // it would have pushed a circular orbit to e^2 < 0 (carried forward).
    double spinEnergyCreditedJoules=0.0;
    double spinEnergyPendingJoules=0.0;
    unsigned long long spinEnergyClamps=0;
    // Path-memory wave lock (audit 424, CREM_WAVE_LOCK): energy the lock
    // moved into the orbit (negative = taken out), the largest single
    // correction of n, and how often it acted.
    double waveLockWorkJoules=0.0;
    // Audit 663 (CREM_NATURAL_WIDTH): sum of the photons' natural-width shifts
    // delta, an energy with no source in the model (a named import).
    double naturalWidthImportJoules=0.0;
    double starkShiftImportJoules=0.0;   // audit 1418: rule-S level shift given to S photons (from the external field)
    // Audit 666: the 661 projection import split as B + S2P - S1S (Born
    // fluctuation, 2P systematic, 1S part), summed over photons.
    double pairEigenBornJoules=0.0, pairEigenS2PJoules=0.0, pairEigenS1SJoules=0.0;
    double waveLockLargestShift=0.0;
    unsigned long long waveLockApplications=0;
    // Langer attractor (audit 453): angular momentum the wave moved into the
    // orbit [hbar] and the largest single correction of L/hbar.
    double waveLockAngularHbar=0.0;
    double waveLockLargestAngularShift=0.0;
    // CREM_WAVE_LOCK_L_TO_SPINS (audit 455): the part of the Langer
    // correction taken from the spins (J = L + S kept) and how often the
    // spins could not take it (singlet, |S| ~ 0) and the wave did.
    double waveLockAngularToSpinsHbar=0.0;
    unsigned long long waveLockSpinFallbacks=0;
    // Hidden angular momentum booked in L (audit 562): the total |Delta L|
    // moved [hbar], the largest single move, and how often it acted.
    double hiddenAngularBookedHbar=0.0;
    double hiddenAngularLargestHbar=0.0;
    unsigned long long hiddenAngularBookings=0;
    // |L| <= L_circ(E) in the spin-orbit transport (audit 337): how often the
    // cap acted, the largest excess moved into the spins [hbar], and the
    // largest excess the spins could NOT take (their lengths are fixed).
    // ANNIHILATION AS A RATE (audit 342): Gamma = sigma v [w + (1-w) eps] <n>,
    // integrated along the cascade into the mean survival time
    // E[T] = int S dt with S = exp(-int Gamma dt), plus the tail after the
    // stop at the final Gamma.  NaN when no rate was ever evaluated; +inf
    // when the final state has no contact at all.
    double annihilationMeanLifetimeSeconds=
        std::numeric_limits<double>::quiet_NaN();
    double annihilationSurvivalAtStop=1.0;
    double annihilationRateAtStop=0.0;
    // The 2-gamma weight w = (|mu1+mu2|/2mu)^2 and the contact density at
    // the stop, the two factors of annihilationRateAtStop (experiment 6
    // draws its channel and decay time from them, audit 375).
    double annihilationTwoPhotonWeightAtStop=
        std::numeric_limits<double>::quiet_NaN();
    double annihilationContactDensityAtStop=0.0;
    // audit 588: the moments at the stop (experiment 6: the Born triplet
    // polarization of free spins for the 3 gamma plane law)
    Vec3 firstDipoleAtStop{0.0,0.0,0.0}, secondDipoleAtStop{0.0,0.0,0.0};
    double annihilationContactDensityAtStart=0.0;
    // Piecewise-constant annihilation hazard along the cascade, one entry
    // {start, end, Gamma} per integrated span (stochastic mode), so a decay
    // time can be drawn from the survival the engine integrates rather than
    // from the final state alone (experiment 6, audit 379).
    std::vector<std::array<double,3>> annihilationHazardSegments;
    unsigned long long orbitalCapEvents=0;
    double orbitalCapLargestExcessHbar=0.0;
    double orbitalCapUnresolvedHbar=0.0;
    // Emission draws that actually took their direction from the MEASURED
    // angular pattern, and draws that had to fall back to the prescribed
    // (3/8)(1+mu^2) with a uniform azimuth.  Both stay zero unless
    // CREM_COMPUTED_EMISSION_PATTERN is set.  They exist because the first
    // end-to-end test of the wiring returned a result identical to the
    // pre-wiring code WITH the switch on, and there was no way to tell
    // whether the pattern path had been exercised and agreed, or had never
    // engaged at all.  It had never engaged: the budget was too short for
    // any photon to be accepted.
    unsigned long long patternDirectionDraws=0;
    unsigned long long prescribedDirectionDraws=0;
    // Emissions the pattern path declined because the photon was M1.  Kept
    // apart from prescribedDirectionDraws because they are different
    // branches with different reasons: this one is the deliberate exclusion
    // of 263a, that one is a pattern that was unusable or a draw that
    // failed.  One counter could not tell them apart, and both were
    // unexercised when 263e was written.
    unsigned long long magneticPatternSkips=0;
    // Every stochasticElectricDipole photon this trajectory fired, converted
    // to lab-frame observables.  Empty for continuous (non-stochastic)
    // radiation-reaction models, and for the mechanical trajectory path.
    std::vector<LabFramePhoton> labFramePhotons;
    // Distinguishes the two ways a trajectory can end as ObservationLimit.
    // Without it, "the reaction force is switched off, so this orbit will
    // never decay" is indistinguishable from "this orbit is decaying but ran
    // out of wall clock", and the report tells the user to raise a budget
    // that cannot possibly help.
    bool secularLossAbsent=false;
    // PREPARED AT OR BELOW THE GROUND STATE, under --ground-state-floor.
    // Not a collapse of zero duration, which is how it used to be reported:
    // the pair never had a cascade to measure, because the floor's own
    // settled test is already true on the state the run was handed.
    //
    // Under the SHARP preparation now in production (crem_trajectory.hpp) the
    // pair starts exactly ON n=1, which is the lowest state the floor admits,
    // so a floored run at level 1 has nowhere to cascade to by construction
    // and every trajectory lands here.  That is not a defect of the floor: it
    // is what a ground state with an emission floor means.
    //
    // It was a genuine collision between two parts of the model under the old
    // sampled band (CREM_INITIAL_BAND=1), where the sub-circular tangential
    // speed put a0/a_Ps at 0.821-1.321 and hence n0 = sqrt(a0/a_Ps) at
    // 0.906-1.149, so ABOUT HALF of all trajectories began strictly BELOW the
    // floor while the floor says nothing exists there.  Removing that band is
    // what turned an inconsistency into a boundary condition.
    //
    // Left unmarked this is silently destructive rather than merely wrong:
    // such trajectories entered the survival sample as observed collapses at
    // exactly 0 ps and dragged the Kaplan-Meier median to zero (measured,
    // 17/20 and 23/23 of the completed trajectories on two seeds).  The
    // meaningful configuration is an excited start, --level 2 or higher,
    // where the cascade to n=1 is a real process the model can time.
    bool preparedBelowGroundState=false;
    // Kepler period of the quasi-closed orbit.  The inspiral is not a closed
    // orbit: T shrinks as a^(3/2) while the pair sinks, so a single number
    // cannot describe it.  Both ends of the run are reported instead, plus
    // the revolution count that the orbit-averaged integrator accumulates
    // between them (measured orbits and analytically skipped ones alike).
    double initialPeriodSeconds=std::numeric_limits<double>::quiet_NaN();
    double finalPeriodSeconds=std::numeric_limits<double>::quiet_NaN();
    double revolutions=std::numeric_limits<double>::quiet_NaN();
    // Osculating elements of the prepared orbit, and the closed-form classical
    // prediction they imply.  These make the run testable against textbook
    // electrodynamics rather than only against itself.
    double initialSemiMajorAxis=std::numeric_limits<double>::quiet_NaN();
    double initialEccentricity=std::numeric_limits<double>::quiet_NaN();
    double analyticCollapseSeconds=std::numeric_limits<double>::quiet_NaN();
    // CONFIGURATION STAMP -- THE RULE FOR EVERY COLLAPSE TIME IN THIS TREE.
    //
    // A collapse time is meaningless without the configuration that produced
    // it, and this file has already been burned by that once.  The
    // convergence table at maximumJumpParameter used to read 124.169 /
    // 124.957 / 125.585 / 124.986 / 124.328 ps and claim +/-0.6% over a 25x
    // range; it reproduced at NO configuration the file had, because it had
    // been carried forward across a change of defaults without being
    // remeasured.  What it hid was a real step dependence of +29.5%, still
    // climbing at the finest step.  The dependence is closed now (flat to
    // 0.4% over 6.7x) but the process defect is the thing to prevent, and
    // the same quantity still appears at 200, 147.8, 199.4, 6206, 35 and
    // 31.12 ps across this tree, every one of them a different setting.
    //
    // SO: a collapse time is quoted here only with all six of
    //     level      --level 1 or 2 (the DEFAULT MOVED from 2 to 1; a number
    //                measured before that move must say so)
    //     floor      ground-state floor on, or --no-ground-state-floor
    //     s_max      maximumJumpParameter
    //     emission   deterministic / --emission poisson / continuous
    //                (--radiation-reaction individual)
    //     seed       --seed, and --runs if it is a median
    //     budget     --crem-wallclock-budget-s, since a truncated run is
    //                censored and its median is not the same estimator
    // or it is marked UNATTRIBUTED and not used to support a claim.  A number
    // that cannot be stamped is a number that cannot be cited; README's
    // "Protokol" paragraph is the worked example of the stamp done right.
    //
    // AND THE REASON THAT TABLE SURVIVED IS WORTH KEEPING.  Its five values
    // ran 124.169 to 125.585 ps, which brackets the reference para-Ps
    // lifetime of 124.49 ps (configuration_panel.hpp; leading-order QED --
    // the measurement is 125.14 ps, audit 307c).  A stale simulation
    // number sitting on top of the experimental one looks like agreement,
    // so nobody asked it for its configuration.  That coincidence is why a
    // stamp cannot be optional for plausible-looking numbers: those are
    // precisely the ones that are not challenged.  Note also that 124.49 ps
    // is an EXTERNAL reference and needs a source, not a run stamp -- the
    // two disciplines are different and both apply.
    //
    // COLLAPSE TIME, as reported since audit section 108: the time the pair
    // takes to pass from its ground-state separation a_pair to the collision
    // boundary 0.005 a_pair (0.01 a0 for e+e-) under CONTINUOUS electric-
    // dipole radiation reaction (individual Landau-Lifshitz), measured by a
    // second run of this estimator from the same seed.  It is the quantity
    // of the classical inspiral t = mu^2 c^3 r0^3/(4 k^2 e^4) [1-(r/r0)^3],
    // 31.12 ps for positronium, and it is what the program compares with.
    //
    // Why a second run and not the quantized trajectory's own clock.  Under
    // stochasticElectricDipole the orbit does not move between photons, and
    // the first photon carries hbar omega = 2|E0| at a_pair, so the pair
    // waits 2|E0|/P = 6 |E0|/(3P) ~ 187 ps at a_pair before it leaves;
    // the remaining cascade takes ~12 ps.  Measured on seeds 42-44:
    // 199.0 ps in total, 186.7 of them before the first photon, against
    // 30.69 ps for the continuous transit.  That factor is the emission
    // model, not the definition of the clock, and lifetimeSecondsLab keeps
    // reporting it as the photon-cascade time.
    //
    // The continuous run stops at the retardation margin (period/light-
    // crossing 150, a ~ 0.015 a0 for e+e-) or at the Compton barrier, not at
    // 0.005 a_pair.  The remainder between its terminal semi-major axis and
    // the boundary is added in closed form, (a_stop^3 - r_end^3)/(3C) with
    // the dipole coefficient of classicalInspiralSeconds for a circular
    // orbit, and reported separately; it is ~1e-6 of the total and may be
    // negative when the run stopped inside the boundary.
    //
    // NaN when the transit is not defined: --ground-state-floor (the floor
    // holds the orbit at a_pair), a continuous run that did not start at the
    // prepared separation (since audit 856 the transit runs from a_n = n^2
    // a_pair or --start-radius; before it, any start away from a_pair), or a
    // transit run that did not complete (then
    // collapseTransitOutcome says why and collapseTransitCensoredSeconds is
    // the time it reached).  With gMeasureCollapseTransit off nothing is run.
    double collapseTransitSeconds=std::numeric_limits<double>::quiet_NaN();
    double collapseTransitTailSeconds=std::numeric_limits<double>::quiet_NaN();
    double collapseTransitReferenceSeconds=
        std::numeric_limits<double>::quiet_NaN();
    SimulationOutcome collapseTransitOutcome=
        SimulationOutcome::NumericalFailure;
    double collapseTransitCensoredSeconds=0.0;
    // Audit 856: the continuous run finished but did not start at the
    // prepared separation, so its time was not used (the only way a
    // completed transit can be dropped).
    bool collapseTransitStartRejected=false;
    // Audit 857: the closed form for the ECCENTRIC start of the transit run
    // (dipole radiation circularizes the orbit, see
    // dipoleCircularizingInspiralSeconds) and that start's eccentricity; NaN
    // when the transit time is not used.
    double collapseTransitEccentricReferenceSeconds=
        std::numeric_limits<double>::quiet_NaN();
    double collapseTransitInitialEccentricity=
        std::numeric_limits<double>::quiet_NaN();
    // DRIFT OF THE PAIR'S OWN CENTRE OF MASS, as |P|/((m1+m2)c) at the end of
    // the run (audit section 110).  The retarded dipole sector is not
    // reciprocal (sections 104-106), so the pair gains momentum on every
    // orbit: 1.7e-5 m c per orbit at 16 r*, adding up coherently over the
    // ~2e5 orbits of an inspiral.  The osculating elements carry only the
    // RELATIVE motion, so this is the part of the trajectory the secular
    // estimator would otherwise drop -- and it is what makes the estimator's
    // own clock a proper clock of a moving frame.  lifetimeSecondsLab and
    // calibrationSecondsLab now integrate gamma of it, so they are lab
    // times; lifetimeSeconds stays the proper time.
    double centreOfMassDriftBeta=0.0;
    // The same quantity for the collapse-transit run, so the report can say
    // how fast the frame the collapse time was measured in ends up moving.
    double collapseTransitDriftBeta=
        std::numeric_limits<double>::quiet_NaN();
    // Mean over checkpoints of (measured orbital energy loss rate) / (Larmor
    // rate for the same osculating orbit).  1 means the engine reproduces
    // coherent electric-dipole radiation exactly.
    double larmorPowerRatio=std::numeric_limits<double>::quiet_NaN();
    // QUANTIZED-CHANNEL ENERGY BALANCE.  Both radiative branches integrate
    // the SAME Larmor envelope over a checkpoint's skipped orbits: the
    // deterministic one removes it outright, the stochastic one is supposed
    // to deliver it in discrete photons, with the emission hazard calibrated
    // so the photon COUNT scales as 1/quantum while each photon carries the
    // quantum.  If that holds, the energy removed is INVARIANT under the
    // choice of photon energy -- the claim the withdrawn emission-quantum
    // change appeared to contradict (README, "Kwant emisji").
    //
    // THREE totals, because they are not equally testable:
    //
    // classicalEnvelope  the deterministic branch's own integral,
    //                    u*((1-J)^(-2/3) - 1)*reducedMass per checkpoint.
    // expectedQuantized  the SAME energy reassembled from the emission
    //                    path's own variables -- skipHazard (the photon
    //                    count) times hazardReference (the energy scale the
    //                    hazard divided by) times the mean of the in-skip
    //                    growth factor (1-s)^(-1) each photon's own energy
    //                    is scaled by.  Algebraically these two are equal,
    //                    so this is a WIRING identity with exactly zero
    //                    variance: it cannot drift on statistics, only on
    //                    someone changing one of the five variables without
    //                    the others.  This is the enforceable one.
    // quantizedEmitted   what was actually emitted.  DIAGNOSTIC ONLY, and
    //                    deliberately not enforced: measured, a trajectory
    //                    fires ~2.6 photons in total, each carrying an
    //                    energy proportional to u^(3/2) along an inspiral
    //                    whose u spans decades, and the run TERMINATES on a
    //                    photon.  The sum is therefore dominated by its own
    //                    last term and selected on being large -- an O(1)
    //                    variance estimator with a stopping bias, measured
    //                    at 1.87/2.49/2.92 times the envelope on three
    //                    seeds.  Reading that spread as a leak would be a
    //                    mistake; it is what a 3-sample heavy-tailed sum
    //                    stopped at its maximum looks like.
    //
    // The mean growth factor is the mean of (1-s)^(-1) under the hazard
    // measure (1-s)^(-2/3) ds on [0,J], i.e.
    //
    //     <growth> = ((1-J)^(-2/3) - 1) / (2 (1 - (1-J)^(1/3)))
    //
    // = 1.1976 at the production J=0.30, and 1+J/3+O(J^2) -> 1 as J -> 0.
    // Leaving it out is exactly the 16.5% deficit this instrumentation first
    // reported (0.835318/0.835354/0.835283 on three seeds -- four identical
    // digits, which is what identified it as an algebra slip in the probe
    // rather than a physical effect in the model).
    //
    // Zero for every non-stochastic model, where no photon is ever fired.
    double quantizedEmittedEnergyJoules=0.0;
    double classicalEnvelopeEnergyJoules=0.0;
    double expectedQuantizedEnergyJoules=0.0;
    long long emittedPhotonCount=0;
    // Photons by type (audit 396); the rest are E1.
    long long magneticPhotonCount=0;
    long long quadrupolePhotonCount=0;
    long long starkPhotonCount=0;           // audit 1411: E1 photons of rule S
    long long refusedMagneticFlips=0;       // M1 with no lower spin state
    double magneticFlipEnergyJoules=0.0;    // energy carried by M1 flips

    // Classical dipole-dipole interaction energy of the prepared pair,
    // expressed as a frequency so it can sit beside the measured o-Ps/p-Ps
    // hyperfine splitting.
    double dipoleCouplingHz=std::numeric_limits<double>::quiet_NaN();
    // ANNIHILATION TIED TO THE TERMINAL RADIUS.  The project's own
    // annihilation generator is a quantum prescription deliberately
    // independent of the trajectory: it assumes a pair AT REST and puts the
    // full 2 m_e c^2 into the photons, so its 2-gamma line is a compile-time
    // constant.  These fields are the other thing one can ask -- what the
    // pair this model actually integrated has left when it stops.
    //
    // The classical orbit is bound, so its invariant energy is BELOW the
    // rest-mass sum by the binding it has accumulated:
    //
    //     W = (m1+m2) c^2 + mu * epsilon,   epsilon < 0,
    //
    // and W, not 2 m_e c^2, is what the final-state photons have to share.
    // Filled only where a trajectory genuinely reaches the terminal radius;
    // NaN/empty for censored and failed runs, which have no terminal state
    // to annihilate from.
    // WHICH validity limit ended the trajectory, and HOW FAR PAST it the
    // pair landed.  Not cosmetic bookkeeping: measured, the Compton barrier
    // -- the limit this model is described by -- ends only 24% of
    // trajectories.  The other 76% end on the period/light-crossing ratio,
    // whose threshold of 150 is a NUMERICAL safety margin (a factor ~2 over
    // the 37.8-71.6 band where genuine NumericalFailures were observed), not
    // a physical scale.  A headline observable set three times out of four
    // by a safety margin has to say so rather than be averaged silently.
    //
    // The overshoot matters for the same reason.  One photon carries about
    // twice the current binding at n<~1, so a single emission moves the
    // periapsis by a factor of 10-60 -- measured, 21.7 r* -> 0.35 r* in one
    // photon -- and the stopping rule, evaluated between checkpoints, cannot
    // resolve anything finer than that jump.  Trajectories therefore exit
    // from INSIDE the region the limits exclude: the ratio bottoms out at 36
    // against its own threshold of 150.  These two fields let a reader see
    // that, instead of reading terminalBindingEnergy as if it were the
    // binding AT a boundary.
    CollapseStopCause stopCause=CollapseStopCause::None;
    double terminalPeriapsisOverBarrier=
        std::numeric_limits<double>::quiet_NaN();
    double terminalPeriodToLightCrossing=
        std::numeric_limits<double>::quiet_NaN();
    double terminalSemiMajorAxis=std::numeric_limits<double>::quiet_NaN();
    double terminalBindingEnergy=std::numeric_limits<double>::quiet_NaN();
    // ORBITAL ANGULAR MOMENTUM at the same terminal state, in units of hbar.
    // Recorded beside the other two elements because it is the quantity that
    // decides whether a classical contact channel exists at all: a Kepler
    // orbit reaches separation r_c only if L <= sqrt(mu k r_c (1+e)), which
    // for this pair is 0.043 hbar at the Compton barrier and 0.0052 hbar at
    // the classical electron radius.  Without it, "how close did the cascade
    // come to contact" has to be re-derived from a and the periapsis, and
    // the periapsis this struct carries is dipole-aware rather than
    // Keplerian, so that derivation does not close.
    double terminalAngularMomentum=std::numeric_limits<double>::quiet_NaN();
    // h^2/(A a) at the same state, which for a bound Kepler orbit IS 1-e^2
    // and therefore cannot exceed 1.  Recorded because it does: measured on
    // the default trajectory it reads 1.0000 immediately after each photon
    // and 4.79 at the stop, because the spin-orbit transport between
    // emissions changes L at FIXED energy and carries the pair out of the
    // physical region.  osculatingEccentricity clamps e^2 to zero, so
    // nothing else in the output shows it -- which is exactly why the ratio
    // is stored raw rather than as an eccentricity.
    double terminalKeplerConsistency=
        std::numeric_limits<double>::quiet_NaN();
    // FIRST PASSAGE OF L THROUGH CONTACT, lab frame, NaN if never reached.
    //
    // A classical Kepler orbit reaches separation r_c only if
    // L <= sqrt(mu k r_c (1+e)); on the circular orbits this model produces
    // that is sqrt(mu k r_c), which for e+e- is 0.0427 hbar at the Compton
    // barrier and 0.00516 hbar at the classical electron radius.  The photon
    // cascade drives L down, so "when does the pair first become able to
    // touch" is a first-passage time -- a rate scale that comes out of the
    // model's own dynamics rather than being imported from QED.
    //
    // It is NOT an annihilation lifetime.  Reaching contact is a necessary
    // condition, not a rate: the probability of annihilating once there is a
    // cross-section this model does not carry.  Read it as "how long until
    // the classical orbit stops being the obstacle".
    double contactPassageAtBarrierSeconds=
        std::numeric_limits<double>::quiet_NaN();
    double contactPassageAtElectronRadiusSeconds=
        std::numeric_limits<double>::quiet_NaN();
    // Dipole-dipole interaction energy at the terminal configuration, the
    // one term that distinguishes para from ortho in the final-state
    // invariant.  Signed: negative for the orientation that binds.
    double terminalDipoleEnergy=std::numeric_limits<double>::quiet_NaN();
    double annihilationInvariantEnergy=std::numeric_limits<double>::quiet_NaN();
    // Two entries for para (2 gamma), three for ortho (3 gamma), in the
    // pair's own centre-of-momentum frame and summing to
    // annihilationInvariantEnergy exactly.
    std::vector<double> annihilationPhotonEnergies;
    // |J| = |L_orb + S1 + S2| at the terminal state, in units of hbar.
    // Reported, but NOT what decides the multiplicity -- see
    // annihilationTwoPhotonWeight for what does and why.
    double annihilationTotalAngularMomentum=
        std::numeric_limits<double>::quiet_NaN();
    // The two-photon weight, |mu1+mu2|^2/(|mu1|+|mu2|)^2, taken from the
    // terminal moment configuration.  This DECIDES the multiplicity.
    double annihilationTwoPhotonWeight=
        std::numeric_limits<double>::quiet_NaN();
};

// Final-state photon energies for a pair annihilating with invariant energy
// W, in its own centre-of-momentum frame.
//
// Para (2 gamma): back to back, W/2 each, forced by momentum conservation
// alone.  At W = 2 m_e c^2 this is the textbook 511 keV line; tied to a
// bound terminal state it sits BELOW it, by exactly half the binding energy
// the orbit accumulated.
//
// Ortho (3 gamma): the Ore-Powell spectrum, whose only scale is the maximum
// single-photon energy W/2, so it rescales with W rather than being pinned
// to m_e c^2.  Sampled from the joint Dalitz density
// (drawOrePowellEnergyFractions), whose one-photon marginal is the spectrum
// the reference curve plots; the three energies sum to W exactly -- momentum conservation for three
// massless quanta requires them to sum to W and to be constructible as a
// closed triangle, which x1+x2+x3 = 2 with each x <= 1 guarantees.
// PHOTON ANGULAR MOMENTUM ON THE ORBITAL AXIS -- the E1 selection rule
// Delta l = -1 (audit 330, production default).  Each photon takes exactly
// hbar off the orbital angular momentum along the ORBITAL axis,
// L' = L - hbar Lhat, so |L'| = | |L| - hbar |, instead of hbar*h along its
// own direction of flight.  The directional rule carries only the photon's
// SPIN, <h cos theta> = 1/2 over the model's own (1+cos^2) pattern and
// helicity split; the other half of a rotating dipole's angular momentum is
// the field's orbital part, which no spin along n can represent (see the
// CREM_AXIAL_SPIN comment at the emission).  Measured in audit 329 under the
// directional rule: 84% of photons trimmed by the energy ceiling, 0.10 hbar
// removed per photon, the photons returning 4% of the classical angular
// momentum and 2% of the classical energy of the same orbits -- while the
// hazard itself already counts classical L/hbar photons (S(e) = f(e)).
// Below |L| = hbar the subtraction reverses the sense of the orbit with
// |L'| = hbar - |L|; quantum mechanically l = 0 can only go to l = 1, so that
// branch is the model's, not QED's.  CREM_DIRECTIONAL_PHOTON_SPIN=1 restores
// the directional rule; CREM_AXIAL_SPIN is still accepted and changes nothing.
// Orbit-averaged dipole-dipole energy U = -m1.B2 of a Kepler orbit (a, e,
// axis Lhat, periapsis Phat) with the engine's static moment field: the
// Plummer pole field (tensor part) plus the magnetization (contact) term,
// softened on magneticDipoleRadius().  Time average over eccentric-anomaly
// nodes clustered at periapsis (E = +-pi u^4), converged to all printed
// digits at e = 0.97 with 20 001 nodes per half (audit 333).
inline double orbitAveragedDipoleEnergy(double semiMajorAxis,
        double eccentricity,Vec3 axis,Vec3 periapsis,
        const Vec3& firstMoment,const Vec3& secondMoment) {
    if(!(semiMajorAxis>0.0)||!(eccentricity>=0.0)||!(eccentricity<1.0))
        return 0.0;
    const double axisNorm=axis.norm();
    if(!(axisNorm>0.0)) return 0.0;
    axis=axis*(1.0/axisNorm);
    periapsis=periapsis-axis*dot(periapsis,axis);
    if(!(periapsis.norm()>1.0e-12)) periapsis=orbitPlaneDirection(axis,{});
    periapsis=periapsis*(1.0/periapsis.norm());
    const Vec3 quadrature=cross(axis,periapsis);
    const double complement=std::sqrt(std::max(0.0,
        1.0-eccentricity*eccentricity));
    const double softening=magneticDipoleRadius();
    const int nodes=static_cast<int>(std::clamp(
        512.0/std::sqrt(std::max(1.0-eccentricity,1.0e-12)),512.0,20001.0));
    double energy=0.0,weight=0.0;
    for(int side=-1;side<=1;side+=2)
        for(int node=0;node<nodes;++node) {
            const double u=(node+0.5)/nodes;
            const double anomaly=side*pi*u*u*u*u;
            const double step=4.0*pi*u*u*u/nodes;
            const double w=(1.0-eccentricity*std::cos(anomaly))*step;
            const Vec3 r=periapsis*(semiMajorAxis
                    *(std::cos(anomaly)-eccentricity))
                +quadrature*(semiMajorAxis*complement*std::sin(anomaly));
            energy+=w*(-dot(firstMoment,
                plummerDipoleField(r,secondMoment,softening)
                +plummerMagnetizationField(r,secondMoment,softening)));
            weight+=w;
        }
    return weight>0.0?energy/weight:0.0;
}

// Spin-coupling energy with one contact density (audit 378; see
// qrContactSpinRule in secular_spin_orbit.hpp): the Fermi part is
// -(2/3) mu0 n_QR m1.m2 below |L| = hbar and absent at l >= 1; the tensor
// part is the orbit-averaged field energy without its Fermi-Plummer part,
// and below hbar it is dropped where the s-state isotropy rule (357) drops
// it from the transport.  CREM_ORBIT_CONTACT_SPIN=1: the full
// orbitAveragedDipoleEnergy as before.
// SINGLET ENTANGLEMENT ENERGY (audit 426, default;
// CREM_NO_SINGLET_ENTANGLEMENT_ENERGY=1 restores the classical antiparallel
// energy, half the magnetic HFS).  Classical spin vectors are product
// (coherent) states, for which <sigma1.sigma2> = n1.n2 exactly, so the
// triplet m = +-1 is exact here; the singlet is entangled, <sigma1.sigma2>
// = -3 where two vectors of length hbar/2 reach only -1 (audit 425) -- the
// missing half of the magnetic HFS.  For a pair whose antiparallel
// configuration IS the singlet (spins prepared, import 7, or the Born
// channel chose it, import 15: gSingletChannelEligible) an antiparallel
// spin configuration (spinsAntiparallel) is given the singlet's energy: three times the
// contact term, and no tensor part (the S = 0 state is isotropic, every
// rank-2 spin operator vanishes in it).  Decided by the configuration, not by
// the transport flag, so an M1 flip out of the singlet is priced correctly.
// (gSingletChannelEligible: defined in secular_spin_orbit.hpp since audit 530,
// where the transport reads it too.)
inline bool singletEntanglementEnergy() {
    static const bool on=
        std::getenv("CREM_NO_SINGLET_ENTANGLEMENT_ENERGY")==nullptr;
    return on;
}
inline bool pStateQmSpin() {
    static const bool on=std::getenv("CREM_NO_P_STATE_QM_SPIN")==nullptr;
    return on;
}
inline bool virtualAnnihilationEnergy() {
    static const bool on=
        std::getenv("CREM_NO_VIRTUAL_ANNIHILATION_ENERGY")==nullptr;
    return on;
}
// Equal masses, opposite charges: e+e-, mu+mu-, p pbar (audit 427).
inline bool particleAntiparticlePair() {
    return std::abs(firstMass-secondMass)<=1.0e-9*firstMass
        &&firstCharge*secondCharge<0.0;
}
// Spins antiparallel (the singlet configuration of a pair with a channel):
// s_i = sign(q_i) m_i/|m_i| (audit 427; 426 used w > 1/2 on the moments,
// which holds only for equal moments -- in hydrogen both configurations have
// w ~ 1).
inline bool spinsAntiparallel(const Vec3& firstMoment,const Vec3& secondMoment) {
    const double scale=firstMoment.norm()*secondMoment.norm();
    if(!(scale>0.0)) return false;
    const double sign=(firstCharge<0.0?-1.0:1.0)*(secondCharge<0.0?-1.0:1.0);
    return sign*dot(firstMoment,secondMoment)/scale<0.0;
}
// HIDDEN ANGULAR MOMENTUM OF THE MOMENTS (audit 456).  A magnetic moment m_i
// (current loop) in the partner charge's field carries hidden momentum
// m_i x E/c^2, and the field carries the opposite momentum; the field's own
// angular momentum about the charge vanishes for an Amperian point dipole
// (contact term 2/3 included -- computed numerically in audit 456).  The
// total angular momentum therefore holds, beyond L_mech + S,
//   Delta J = sum_i R_i x (m_i x E_j(R_i))/c^2
//           = sum_i (mu0 q_j/(4 pi R)) [m_i - (m_i.Rhat) Rhat],
// orbit-averaged here over the Kepler orbit (a, e, axis, periapsis) with the
// moments fixed: <1/R> = 1/a, <Rhat Rhat/R> = (1/(2 pi a)) int Rhat Rhat dE.
inline Vec3 hiddenAngularMomentumOrbitAveraged(double semiMajorAxis,
        double eccentricity,Vec3 axis,Vec3 periapsis,
        const Vec3& firstMoment,const Vec3& secondMoment) {
    if(!(semiMajorAxis>0.0)||!(eccentricity>=0.0)||!(eccentricity<1.0))
        return {};
    axis=axis*(1.0/axis.norm());
    periapsis=periapsis-axis*dot(periapsis,axis);
    if(!(periapsis.norm()>1.0e-12)) periapsis=orbitPlaneDirection(axis,{});
    periapsis=periapsis*(1.0/periapsis.norm());
    const Vec3 quadrature=cross(axis,periapsis);
    const double root=std::sqrt(std::max(0.0,1.0-eccentricity*eccentricity));
    const int nodes=2048;
    // <(m.Rhat) Rhat / R> = (1/(2 pi a)) int (m.Rhat) Rhat dE
    const auto projected=[&](const Vec3& m){
        Vec3 sum;
        for(int i=0;i<nodes;++i) {
            const double E=2.0*pi*(i+0.5)/nodes;
            const double d=1.0-eccentricity*std::cos(E);
            const Vec3 rh=(periapsis*(std::cos(E)-eccentricity)
                +quadrature*(root*std::sin(E)))*(1.0/d);
            sum=sum+rh*dot(m,rh);
        }
        return sum*(1.0/(nodes*semiMajorAxis));
    };
    const double k=1.0e-7;   // mu0/(4 pi)
    return (firstMoment*(1.0/semiMajorAxis)-projected(firstMoment))*(k*secondCharge)
        +(secondMoment*(1.0/semiMajorAxis)-projected(secondMoment))*(k*firstCharge);
}
// LATCHED SPIN-CONE TENSOR (audit 493; a closed experiment since audit 522,
// formerly counted as import 19 -- import 18 in other words; opt-in
// CREM_SPIN_CONE_TENSOR=qm|langer; the author's construction of 491f-j).
// Each spin of the triplet is a vector of length sigma (qm: sqrt 3, langer:
// 2, in units hbar/2) whose projections on S^ add to |S| (qm sqrt 2, langer
// 3/2): sigma_1,2 = |S| S^ +- u, |u|^2 = sigma^2 - |S|^2, the transverse
// parts in antiphase and LATCHED at alpha from the projection of r onto the
// plane perpendicular to S^.  The vector length is classical (vector model);
// the antiphase and the latch are imposed constraints -- the model's dynamics
// does not produce them (audits 481, 485) -- hence an import.  Frame: L^ = z,
// orbit in xy, S^ = (sin, 0, cos).  The r^-3-weighted orbit average is the
// plain azimuth average: S12(phi) holds even harmonics only, the weight
// r^-3 dt ~ 1 + e cos(phi) the first (audit 491a).
inline double latchedSpinConeTensor(double sigma,double projection,
                                    double cosine,double latch) {
    const double u2=sigma*sigma-projection*projection;
    if(!(u2>=0.0)) return 0.0;
    const double u=std::sqrt(u2), cs=std::clamp(cosine,-1.0,1.0);
    const double sn=std::sqrt(std::max(0.0,1.0-cs*cs));
    const Vec3 sh{sn,0.0,cs}, e1{cs,0.0,-sn};
    const int nodes=720;
    double sum=0.0;
    for(int i=0;i<nodes;++i) {
        const double p=2.0*pi*i/nodes;
        const Vec3 r{std::cos(p),std::sin(p),0.0};
        const Vec3 rp=r-sh*dot(r,sh);
        const double rn=rp.norm();
        const Vec3 d=rn>1.0e-12?rp*(1.0/rn):e1;
        const Vec3 transverse=(d*std::cos(latch)+cross(sh,d)*std::sin(latch))*u;
        const Vec3 s1=sh*projection+transverse, s2=sh*projection-transverse;
        sum+=3.0*dot(s1,r)*dot(s2,r)-dot(s1,s2);
    }
    return sum/nodes;
}
struct SpinConeTensorSettings {
    int lengths=0;            // 0 off, 1 qm, 2 langer
    bool dynamicAngle=false;  // CREM_SPIN_CONE_ANGLE=dynamic
    double latch[3]={0.0,0.0,0.0};  // radians, J = l - 1, l, l + 1 (one value -> all)
};
inline const SpinConeTensorSettings& spinConeTensorSettings() {
    static const SpinConeTensorSettings settings=[]{
        SpinConeTensorSettings s;
        if(const char* t=std::getenv("CREM_SPIN_CONE_TENSOR")) {
            const std::string v(t);
            s.lengths=v=="qm"?1:(v=="langer"?2:0);
            if(!s.lengths) {
                std::fprintf(stderr,"CREM_SPIN_CONE_TENSOR=%s: expected qm or langer\n",t);
                std::exit(2);
            }
        }
        if(const char* t=std::getenv("CREM_SPIN_CONE_ANGLE")) {
            const std::string v(t);
            if(v!="dynamic"&&v!="triangle") {
                std::fprintf(stderr,"CREM_SPIN_CONE_ANGLE=%s: expected triangle or dynamic\n",t);
                std::exit(2);
            }
            s.dynamicAngle=v=="dynamic";
        }
        if(const char* t=std::getenv("CREM_SPIN_LATCH_DEG")) {
            double v[3]; const int n=std::sscanf(t,"%lf,%lf,%lf",&v[0],&v[1],&v[2]);
            if(n!=1&&n!=3) {
                std::fprintf(stderr,"CREM_SPIN_LATCH_DEG=%s: expected alpha or a0,a1,a2 (degrees)\n",t);
                std::exit(2);
            }
            for(int j=0;j<3;++j) s.latch[j]=(n==1?v[0]:v[j])*pi/180.0;
        }
        return s;
    }();
    return settings;
}
// PROJECTION OF A SPIN ON THE ORBITAL RADIUS (audit 521).  Classically the
// radius lies in the plane _|_ L, so <(S.r^)^2> = S^2/3 - [(S.L)^2 -
// S^2 L^2/3]/(2 L^2).  QM's r^r^ within l, -2/((2l - 1)(2l + 3))[(L_iL_j +
// L_jL_i)/2 - L^2 d_ij/3], is the same expression with two replacements:
// 2 L^2 -> 2 (L_l - 1)(L_l + 1), the product of the Langer lengths at the
// midpoints of the two quadrupole steps l -> l +- 2 (as l(l + 1) =
// (L_l - 1/2)(L_l + 1/2) for the dipole steps), and (S.L)^2 ->
// (S.L)(S.L + 1/2), the ordering term.  Squares in Born's form, hbar = 1:
// S2 = S(S + 1), SL from the J triangle.  Spin 1/2: 1/4 for every l, j
// (import 22); spin 1: (l + 2)/(2l + 3), 1, (l - 1)/(2l - 1), so that
// <S12> = 6 <(S.r^)^2> - 2 S^2 is QM's -2l/(2l + 3), 2, -2(l + 1)/(2l - 1)
// (import 18).
// <sigma1.sigma2> of two spins 1/2 in a state of total spin S, from Born's
// triangle (rule B, audit 533): 2 [S(S + 1) - 3/2] -- -3 for the singlet, +1
// for the triplet; classical unit vectors reach -1 and +1.  The "3 x contact"
// singlet energy of audit 426 is this replacement S^2 -> S(S + 1).
inline double bornSpinDotProduct(double S) {
    return 2.0*(S*(S+1.0)-1.5);
}
inline double spinRadialProjectionSquared(int l,double S2,double SL) {
    const double L2=l*(l+1.0), Ll=l+0.5;
    return S2/3.0-(SL*(SL+0.5)-S2*L2/3.0)/(2.0*(Ll-1.0)*(Ll+1.0));
}
inline std::optional<double> pStateHyperfineEnergy(double semiMajorAxis,
        const Vec3& axis,const Vec3& firstMoment,const Vec3& secondMoment,
        double orbitalAngularMomentum) {
    // HYPERFINE STRUCTURE OF l >= 1 LEVELS (audit 520, import 22 -- since audit
    // 532 part of import 18; default,
    // CREM_NO_P_STATE_HFS=1 restores the classical dipole-dipole tensor).
    // For a pair that is not particle-antiparticle (hydrogen, muonium) the
    // heavy particle's moment sees the light particle's ORBITAL field
    // (mu0/4pi) q_l L/(mu r^3) -- the term the dipole tensor lacked, dominant in
    // QM -- and its spin dipole field.  Averaged over the orbit (r^ in the
    // plane, r^.L = 0) and over the fast precession of L, S about J (projection
    // on J): X.J = L.J/mu + (g_l/(2 m_l)) [3 (S.r^)^2 - S.J].  Quantum rules
    // (the import): squares and dot products from the triangle in Born's form
    // (l(l + 1) = (L_l - 1/2)(L_l + 1/2), j(j + 1), 3/4), (S.r^)^2 = hbar^2/4 (rule
    // Q for the projection of a spin 1/2 on any axis; classically S_perp^2/2),
    // <r^-3> by Born's difference (519).  The projection is then
    // l(l + 1)/(j(j + 1)) at g = 2, QM's factor for every l, j.  F from the
    // classical directions with rule Q's lengths: |F| = |k J^ + I^| hbar
    // (k = j + 1/2 from import 21, I^ = sign(q_h) m_h^), rounded into
    // [|j - 1/2|, j + 1/2];  E_F = -sign(q_h) (mu0/4pi) mu_h q_l <r^-3> 2 hbar
    // <I.J>_F [L.J/mu + (g_l/(2 m_l))(3/4 - S.J)]/J^2.  Energy only.
    static const bool pStateHfs=std::getenv("CREM_NO_P_STATE_HFS")==nullptr;
    const double axisNorm=axis.norm();
    if(pStateHfs&&!particleAntiparticlePair()
       &&orbitalAngularMomentum>=hbar*(1.0-1.0e-9)&&axisNorm>0.0
       &&firstMoment.norm()>0.0&&secondMoment.norm()>0.0) {
        const bool firstLight=firstMass<secondMass;
        const Vec3& lightMoment=firstLight?firstMoment:secondMoment;
        const Vec3& heavyMoment=firstLight?secondMoment:firstMoment;
        const double qLight=firstLight?firstCharge:secondCharge;
        const double qHeavy=firstLight?secondCharge:firstCharge;
        const double mLight=firstLight?firstMass:secondMass;
        const double gLight=std::abs(firstLight?firstGFactor:secondGFactor);
        const double mu=firstMass*secondMass/(firstMass+secondMass);
        const int l=std::max(1,static_cast<int>(
            std::lround(orbitalAngularMomentum/hbar-0.5)));
        const Vec3 Lhat=axis*(1.0/axisNorm);
        const Vec3 sHat=lightMoment*((qLight<0.0?-1.0:1.0)/lightMoment.norm());
        const Vec3 iHat=heavyMoment*((qHeavy<0.0?-1.0:1.0)/heavyMoment.norm());
        const Vec3 Jvec=Lhat*(l+0.5)+sHat;          // rule Q lengths, hbar = 1
        const int k=std::clamp(static_cast<int>(std::lround(Jvec.norm())),l,l+1);
        const double j=k-0.5;
        const Vec3 Jhat=Jvec.norm()>0.0?Jvec*(1.0/Jvec.norm()):Lhat;
        const int F=std::clamp(static_cast<int>(std::lround(
            (Jhat*static_cast<double>(k)+iHat).norm()-0.5)),
            static_cast<int>(std::lround(std::abs(j-0.5))),
            static_cast<int>(std::lround(j+0.5)));
        const double JJ=j*(j+1.0), LL=l*(l+1.0);
        const double LJ=0.5*(JJ+LL-0.75), SJ=0.5*(JJ+0.75-LL);
        const double IJ=0.5*(F*(F+1.0)-JJ-0.75);
        const double r3=bornInverseCubeRadius(semiMajorAxis,(l+0.5)*hbar);
        // 3 (S.r^)^2 - S.J, (S.r^)^2 from the projection rule (= 1/4, audit 521)
        const double SL=0.5*(JJ-LL-0.75);
        const double bracket=LJ/mu+gLight/(2.0*mLight)
            *(3.0*spinRadialProjectionSquared(l,0.75,SL)-SJ);
        return -(qHeavy<0.0?-1.0:1.0)*1.0e-7*heavyMoment.norm()*qLight*r3
            *2.0*hbar*IJ*bracket/JJ;
    }
    return std::nullopt;
}
// POSITRONIUM m alpha^6 BLOCK (audit 1014, part of import 24; default, CREM_NO_PS_LAMB6=1 restores 720 - 1013, CREM_NO_PS_LAMB=1
// and CREM_LO_QED=1 remove it too).  Czarnecki, Melnikov, Yelkhovsky, PRA 59, 4316 (1999), hep-ph/9901394: S states eqs. (91) - (93),
// E = E_aver + (1/4 - delta_S0) E_hfs, with h = ln(alpha/n) + Psi(n) + gamma_E,
//   E_aver = (1/(32 n^3)) [-h + (141/4) z3/pi^2 + (137/6 - 68/pi^2) ln2 + 1421/(27 pi^2) - 2435/432 - 7/n + 17/(12 n^2) - 69/(16 n^3)]
//   E_hfs  = (1/n^3) [-(5/24) h + 1367/(648 pi^2) - 4297/3456 + (221/144 + 1/(2 pi^2)) ln2 - (53/(32 pi^2)) z3 + 5/(8n) - 85/(96 n^2)]
// P states eq. (C1), n^3P_J and n^1P_1 (coefficients below), all in m c^2 alpha^6.  The full order (radiative, recoil, annihilation,
// radiative recoil).  Placement as 575 / 720: the centre of gravity of (n, l) in F (positroniumLambShift), the spin-dependent rest
// in U (spinCouplingEnergy).  P triplets: the engine's spin-orbit (2g - 1) and tensor (g/2)^2 with the measured g already hold the
// part of a_e beyond one loop and the square of one loop (order m alpha^6, inside (C1)); spinCouplingEnergy subtracts it.  Omitted:
// l >= 2 (no formula in the source).
// m alpha^7 LOGARITHMS OF S STATES (audit 1291, part of import 24; default, CREM_NO_PS_LAMB7=1 restores 1014 - 1290; off also with
// CREM_NO_PS_LAMB6 / CREM_NO_PS_LAMB / CREM_LO_QED).  Added to the S coefficient below (units m c^2 alpha^6, so times alpha):
//   ln^2: -(499/15 + 7 s.s') ln^2(alpha) / (32 pi n^3), s.s' = 1 triplet, -3 singlet (Melnikov, Yelkhovsky, PLB 458, 143 (1999),
//         hep-ph/9902276 v2 eq. (37); Adkins, Cassidy, Perez-Rios, Phys. Rep. 975, 1 (2022) eq. (17));
//   ln:   n = 1 HFS only, (217/90 - (17/3) ln 2) ln(1/alpha) / pi (Kniehl, Penin, PRL 85, 5094 (2000), eq. (8); Phys. Rep. 975
//         eq. (18)), split as the S block: triplet +1/4, singlet -3/4 (ln of the S centroid and of HFS n >= 2 not imported).
// Non-logarithmic m alpha^7: incomplete in the literature, not imported.  Offline check: audits/data/section-1291/ana1291.py.
inline bool positroniumAlpha6Active() {
    static const bool off=std::getenv("CREM_NO_PS_LAMB6")!=nullptr||std::getenv("CREM_NO_PS_LAMB")!=nullptr;
    return !off&&qedHigherOrder()&&particleAntiparticlePair()
        &&std::abs(firstMass-electronMass)<=1.0e-6*electronMass;
}
inline double positroniumAlpha6Coefficient(int n,int l,int S,int J) {
    const double a=fineStructureConstant, z3=1.2020569031595942, l2=std::log(2.0), p2=pi*pi;
    const double x=static_cast<double>(n), x2=x*x, x3=x2*x;
    if(l==0) {
        double h=std::log(a/x);
        for(int k=1;k<n;++k) h+=1.0/k;                      // Psi(n) + gamma_E
        const double aver=(-h+141.0/4.0*z3/p2+(137.0/6.0-68.0/p2)*l2+1421.0/(27.0*p2)-2435.0/432.0
            -7.0/x+17.0/(12.0*x2)-69.0/(16.0*x3))/(32.0*x3);
        const double hfs=(-5.0/24.0*h+1367.0/(648.0*p2)-4297.0/3456.0+(221.0/144.0+0.5/p2)*l2
            -53.0/(32.0*p2)*z3+5.0/(8.0*x)-85.0/(96.0*x2))/x3;
        static const bool off7=std::getenv("CREM_NO_PS_LAMB7")!=nullptr;
        double a7=0.0;                                       // audit 1291
        if(!off7) {
            const double L=std::log(1.0/a);
            a7=-(499.0/15.0+(S==0?-21.0:7.0))*L*L/(32.0*pi*x3);
            if(n==1) a7+=(S==0?-0.75:0.25)*(217.0/90.0-17.0/3.0*l2)*L/pi;
        }
        return aver+(S==0?-0.75:0.25)*hfs+a*a7;
    }
    if(l!=1) return 0.0;
    double b;
    if(S==0) b=163.0/4320.0+23.0/(120.0*x2)-69.0/(512.0*x3)-1.0/(12.0*x);
    else if(J==2) b=-69.0/(512.0*x3)+559.0/(4800.0*x2)-169.0/(4800.0*x)+20677.0/432000.0-3.0/80.0*l2
        +9.0*z3/(160.0*p2)+13.0/(128.0*p2);
    else if(J==1) b=-69.0/(512.0*x3)+77.0/(320.0*x2)-25.0/(192.0*x)+l2/48.0-z3/(32.0*p2)
        -179.0/(3456.0*p2)+493.0/17280.0;
    else b=-69.0/(512.0*x3)+119.0/(240.0*x2)-1.0/(3.0*x)-923.0/4320.0+l2/8.0-3.0*z3/(16.0*p2)
        -203.0/(576.0*p2);
    return b/x3;
}
inline double positroniumAlpha6Centroid(int n,int l) {
    if(l==0) return 0.25*positroniumAlpha6Coefficient(n,0,0,0)+0.75*positroniumAlpha6Coefficient(n,0,1,1);
    if(l!=1||n<2) return 0.0;
    return (positroniumAlpha6Coefficient(n,1,1,0)+3.0*positroniumAlpha6Coefficient(n,1,1,1)
        +5.0*positroniumAlpha6Coefficient(n,1,1,2)+3.0*positroniumAlpha6Coefficient(n,1,0,1))/12.0;
}
// spin-dependent rest of state (S, J) in joules; n, l from (a, L) as positroniumLambShift
inline double positroniumAlpha6Spin(double semiMajorAxis,double orbitalAngularMomentum,int S,int J) {
    if(!positroniumAlpha6Active()||!(semiMajorAxis>0.0)||!(orbitalAngularMomentum>0.0)) return 0.0;
    const int n=std::max(1,static_cast<int>(std::lround(std::sqrt(semiMajorAxis/pairBohrRadius(activePair)))));
    const bool sBand=orbitalAngularMomentum<hbar*(1.0-1.0e-9);
    if(!sBand&&n==1) return 0.0;
    const int l=sBand?0:std::clamp(static_cast<int>(std::lround(orbitalAngularMomentum/hbar-0.5)),1,n-1);
    if(l>1) return 0.0;
    const double a=fineStructureConstant, a6=a*a*a*a*a*a;
    return firstMass*c*c*a6*(positroniumAlpha6Coefficient(n,l,S,l==0?S:J)-positroniumAlpha6Centroid(n,l));
}
// QED correction to the s-state hyperfine splitting per unit contact
// density (audit 575, import 16 and the magnetic contact at one loop;
// CREM_LO_QED=1 removes it): Delta E_1s = alpha^4 m c^2 [-(alpha/pi)(8/9 +
// ln2/2)] (Karplus, Klein 1952) minus the anomalous-moment part
// alpha^4 m c^2/3 x (g1 g2/4 - 1) that the model's magnetic contact already
// has; divided by |psi_1s(0)|^2 = 1/(pi a^3) so that the model's own contact
// density scales it to every n.  Split like the spin coupling: triplet
// +Delta/4, singlet -3 Delta/4 (centre of gravity unchanged).
inline double qedHyperfineShiftPerDensity() {
    if(!qedHigherOrder()||!particleAntiparticlePair()) return 0.0;
    const double a=fineStructureConstant;
    const double scale=a*a*a*a*firstMass*c*c;
    const double g1=std::abs(firstGFactor)/2.0, g2=std::abs(secondGFactor)/2.0;
    const double shift=scale*(-(a/pi)*(8.0/9.0+0.5*std::log(2.0))
        -(g1*g2-1.0)/3.0);
    const double bohr=pairBohrRadius(activePair);
    return shift*pi*bohr*bohr*bohr;
}
// HYDROGEN S-STATE HYPERFINE THEORY (audit 1148; default, CREM_NO_H_HFS_QED=1 restores 1147).  The model's contact is
// E_F (1 + a_e) with the reduced mass (audit 1145: 1 420 485.45 kHz from the engine constants vs E_F = 1 418 840.11 kHz of
// Eides, Grotch, Shelyuto, Phys. Rep. 342, 63 (2001), eq. 271).  The factor brings it to the theory without proton
// polarizability: 1S = 1 420 399.3 kHz (ibid. Table XIX: Breit and radiative nonrecoil terms beyond a_e -33.43 kHz, Zemach
// -60.2, recoil +8.19, small -0.73); n = 2 adds D21 = 8 E(2S) - E(1S) = 48.953 kHz (Karshenboim, Ivanov, Phys. Lett. B 524,
// 259 (2002), Table II; its Breit part (Z alpha)^2 E_F 5/8 agrees with the Dirac solution of audit 1146).  n >= 3 keeps the
// n = 2 factor: no source for D31 was read (approximation, sub-kHz on E_F/n^3).  Electron-proton masses only (H and anti-H),
// like hydrogenLambShift.  The factor scales the contact for both F, whose <s1.s2>_F weights average to zero: the F centroid
// and every line without F splitting stay unchanged.  Audits 1145 - 1148.
// ZEMACH TERM FROM THE PROTON'S MEASURED ZEMACH RADIUS (audit 1330; default, CREM_H_ZEMACH_EIDES=1 restores the Eides
// -60.2 kHz of 1148).  The magnetostatic convolution of the proton's charge and magnetisation densities with the electron's
// spin density at the nucleus (Zemach, Phys. Rev. 104, 1771 (1956)) gives, to leading order, Delta E = -2 alpha (m_r c/hbar)
// r_Z E_F, the same relative shift for every nS.  r_Z = 1.045(4) fm from electron-proton scattering (Mainz A1 form factors
// with Arrington et al. above Q = 0.7 GeV/c: Distler, Bernauer, Walcher, Phys. Lett. B 696, 343 (2011), Table 2); chosen by
// the author before the run (audit 1330) as the most precise scattering value, Friar and Sick 1.086(12) fm (world e-p data)
// as the variant: CREM_H_ZEMACH_RZ_FM=<fm>.  Not the 1.045(16) fm of Volotka et al. (2005), which is taken from the
// hydrogen hyperfine splitting itself.
inline double hydrogenZemachKHz1330(double fermiKHz) {
    static const bool eides=std::getenv("CREM_H_ZEMACH_EIDES")!=nullptr;
    if(eides) return -60.2;
    static const double rZ=std::getenv("CREM_H_ZEMACH_RZ_FM")
        ? std::atof(std::getenv("CREM_H_ZEMACH_RZ_FM")) : 1.045;   // fm
    const double me=electronMass, mp=1.67262192595e-27, mr=me*mp/(me+mp);
    return -2.0*fineStructureConstant*(mr*speedOfLight/hbar)*(rZ*1.0e-15)*fermiKHz;
}
inline double hydrogenHyperfineTheoryFactor(double semiMajorAxis) {
    static const bool off=std::getenv("CREM_NO_H_HFS_QED")!=nullptr;
    if(off||particleAntiparticlePair()||!(semiMajorAxis>0.0)) return 1.0;
    const double me=std::min(firstMass,secondMass), mp=std::max(firstMass,secondMass);
    // MUONIUM (audit 1253; default, CREM_NO_MU_HFS_QED=1 restores 1161).  Eides, Phys. Lett. B (2019), arXiv:1812.10881:
    // Delta nu = nu_F [1 + F] + weak + th, nu_F = (16/3) alpha^2 (m_e/m_mu)(m_r/m_e)^3 c R_inf (eq. 6, no a_mu); eq. (7)
    // 4 463 302 872 Hz at (m_mu/m_e)_ex = 206.768 277 (eq. 4), moved to the engine mass ratio with the leading sensitivity
    // d ln nu / d ln r = -(1 - 3x/(1 + x)), x = m_e/m_mu.  The model's contact is nu_F |g_mu|/2 |g_e|/2 (audit 1160), so the
    // factor brings it to the theory.  n >= 2 keeps the 1S factor (no muonium D21 source read; no 2S measurement).
    if(std::abs(me-electronMass)<=1.0e-6*electronMass&&std::abs(mp-1.883531627e-28)<=1.0e-6*mp) {
        static const bool noMu=std::getenv("CREM_NO_MU_HFS_QED")!=nullptr;
        if(noMu) return 1.0;
        const double a=fineStructureConstant, x=me/mp, mr=me/(1.0+x);
        const double hPlanck=2.0*pi*hbar, r=1.0/x;
        const double nuF=(8.0/3.0)*a*a*a*a*me*speedOfLight*speedOfLight*x*std::pow(mr/me,3)/hPlanck;   // Hz
        const double theory=4463302872.0*(1.0-(1.0-3.0*x/(1.0+x))*(r/206.768277-1.0));
        const double gMu=std::abs(firstMass>secondMass?firstGFactor:secondGFactor);
        return theory/(nuF*0.5*gMu)/(0.5*std::abs(electronGFactor));
    }
    if(std::abs(me-electronMass)>1.0e-6*electronMass
       ||std::abs(mp-1.67262192595e-27)>1.0e-6*mp) return 1.0;
    const int n=std::max(1,static_cast<int>(std::lround(
        std::sqrt(semiMajorAxis/pairBohrRadius(activePair)))));
    constexpr double fermiKHz=1418840.11, theory1sKHz=1420399.3, d21KHz=48.953, eidesZemachKHz=-60.2;
    // audit 1330: the Eides Zemach term (-60.2 kHz) is replaced by the formula with the measured r_Z.
    const double ratio=(theory1sKHz-eidesZemachKHz+hydrogenZemachKHz1330(fermiKHz)
                        +(n>=2?d21KHz:0.0))/fermiKHz;
    return ratio/(0.5*electronGFactor);
}
inline double spinCouplingEnergy(double semiMajorAxis,double eccentricity,
        Vec3 axis,Vec3 periapsis,const Vec3& firstMoment,
        const Vec3& secondMoment,double orbitalAngularMomentum) {
    // Import 22 (audit 520) before the numerical dipole average it replaces.
    if(qrContactSpinRule())
        if(const auto hfs=pStateHyperfineEnergy(semiMajorAxis,axis,
               firstMoment,secondMoment,orbitalAngularMomentum)) return *hfs;
    const double full=orbitAveragedDipoleEnergy(semiMajorAxis,eccentricity,
        axis,periapsis,firstMoment,secondMoment);
    if(!qrContactSpinRule()) return full;
    const double fermi=(2.0/3.0)*mu0*dot(firstMoment,secondMoment);
    // F BASIN OF A HYDROGEN-LIKE s STATE (audit 739 opt-in; DEFAULT since
    // audit 740 together with the 6j draw of F' at the photon below
    // (photonFDraw); CREM_CLASSICAL_S_TRIPLET=1 restores 739: singlet for
    // cos(s1, s2) < 0, the classical contact cos in [0, 1] otherwise -- no F
    // state).  739 measured that a threshold on the angle alone cannot give the
    // 6j branching (the angle at emission is fixed by the 2p basin), hence the
    // draw at the photon.  F from rule Q as for the p states
    // (import 22): spin lengths hbar (Langer s + 1/2), F = round(|s1^ + s2^|
    // - 1/2) in [0, 1], i.e. F = 0 for cos < -1/2 (isotropic weight 1/4 =
    // QM); the contact with Born's <sigma1.sigma2>_F = -3 / +1 and no
    // tensor part (an s state is isotropic).  Energy only; Ps untouched.
    static const bool sFRule=std::getenv("CREM_CLASSICAL_S_TRIPLET")==nullptr;
    if(sFRule&&gSingletChannelEligible&&!particleAntiparticlePair()
       &&orbitalAngularMomentum<hbar*(1.0-1.0e-9)) {
        const double scale=firstMoment.norm()*secondMoment.norm();
        const double sign=(firstCharge<0.0?-1.0:1.0)*(secondCharge<0.0?-1.0:1.0);
        if(scale>0.0) {
            const int F=sign*dot(firstMoment,secondMoment)/scale<-0.5?0:1;
            return -(2.0/3.0)*mu0*sign*scale*bornSpinDotProduct(F)
                *quiggaRosnerContactDensity(semiMajorAxis,orbitalAngularMomentum)
                *hydrogenHyperfineTheoryFactor(semiMajorAxis);   // audit 1148
        }
    }
    // Singlet of a pair with a channel: the contact energy with Born's
    // triangle, <sigma1.sigma2>_{S=0} = -3 (audit 533; = 3 x the classical
    // antiparallel contact of audit 426 for exactly antiparallel spins).
    if(singletEntanglementEnergy()&&gSingletChannelEligible
       &&spinsAntiparallel(firstMoment,secondMoment))
        return -(2.0/3.0)*mu0*(firstCharge<0.0?-1.0:1.0)
            *(secondCharge<0.0?-1.0:1.0)*firstMoment.norm()*secondMoment.norm()
            *bornSpinDotProduct(0.0)*quiggaRosnerContactDensity(semiMajorAxis,
                                                    orbitalAngularMomentum)
            -0.75*qedHyperfineShiftPerDensity()*quiggaRosnerContactDensity(
                semiMajorAxis,orbitalAngularMomentum)    // audit 575
            +positroniumAlpha6Spin(semiMajorAxis,orbitalAngularMomentum,0,1);   // audit 1014
    // VIRTUAL ANNIHILATION (audit 427, import 16, QED; default,
    // CREM_NO_VIRTUAL_ANNIHILATION_ENERGY=1 removes it).  A particle-
    // antiparticle triplet (C = -1) annihilates virtually into one photon,
    // which raises it by (2 pi alpha hbar^3/(m^2 c)) |psi(0)|^2 -- 3/7 of the
    // leading-order Ps HFS, with no classical counterpart.  With the model's
    // own contact density and singlet rate Gamma_p = 4 pi r_e^2 c n_QR
    // (imports 10, 11) this is hbar Gamma_p/(2 alpha): the same density and
    // cross section, scaled by 1/(2 alpha).  Zero at l >= 1 like the contact.
    const double annihilationShift=
        virtualAnnihilationEnergy()&&gSingletChannelEligible
        &&particleAntiparticlePair()
        &&!spinsAntiparallel(firstMoment,secondMoment)
        ?2.0*pi*fineStructureConstant*hbar*hbar*hbar
            /(firstMass*firstMass*c)
            *quiggaRosnerContactDensity(semiMajorAxis,orbitalAngularMomentum)
        :0.0;
    const double axisNorm=axis.norm();
    const bool isotropic=axisNorm>0.0&&sStateIsotropyActive(
        axis*(orbitalAngularMomentum/axisNorm));
    double tensor=isotropic?0.0:full+fermi
        *orbitAveragedContactDensity(semiMajorAxis,eccentricity);
    // QM SPIN ENERGY OF A TRIPLET P (l >= 1) LEVEL (audit 431, import 18 --
    // since audit 532 one of the three forms of the level energy: classical
    // Breit-Pauli averaged by rule B, J by rule Q;
    // default, CREM_NO_P_STATE_QM_SPIN=1 restores the classical tensor).
    // Two quantum differences from the classical vectors (audit 430): at
    // Langer L the orbit average <r^-3> is (l + 1/2)^-3 instead of
    // [l (l + 1/2)(l + 1)]^-1 (8/9 at l = 1), and a J-coupled state is not a
    // product state -- <S12>(3P0) = -4 where unit vectors reach only [-1, 2].
    // For a particle-antiparticle triplet with a channel the level gets
    //   E_J = a <L.S> + b <S12>,  a = (2g - 1) k hbar^2 <r^-3>/(2 m^2 c^2),
    //   b = (mu0/4 pi) mu1 mu2 <r^-3>,
    // J read from the classical directions with rule Q's lengths (audit
    // 462): |L| = (l + 1/2) hbar, |S| = (S + 1/2) hbar = 3/2 hbar, and
    // |L + S| = (J + 1/2) hbar rounded into [|l - 1|, l + 1] -- the basins
    // then hold the QM weights (2J + 1)/(3(2l + 1)) for isotropic spins
    // (audit 461; the classical |S| <= hbar gave J = l 59 % of the time).
    // CREM_CLASSICAL_J_ROUNDING=1 restores the classical lengths.
    // Energy only; the transport stays classical.
    if(pStateQmSpin()&&gSingletChannelEligible&&particleAntiparticlePair()
       &&orbitalAngularMomentum>=hbar*(1.0-1.0e-9)&&axisNorm>0.0
       &&!spinsAntiparallel(firstMoment,secondMoment)) {
        const double bohr=pairBohrRadius(activePair);
        const double level=std::sqrt(semiMajorAxis/bohr);
        const int l=std::max(1,static_cast<int>(
            std::lround(orbitalAngularMomentum/hbar-0.5)));
        // <r^-3> by Born's central difference of the classical <r^-2>
        // at Langer's L (audit 519): exactly QM's [a_B^3 n^3 l(l + 1/2)
        // (l + 1)]^-1, no longer a separate quantum input of import 18.
        const double r3=bornInverseCubeRadius(semiMajorAxis,(l+0.5)*hbar);
        (void)bohr; (void)level;
        const double g=std::abs(firstGFactor);
        const double soCoefficient=(2.0*g-1.0)*pairCoulombStrength*hbar*hbar
            *r3/(2.0*firstMass*firstMass*c*c);
        const double tensorCoefficient=1.0e-7*firstMoment.norm()
            *secondMoment.norm()*r3;
        const double firstSign=firstCharge<0.0?-1.0:1.0;
        const double secondSign=secondCharge<0.0?-1.0:1.0;
        const Vec3 spin=(firstMoment*(firstSign/firstMoment.norm())
            +secondMoment*(secondSign/secondMoment.norm()))*(0.5*hbar);
        static const bool classicalRounding=
            std::getenv("CREM_CLASSICAL_J_ROUNDING")!=nullptr;
        const double spinNorm=spin.norm();
        const Vec3 total=classicalRounding||!(spinNorm>0.0)
            ?axis*(orbitalAngularMomentum/axisNorm)+spin
            :axis*((l+0.5)*hbar/axisNorm)+spin*(1.5*hbar/spinNorm);
        const int J=std::clamp(static_cast<int>(
            std::lround(total.norm()/hbar-0.5)),std::abs(l-1),l+1);
        double LS=0.5*(J*(J+1.0)-l*(l+1.0)-2.0);
        // <S12> = 6 <(S.r^)^2> - 2 S^2 from the projection rule (audit 521):
        // QM's -2l/(2l + 3), 2, -2(l + 1)/(2l - 1).
        double S12=6.0*spinRadialProjectionSquared(l,2.0,LS)-4.0;
        // CLOSED EXPERIMENT (audit 493; import 19 until 522, opt-in): the
        // latched spin cone replaces the QM <S12> and <L.S> -- lengths qm (sqrt(l(l+1)), sqrt 2, sigma
        // sqrt 3, |J| = sqrt(J(J+1))) or langer (l + 1/2, 3/2, 2, J + 1/2);
        // the L-S angle from J's triangle of those lengths (default) or,
        // with CREM_SPIN_CONE_ANGLE=dynamic, from the current vectors.
        const SpinConeTensorSettings& cone=spinConeTensorSettings();
        if(cone.lengths&&spinNorm>0.0) {
            const bool qm=cone.lengths==1;
            const double Lq=qm?std::sqrt(l*(l+1.0)):l+0.5;
            const double Sq=qm?std::sqrt(2.0):1.5, sigma=qm?std::sqrt(3.0):2.0;
            const double Jq=qm?std::sqrt(J*(J+1.0)):J+0.5;
            const double cosine=cone.dynamicAngle
                ?dot(axis,spin)/(axisNorm*spinNorm)
                :std::clamp((Jq*Jq-Lq*Lq-Sq*Sq)/(2.0*Lq*Sq),-1.0,1.0);
            LS=Lq*Sq*cosine;
            S12=latchedSpinConeTensor(sigma,Sq,cosine,
                cone.latch[std::clamp(J-(l-1),0,2)]);
        }
        tensor=soCoefficient*LS+tensorCoefficient*S12;
        // audit 1014: m alpha^6 of the triplet P_J minus the engine's own a_e beyond strict one loop
        if(positroniumAlpha6Active()) {
            const double a1=fineStructureConstant/(2.0*pi);
            const double g1=std::abs(firstGFactor)/2.0, g2=std::abs(secondGFactor)/2.0;
            tensor+=positroniumAlpha6Spin(semiMajorAxis,orbitalAngularMomentum,1,J)
                -soCoefficient*(1.0-(3.0+4.0*a1)/(2.0*g-1.0))*LS
                -tensorCoefficient*(1.0-(1.0+2.0*a1)/(g1*g2))*S12;
        }
    }
    // audit 575: the QED hyperfine correction, triplet share (with a channel)
    const double qedHyperfine=gSingletChannelEligible
        ?0.25*qedHyperfineShiftPerDensity()*quiggaRosnerContactDensity(
            semiMajorAxis,orbitalAngularMomentum):0.0;
    // audit 1014: S triplet share of the m alpha^6 hyperfine block (with a channel, like 575)
    const double alpha6Triplet=gSingletChannelEligible&&orbitalAngularMomentum<hbar*(1.0-1.0e-9)
        ?positroniumAlpha6Spin(semiMajorAxis,orbitalAngularMomentum,1,1):0.0;
    return tensor-fermi*quiggaRosnerContactDensity(semiMajorAxis,
                                                  orbitalAngularMomentum)
        +annihilationShift+qedHyperfine+alpha6Triplet;
}

// LEVEL ENERGY BEYOND BOHR (audit 429).  The secular ladder is Bohr's
// E(n) = -B/n^2; the spin energy U rides on it (audit 378) and so, since
// 429, does
//   F(a, L) = E_rel + C,
// E_rel the model's own classical Darwin Hamiltonian (kinetic p^4 of both
// particles and the orbit-orbit term) averaged over the Kepler orbit (a, L),
//   E_rel = -(1/m1^3 + 1/m2^3) mu^2 k^2 (4/(a^2 eta) - 3/a^2)/(8 c^2)
//           - mu k^2 (3/(a^2 eta) - 2/a^2)/(2 m1 m2 c^2),  eta = L/sqrt(mu k a)
// (equal masses: alpha^4 m c^2 (11/(64 n^4) - 1/(4 n^3 L/hbar)), audit 363;
// at L = (l + 1/2) hbar it is exactly QM's -1/(2 n^3 (2l + 1)) term), and C
// the S-state contact with no classical counterpart -- IMPORT 17: both
// particles' Darwin terms plus the contact part of the orbit-orbit term,
//   C = pi k hbar^2 n_QR (1/(2 m1^2) + 1/(2 m2^2) + 1/(m1 m2))/c^2,
// alpha^4 m c^2/(4 n^3) for Ps (audit 428: 1S-2S residual 78 -> 1.5 GHz);
// zero at l >= 1 with n_QR.  For hydrogen E_rel + C at Langer L is the
// Dirac S level.  CREM_NO_FINE_STRUCTURE_ENERGY=1 drops F,
// CREM_NO_S_CONTACT_ENERGY=1 drops C only.
// EXACT SOMMERFELD REMAINDER (audit 810, default; CREM_NO_SOMMERFELD_EXACT=1
// restores the level energy before 810 bit for bit).  Audits 808-809 showed
// that the integrated orbit of the engine carries the full Sommerfeld torus
// energy: the apsidal precession integrated over L along J_r + L = 2 hbar
// gives E(2, 2) - E(2, 1) = 10943.7009 MHz, the reduced-mass Sommerfeld/Dirac
// value 10943.6881 (5/8 alpha^2 term in 103 +- 1.4 %), while the level energy
// below stopped at alpha^4.  For a pair that is not particle-antiparticle the
// level energy therefore carries
//   R(a, L) = E_S(n, L) - [-mu c^2 alpha^2/(2 n^2) - mu c^2 alpha^4 (n/L - 3/4)/(2 n^4)],
//   E_S = mu c^2 [(1 + alpha^2/(n - L + sqrt(L^2 - alpha^2))^2)^(-1/2) - 1],
// n = sqrt(mu k a)/hbar, L in hbar -- the torus energy of the 794/795 start
// minus its expansion to alpha^4 (alpha^6 and beyond); the engine's own
// alpha^4 terms (Breit recoil) are kept.  Recoil at alpha^6 m/M is left out.
// Positronium unchanged (Sommerfeld's k does not apply there, audit 514).
inline double sommerfeldExactRemainder(double semiMajorAxis,
                                       double orbitalAngularMomentum) {
    static const bool off=std::getenv("CREM_NO_SOMMERFELD_EXACT")!=nullptr;
    if(off||particleAntiparticlePair()||!(semiMajorAxis>0.0)
       ||!(orbitalAngularMomentum>0.0)) return 0.0;
    const double mu=firstMass*secondMass/(firstMass+secondMass);
    const double k=pairCoulombStrength, alpha=k/(hbar*c), a2=alpha*alpha;
    const double n=std::sqrt(mu*k*semiMajorAxis)/hbar;
    const double L=orbitalAngularMomentum/hbar;
    if(!(L*L>a2)) return 0.0;
    const double den=n-L+std::sqrt(L*L-a2);
    if(!(den>0.0)) return 0.0;
    const double x=a2/(den*den), root=std::sqrt(1.0+x);
    const double mc2=mu*c*c;
    const double exact=-mc2*x/(root*(1.0+root));   // mc2 (1/sqrt(1+x) - 1), stable
    const double series=-mc2*a2/(2.0*n*n)
        -mc2*a2*a2*(n/L-0.75)/(2.0*n*n*n*n);
    return exact-series;
}
inline double breitLevelFineStructureEnergy(double semiMajorAxis,
                                            double orbitalAngularMomentum) {
    static const bool off=std::getenv("CREM_NO_FINE_STRUCTURE_ENERGY")!=nullptr;
    static const bool noContact=std::getenv("CREM_NO_S_CONTACT_ENERGY")!=nullptr;
    if(off||!(semiMajorAxis>0.0)||!(orbitalAngularMomentum>0.0)) return 0.0;
    const double m1=firstMass, m2=secondMass, mu=m1*m2/(m1+m2);
    const double k=pairCoulombStrength, a=semiMajorAxis;
    // SOMMERFELD k = 1 FOR THE S BAND (audit 517, import 21 extended to
    // l = 0, all pairs; default, CREM_NO_SOMMERFELD_S=1 restores import 17).
    // Since E_rel = A + B/L and the contact C = -B/(2L) (E_rel(1/2) + C(1/2)
    // = E_rel(1) for every pair, e+e- included, the 1/(m1 m2) term too),
    // import 17 is the Darwin energy at k = j + 1/2 = 1, Sommerfeld's
    // original k of the s orbits.  For 0 < L < hbar: F = E_rel(a, hbar) --
    // the same on the ladder (L = hbar/2), no 1/(2L) slope in the band and
    // no jump at L = hbar (below hbar the S state had the k = 2 energy).  The
    // S orbit keeps two lengths: hbar/2 for n_QR (spin contact, annihilation,
    // HFS), k = 1 for the relativistic energy.
    static const bool sommerfeldS=std::getenv("CREM_NO_SOMMERFELD_S")==nullptr;
    if(sommerfeldS&&!noContact&&orbitalAngularMomentum<hbar*(1.0-1.0e-9))
        return breitLevelFineStructureEnergy(semiMajorAxis,hbar);
    const double eta=std::min(1.0,orbitalAngularMomentum/std::sqrt(mu*k*a));
    const double kinetic=-(1.0/(m1*m1*m1)+1.0/(m2*m2*m2))*mu*mu*k*k
        *(4.0/(a*a*eta)-3.0/(a*a))/(8.0*c*c);
    const double orbitOrbit=-mu*k*k*(3.0/(a*a*eta)-2.0/(a*a))
        /(2.0*m1*m2*c*c);
    const double contact=noContact?0.0
        :pi*k*hbar*hbar*quiggaRosnerContactDensity(a,orbitalAngularMomentum)
         *(0.5/(m1*m1)+0.5/(m2*m2)+1.0/(m1*m2))/(c*c);
    return kinetic+orbitOrbit+contact
        +sommerfeldExactRemainder(semiMajorAxis,orbitalAngularMomentum);
}
// SPIN-INDEPENDENT m alpha^5 BLOCK OF POSITRONIUM (audit 720, import 24 under
// principle IV: QED numbers from the literature, family of import 11; default,
// CREM_NO_PS_LAMB=1 removes it, CREM_LO_QED=1 too -- it is beyond one loop's
// leading order like the rest of 575).  Pineda & Soto, PRD 59, 016005 (1998),
// eq. (3.8), the part without spin (as Fulton & Martin 1954), P = m c^2 a^4/8:
//   l = 0:  -P (2a/3pi)/n^3 [9 ln a + 7 ln n + 8 ln k0 - 14 ln 2 - 49/15
//                            - 7 (H_n + (n - 1)/(2n))]
//   l > 0:  -P (16a/3pi)/n^3 [ln k0 + 7/(16 l (l + 1)(2l + 1))]
// plus, in S states, (3/4) T_n with T_n = P (2a/pi)(-32/9 - 2 ln 2)/n^3, the
// one-loop HFS term of (3.8): the engine splits it centre-of-gravity (575:
// triplet +T/4, singlet -3T/4), the formula gives the triplet T and the
// singlet 0, so both S states move by 3T/4 and the HFS split stays.  Audit 640
// checked the formula on 1^3S1 - 2^3S1 (-1501.44 MHz = Karshenboim 2004) and
// found exactly this block missing in n = 2 (-266.04 MHz in every interval).
// Bethe logarithms: bethe_logarithms.hpp (n <= 30; above, the n = 30 row).
// n and l are the level's integers: n = round(sqrt(a/a_B)), l = 0 below hbar,
// else round(L/hbar - 1/2) -- exact on the ladder, constant inside one n
// between levels.
inline double positroniumLambShift(double semiMajorAxis,
                                   double orbitalAngularMomentum) {
    static const bool off=std::getenv("CREM_NO_PS_LAMB")!=nullptr;
    if(off||!qedHigherOrder()||!particleAntiparticlePair()
       ||std::abs(firstMass-electronMass)>1.0e-6*electronMass
       ||!(semiMajorAxis>0.0)||!(orbitalAngularMomentum>0.0)) return 0.0;
    const int n=std::max(1,static_cast<int>(std::lround(
        std::sqrt(semiMajorAxis/pairBohrRadius(activePair)))));
    const bool sBand=orbitalAngularMomentum<hbar*(1.0-1.0e-9);
    if(!sBand&&n==1) return 0.0;   // no l >= 1 level at n = 1
    const int l=sBand?0:std::clamp(static_cast<int>(
        std::lround(orbitalAngularMomentum/hbar-0.5)),1,n-1);
    const int nt=std::min(n,betheLogarithmMaxN);
    const double lnk0=betheLogarithmTable[betheLogarithmIndex(nt,std::min(l,nt-1))];
    const double a=fineStructureConstant, P=firstMass*c*c*a*a*a*a/8.0;
    const double n3=static_cast<double>(n)*n*n;
    // audit 1014: centre of gravity of the m alpha^6 block of (n, l) (spin rest in spinCouplingEnergy)
    const double alpha6=positroniumAlpha6Active()
        ?firstMass*c*c*std::pow(a,6)*positroniumAlpha6Centroid(n,l):0.0;
    if(l==0) {
        double harmonic=0.0;
        for(int k=1;k<=n;++k) harmonic+=1.0/k;
        const double spinless=-(2.0*a/(3.0*pi))/n3*(9.0*std::log(a)
            +7.0*std::log(static_cast<double>(n))+8.0*lnk0-14.0*std::log(2.0)
            -49.0/15.0-7.0*(harmonic+(n-1.0)/(2.0*n)));
        const double convention=1.5*(a/pi)*(-32.0/9.0-2.0*std::log(2.0))/n3;
        return P*(spinless+convention)+alpha6;
    }
    return P*(-(16.0*a/(3.0*pi))/n3*(lnk0+7.0/(16.0*l*(l+1.0)*(2.0*l+1.0))))+alpha6;
}
// HYDROGEN LAMB SHIFT (audit 721, import 25 under principle IV, family of
// import 11; default, CREM_NO_H_LAMB=1 removes it, CREM_LO_QED=1 too).  Only
// an electron (positron) bound to a proton (antiproton); since 1161 also to an antimuon (muon), see qedNucleusGate.  CODATA 2006 theory
// of hydrogen levels (Mohr, Taylor, Newell, RMP 80, 633 (2008)), Z = 1,
// x = m_r/m_e, r = m_e/m_p, Lr = ln[(m_e/m_r) a^-2], in units of m_e c^2:
//   SE  (a/pi) a^4/n^3 x^3 [(4/3) Lr d + (10/9) d - (4/3) ln k0
//                           + (139/32 - 2 ln 2) pi a d]          (19)-(21)
//   VP  (a/pi) a^4/n^3 x^3 [-4/15 + (5 pi/48) a] d                (22)-(25)
//   2L  (a/pi)^2 a^4/n^3 x^3 B40 d, B40 = (3pi^2/2) ln 2 - 10pi^2/27
//       - 2179/648 - (9/4) zeta(3)                                (29)-(31)
//   ES  x^3 r a^5/(pi n^3) [(1/3) d ln a^-2 - (8/3) ln k0 - (1/9) d
//       - (7/3) a_n - 2 d (mp^2 ln(me/mr) - me^2 ln(mp/mr))/(mp^2 - me^2)]
//                                                         (11)-(12), Salpeter
//   RR  x^3 r a^6/(pi^2 n^3) [6 zeta(3) - 2pi^2 ln 2 + 35pi^2/36 - 448/27
//       + (2/3) pi a ln^2 a^-2] d                                       (56)
//   NS  (2/3) x^3 a^2/n^3 (a R_p/lambdabar_C)^2 d, R_p = 0.84087 fm
//       (Antognini et al., Science 339, 417 (2013); a measured input)  (51)
// d = delta_l0.  The magnetic-moment term -1/[2 kappa (2l + 1)] of A40 (and
// its two-loop line in B40) is NOT here: the engine has it since 516 through
// lambda = |g| - 1 in import 21 with the measured a_e.  Omitted: a (Z a)^6
// and higher (1S about -3 MHz), B50 and beyond, recoil D60, nuclear
// polarization.  n, l as in positroniumLambShift; Bethe logarithms the same
// table.  j-independent, so it is added at Langer's L_l and kept out of the
// Sommerfeld interpolation (sommerfeldLevelFineStructureEnergy).
// HYDROGEN QED BEYOND IMPORT 25 (audit 1013, part of import 25; default, CREM_NO_H_LAMB6=1 restores 721 - 1012).  CODATA 2010
// theory of H levels (Mohr, Taylor, Newell, RMP 84, 1527 (2012), eqs. 36-80, tables V-X), Z = 1, x = m_r/m_e, Lr as below, units
// m_e c^2:  SE (a/pi) a^6/n^3 x^3 [A62 Lr^2 + A61 Lr + G_SE];  VP (a/pi) a^6/n^3 x^3 [V61 Lr + G_VP + Wichmann-Kroll];
// two loops (a/pi)^2 a^4/n^3 x^3 [B50 a + a^2 (B63 Lr^3 + B62 Lr^2 + B61 Lr + B60)];  three loops (a/pi)^3 a^4/n^3 x^3 C40 (S);
// recoil (m_e/m_p) a^6/n^3 [D60 + D72 a Lr^2];  nuclear size beyond leading order (C_eta, C_theta; P1/2), E_NSE, E_NVP, nuclear
// self-energy, muonic + hadronic VP, proton polarizability.  Tables at n = 1, 2, 3, 4, 6, 8 (S), 2, 4 (P), D at 4, 6, 8, 12:
// linear in n between them, end values beyond.  l >= 1: j2 = 0 -> (2j + 1)-weighted j average (hydrogenLambShift knows no j);
// j2 = 2j -> that j (audit 1027: the split is added by sommerfeldLevelFineStructureEnergy at rule Q's k = j + 1/2; 2P1/2 +0.006937,
// 2P3/2 -0.003468 MHz from the average; CREM_H_LAMB6_J_AVG=1 restores 1013).  Offline check: audits/data/section-1013/ana1013.py.
// QED NUCLEUS GATE (audit 1161; default, CREM_NO_MU_LAMB=1 restores 1160).  Import 25 (and its alpha (Z alpha)^6 part, j split,
// leading-order anomalous part) for an electron (positron) bound to a proton (antiproton) or, since 1161, to an antimuon (muon):
// the CODATA formulas are general in the masses (x = m_r/m_e, r = m_e/M, Salpeter with M); a muon is point-like, so the nuclear-size
// terms (R_p, C_eta, C_theta) and the proton polarizability are dropped (pointNucleus).  No muonium-specific higher recoil terms.
inline bool qedNucleusGate(double me,double mh,bool& pointNucleus) {
    static const bool noMu=std::getenv("CREM_NO_MU_LAMB")!=nullptr;
    pointNucleus=false;
    if(std::abs(me-electronMass)>1.0e-6*electronMass) return false;
    if(std::abs(mh-1.67262192595e-27)<=1.0e-6*mh) return true;
    if(!noMu&&std::abs(mh-1.883531627e-28)<=1.0e-6*mh) { pointNucleus=true; return true; }
    return false;
}
inline double hydrogenQedAlpha6(int n,int l,double lnk0,double x,double r,double Lr,int jTwice=0,bool pointNucleus=false) {
    static const bool off=std::getenv("CREM_NO_H_LAMB6")!=nullptr;
    if(off) return 0.0;
    const double a=fineStructureConstant, x3=x*x*x, n3=static_cast<double>(n)*n*n, d=l==0?1.0:0.0;
    const double ln2=std::log(2.0), z3=1.2020569031595942, z5=1.0369277551433699, gam=0.5772156649015329;
    const double a4c=0.5174790616738994;
    double harm=0.0; for(int k=1;k<=n;++k) harm+=1.0/k;
    const double psi=-gam+harm-1.0/n;
    struct Row { int n; double v; };
    const auto interp=[n](std::initializer_list<Row> rows) {
        const Row* b=rows.begin(); const Row* e=rows.end();
        if(n<=b->n) return b->v;
        if(n>=(e-1)->n) return (e-1)->v;
        for(const Row* p=b;p+1<e;++p)
            if(n>=p->n&&n<=(p+1)->n) return p->v+((p+1)->v-p->v)*(n-p->n)/double((p+1)->n-p->n);
        return (e-1)->v;
    };
    // per-j values; for l >= 1 averaged below with weights (2j + 1)
    const auto one=[&](int j2) {
        double gse=0.0, gvp=0.0, b61=0.0, b60=0.0;
        if(l==0) {
            gse=interp({{1,-30.290240},{2,-31.185150},{3,-31.047700},{4,-30.9120},{6,-30.711},{8,-30.606}});
            gvp=interp({{1,-0.618724},{2,-0.808872},{3,-0.814530},{4,-0.806579},{6,-0.791450},{8,-0.781197}});
            b61=interp({{1,48.95859024},{2,41.06216431},{3,38.904222},{4,37.909514},{6,36.963391},{8,36.504940}});
            b60=interp({{1,-81.3},{2,-66.2},{3,-63.0},{4,-61.3},{6,-59.3},{8,-58.3}});
        } else if(l==1) {
            gse=j2==1?interp({{2,-0.97350},{4,-1.1640}}):interp({{2,-0.48650},{4,-0.6090}});
            gvp=j2==1?interp({{2,-0.064006},{4,-0.080007}}):interp({{2,-0.014132},{4,-0.017666}});
            b61=interp({{2,0.004400847},{4,-0.000525776}});
            b60=j2==1?interp({{2,-1.6},{4,-2.1}}):interp({{2,-1.7},{4,-2.2}});
        } else if(l==2) {
            gse=j2==3?interp({{8,0.007940},{12,0.009130}}):interp({{4,0.03163},{6,0.03417},{8,0.03484},{12,0.03512}});
        }
        double A61, A62;
        if(l==0) { A61=4.0*harm+28.0/3.0*ln2-4.0*std::log(double(n))-601.0/180.0-77.0/(45.0*n*n); A62=-1.0; }
        else {
            A61=(96.0*n*n-32.0*l*(l+1.0))/(3.0*n*n*(2*l-1.0)*(2.0*l)*(2*l+1.0)*(2*l+2.0)*(2*l+3.0));
            if(l==1) A61+=(1.0-1.0/(double(n)*n))*(2.0/15.0+(j2==1?1.0/3.0:0.0));
            A62=0.0;
        }
        const double se=(a/pi)*std::pow(a,6)/n3*x3*(A62*Lr*Lr+A61*Lr+gse);
        const double gvpr=((19.0/45.0-pi*pi/27.0)+(1.0/16.0-31.0*pi*pi/2880.0)*pi*a)*d;
        const double vp=(a/pi)*std::pow(a,6)/n3*x3*(-2.0/15.0*d*Lr+gvp+gvpr);
        const double B62=l==0?16.0/9.0*(71.0/60.0-ln2+gam+psi-std::log(double(n))-1.0/n+1.0/(4.0*n*n))
            :l==1?4.0/27.0*(double(n)*n-1.0)/(double(n)*n):0.0;
        const double two=(a/pi)*(a/pi)*std::pow(a,4)/n3*x3*(-21.55447*d*a
            +a*a*(-8.0/27.0*d*Lr*Lr*Lr+B62*Lr*Lr+b61*Lr+b60));
        const double C40=(-568.0*a4c/9.0+85.0*z5/24.0-121.0*pi*pi*z3/72.0-84071.0*z3/2304.0-71.0*std::pow(ln2,4)/27.0
            -239.0*pi*pi*ln2*ln2/135.0+4787.0*pi*pi*ln2/108.0+1591.0*std::pow(pi,4)/3240.0-252251.0*pi*pi/9720.0
            +679441.0/93312.0)*d;
        const double three=std::pow(a/pi,3)*std::pow(a,4)/n3*x3*C40;
        const double D60=l==0?4.0*ln2-3.5:(3.0-l*(l+1.0)/(double(n)*n))*2.0/((4.0*l*l-1.0)*(2.0*l+3.0));
        const double D72=l==0?-11.0/(60.0*pi):0.0;
        const double rec=r*std::pow(a,6)/n3*(D60+D72*a*Lr*Lr);
        const double Rp=0.84087e-15, lamC=hbar/(electronMass*c);
        const double ens=pointNucleus?0.0:(2.0/3.0)*x3*a*a/n3*std::pow(a*Rp/lamC,2);   // 1161: point muon
        double ns=0.0;
        if(l==0&&!pointNucleus) {
            const double rho=x*(Rp/lamC)*a;
            ns=ens*(-1.7*rho-(std::log(rho/n)+psi+gam-(5.0*n+9.0)*(n-1.0)/(4.0*n*n)-0.47)*a*a)
               +(4.0*ln2-23.0/4.0)*a*a*ens+0.75*a*a*ens;
        } else if(l==1&&j2==1) ns=ens*a*a*(double(n)*n-1.0)/(4.0*n*n);
        const double sen=4.0*a*std::pow(a,4)/(3.0*pi*n3)*x3*r*r*(std::log(1.0/(r*x*a*a))*d-lnk0);
        const double mmu=206.7682830;
        const double muvp=(a/pi)*std::pow(a,4)/n3*(-4.0/15.0)*d/(mmu*mmu)*x3*1.671;
        const double pol=pointNucleus?0.0:-0.070e3/n3*d*(2.0*pi*hbar)/(electronMass*c*c);   // 1161
        return se+vp+two+three+rec+ns+sen+muvp+pol;
    };
    if(l==0) return one(1);
    if(jTwice==2*l-1||jTwice==2*l+1) return one(jTwice);
    return (2.0*l*one(2*l-1)+(2.0*l+2.0)*one(2*l+1))/(4.0*l+2.0);
}
// j split of the alpha (Z alpha)^6 terms (audit 1027): mc^2 [alpha6(j) - alpha6(j average)] for hydrogen at l >= 1, k = j + 1/2
// in hbar from rule Q; zero for S states, other pairs, and with CREM_H_LAMB6_J_AVG=1 (state of 1013).
inline double hydrogenAlpha6JSplit(double semiMajorAxis,int l,double kHbar) {
    static const bool avg=std::getenv("CREM_H_LAMB6_J_AVG")!=nullptr||std::getenv("CREM_NO_H_LAMB")!=nullptr;
    if(avg||l<1||!qedHigherOrder()||particleAntiparticlePair()||!(semiMajorAxis>0.0)) return 0.0;
    const double me=std::min(firstMass,secondMass), mp=std::max(firstMass,secondMass);
    bool pointNucleus=false; if(!qedNucleusGate(me,mp,pointNucleus)) return 0.0;   // 1161
    const int n=std::max(1,static_cast<int>(std::lround(
        std::sqrt(semiMajorAxis/pairBohrRadius(activePair)))));
    if(l>n-1) return 0.0;
    const int k=static_cast<int>(std::lround(kHbar/hbar));
    if(k!=l&&k!=l+1) return 0.0;
    const int nt=std::min(n,betheLogarithmMaxN);
    const double lnk0=betheLogarithmTable[betheLogarithmIndex(nt,std::min(l,nt-1))];
    const double a=fineStructureConstant;
    const double mr=me*mp/(me+mp), x=mr/me, r=me/mp, Lr=std::log(1.0/(x*a*a));
    return electronMass*c*c*(hydrogenQedAlpha6(n,l,lnk0,x,r,Lr,2*k-1,pointNucleus)-hydrogenQedAlpha6(n,l,lnk0,x,r,Lr,0,pointNucleus));
}
inline double hydrogenLambShift(double semiMajorAxis,
                                double orbitalAngularMomentum) {
    static const bool off=std::getenv("CREM_NO_H_LAMB")!=nullptr;
    if(off||!qedHigherOrder()||particleAntiparticlePair()
       ||!(semiMajorAxis>0.0)||!(orbitalAngularMomentum>0.0)) return 0.0;
    const double me=std::min(firstMass,secondMass), mp=std::max(firstMass,secondMass);
    bool pointNucleus=false; if(!qedNucleusGate(me,mp,pointNucleus)) return 0.0;   // 1161
    const int n=std::max(1,static_cast<int>(std::lround(
        std::sqrt(semiMajorAxis/pairBohrRadius(activePair)))));
    const bool sBand=orbitalAngularMomentum<hbar*(1.0-1.0e-9);
    if(!sBand&&n==1) return 0.0;
    const int l=sBand?0:std::clamp(static_cast<int>(
        std::lround(orbitalAngularMomentum/hbar-0.5)),1,n-1);
    const int nt=std::min(n,betheLogarithmMaxN);
    const double lnk0=betheLogarithmTable[betheLogarithmIndex(nt,std::min(l,nt-1))];
    const double a=fineStructureConstant, mc2=electronMass*c*c;
    const double mr=me*mp/(me+mp), x=mr/me, r=me/mp, x3=x*x*x;
    const double n3=static_cast<double>(n)*n*n, d=l==0?1.0:0.0;
    const double zeta3=1.2020569031595942, ln2=std::log(2.0);
    const double La=std::log(1.0/(a*a)), Lr=std::log(1.0/(x*a*a));
    const double a4=a*a*a*a, a5=a4*a, a6=a5*a;
    const double se=(a/pi)*a4/n3*x3*((4.0/3.0)*Lr*d+(10.0/9.0)*d
        -(4.0/3.0)*lnk0+(139.0/32.0-2.0*ln2)*pi*a*d);
    const double vp=(a/pi)*a4/n3*x3*(-4.0/15.0+5.0*pi/48.0*a)*d;
    const double b40=1.5*pi*pi*ln2-10.0*pi*pi/27.0-2179.0/648.0-2.25*zeta3;
    const double twoLoop=(a/pi)*(a/pi)*a4/n3*x3*b40*d;
    double an;
    if(l==0) {
        double harmonic=0.0;
        for(int k=1;k<=n;++k) harmonic+=1.0/k;
        an=-2.0*(std::log(2.0/n)+harmonic+1.0-1.0/(2.0*n));
    } else an=1.0/(l*(l+1.0)*(2.0*l+1.0));
    const double M=mp/me;   // masses in units of m_e: me = 1, mr = x
    const double salpeter=x3*r*a5/(pi*n3)*((1.0/3.0)*d*La-(8.0/3.0)*lnk0
        -(1.0/9.0)*d-(7.0/3.0)*an
        -2.0*d*(M*M*std::log(1.0/x)-std::log(M/x))/(M*M-1.0));
    const double radiativeRecoil=x3*r*a6/(pi*pi*n3)*(6.0*zeta3-2.0*pi*pi*ln2
        +35.0*pi*pi/36.0-448.0/27.0+(2.0/3.0)*pi*a*La*La)*d;
    const double protonRadius=0.84087e-15, lambdaC=hbar/(electronMass*c);
    const double size=pointNucleus?0.0:(2.0/3.0)*x3*a*a/n3*std::pow(a*protonRadius/lambdaC,2)*d;   // 1161: point muon
    return mc2*(se+vp+twoLoop+salpeter+radiativeRecoil+size
        +hydrogenQedAlpha6(n,l,lnk0,x,r,Lr,0,pointNucleus));   // audit 1013, 1161
}
// IMPORT 27 -- ELECTRON VACUUM POLARIZATION WITH THE QM DENSITY IN MUONIC HYDROGEN (audit 1289; default, CREM_NO_MU_VP=1 restores
// 1288).  For mu- p (and mu+ pbar) the e+e- loop has the range lambdabar_e / 2 ~ 193 fm, comparable to the n = 2 orbit (a = 1139 fm):
// the contact form of import 25 gives 3.5 x, the time average on the Langer orbit +10.8 % (audit 1288), so the level carries the
// Uehling potential averaged with the hydrogen-like density (reduced mass):
//   V_U(r) = -(alpha hbar c / r)(2 alpha / 3 pi) int_1^inf du e^{-2 u r / lambdabar_e} (1 + 1/(2u^2)) sqrt(u^2 - 1)/u^2,
// <e^{-beta r}/r>_nl in closed form from the Laguerre polynomial, the u integral by Gauss-Legendre in theta (u = 1/sin theta);
// plus the finite proton size (2/3) alpha hbar c R_p^2 / (a_B^3 n^3) at l = 0 with import 25's R_p = 0.84087 fm (taken from muonic
// hydrogen itself: a comparison of the full Lamb shift with CREMA is circular through this term).  One loop only: no Kallen-Sabry,
// no muon self-energy, no higher recoil (~1 meV of 206 in the 2S - 2P).  n > 12: the n = 12 value x (12/n)^3.  Spin-independent.
inline double uehlingHydrogenicExpectation(int n,int l,double bohr,double lambdaE) {
    // <e^{-beta r}/r> for R_nl = N rho^l L^{2l+1}_{n-l-1}(rho) e^{-rho/2}, rho = 2r/(n a)
    const int m=n-l-1;
    std::vector<double> coef(m+1);
    const auto binom=[](int top,int bottom){ double v=1.0; for(int i=1;i<=bottom;++i) v=v*(top-bottom+i)/i; return v; };
    double kf=1.0;
    for(int k=0;k<=m;++k){ if(k>0) kf*=k; coef[k]=((k%2)?-1.0:1.0)*binom(n+l,m-k)/kf; }
    std::vector<double> q(2*m+1,0.0);
    for(int i=0;i<=m;++i) for(int j=0;j<=m;++j) q[i+j]+=coef[i]*coef[j];
    double nfac=1.0; for(int i=1;i<=m;++i) nfac*=i;
    double dfac=1.0; for(int i=1;i<=n+l;++i) dfac*=i;
    const double na=n*bohr, norm2=std::pow(2.0/na,3)*nfac/(2.0*n*dfac);
    const auto expectation=[&](double beta){
        const double g=1.0+0.5*beta*na; double s=0.0;
        for(int k=0;k<=2*m;++k){ const int p=k+2*l+1; double f=1.0; for(int i=2;i<=p;++i) f*=i; s+=q[k]*f/std::pow(g,p+1); }
        return norm2*0.25*na*na*s; };
    // u = 1/sin(theta), theta in (0, pi/2]: du (1 + 1/(2u^2)) sqrt(u^2 - 1)/u^2 = (1 + sin^2/2) cos^2 / sin dtheta
    static const double x[16]={0.0483076656877383,0.1444719615827965,0.2392873622521371,0.3318686022821277,
        0.4213512761306353,0.5068999089322294,0.5877157572407623,0.6630442669302152,0.7321821187402897,
        0.7944837959679424,0.8493676137325700,0.8963211557660521,0.9349060759377397,0.9647622555875064,
        0.9856115115452684,0.9972638618494816};
    static const double w[16]={0.0965400885147278,0.0956387200792749,0.0938443990808046,0.0911738786957639,
        0.0876520930044038,0.0833119242269467,0.0781938957870703,0.0723457941088485,0.0658222227763618,
        0.0586840934785355,0.0509980592623762,0.0428358980222267,0.0342738629130214,0.0253920653092621,
        0.0162743947309057,0.0070186100094701};
    double sum=0.0; const int panels=16; const double h=0.5*pi/panels;
    for(int pnl=0;pnl<panels;++pnl){ const double mid=(pnl+0.5)*h, half=0.5*h;
        for(int i=0;i<16;++i) for(int sgn=-1;sgn<=1;sgn+=2){
            const double th=mid+sgn*half*x[i], s=std::sin(th), co=std::cos(th);
            sum+=half*w[i]*(1.0+0.5*s*s)*co*co/s*expectation(2.0/(lambdaE*s)); } }
    return sum;
}
// Audit 1290: also true muonium mu+ mu- (particle-antiparticle pair of muon mass; point-like, no size term; CREM_NO_MUMU_VP=1
// restores 1289).  No measurement exists -- a forecast.
inline double muonicVacuumPolarization(double semiMajorAxis,double orbitalAngularMomentum) {
    static const bool off=std::getenv("CREM_NO_MU_VP")!=nullptr;
    static const bool offMuMu=std::getenv("CREM_NO_MUMU_VP")!=nullptr;
    if(!(semiMajorAxis>0.0)||!(orbitalAngularMomentum>0.0)) return 0.0;
    const double ml=std::min(firstMass,secondMass), mh=std::max(firstMass,secondMass);
    const bool muMu=particleAntiparticlePair()&&std::abs(ml-1.883531627e-28)<=1.0e-6*ml;
    if(muMu?offMuMu:(off||particleAntiparticlePair())) return 0.0;
    if(!muMu&&(std::abs(ml-1.883531627e-28)>1.0e-6*ml||std::abs(mh-1.67262192595e-27)>1.0e-6*mh)) return 0.0;
    const double bohr=pairBohrRadius(activePair);
    const int n=std::max(1,static_cast<int>(std::lround(std::sqrt(semiMajorAxis/bohr))));
    const bool sBand=orbitalAngularMomentum<hbar*(1.0-1.0e-9);
    if(!sBand&&n==1) return 0.0;
    const int l=sBand?0:std::clamp(static_cast<int>(std::lround(orbitalAngularMomentum/hbar-0.5)),1,n-1);
    const int nc=std::min(n,12), lc=std::min(l,nc-1);
    const double ahc=coulombConstant*elementaryCharge*elementaryCharge, lambdaE=hbar/(electronMass*c);
    double e=-ahc*(2.0*fineStructureConstant/(3.0*pi))*uehlingHydrogenicExpectation(nc,lc,bohr,lambdaE);
    if(l==0&&!muMu) e+=(2.0/3.0)*ahc*0.84087e-15*0.84087e-15/(bohr*bohr*bohr*nc*nc*nc);
    return n>12?e*std::pow(12.0/n,3):e;
}
inline double levelFineStructureEnergy(double semiMajorAxis,
                                       double orbitalAngularMomentum) {
    static const bool off=std::getenv("CREM_NO_FINE_STRUCTURE_ENERGY")!=nullptr;
    if(off) return 0.0;
    return breitLevelFineStructureEnergy(semiMajorAxis,orbitalAngularMomentum)
        +positroniumLambShift(semiMajorAxis,orbitalAngularMomentum)
        +hydrogenLambShift(semiMajorAxis,orbitalAngularMomentum)
        +muonicVacuumPolarization(semiMajorAxis,orbitalAngularMomentum);   // import 27, audit 1289
}
// SOMMERFELD k = j + 1/2 (audit 515, import 21 -- since audit 532 part of import
// 18: lambda [F(k) - F(L_l)] is the Breit-Pauli spin-orbit with the recoil term to
// (m/M)^2; default since 516,
// CREM_NO_SOMMERFELD_J=1 restores F(a, L)).  For a pair that is not
// particle-antiparticle (hydrogen, muonium) at l >= 1 the level energy F is
// taken at |J| = k hbar instead of L: the classical relativistic Kepler
// energy at Sommerfeld's k = j + 1/2 is Dirac's level to order alpha^4
// (audit 513: 2P3/2 - 2P1/2 10943.3 MHz vs measured 10969.05).  j from the
// classical directions with rule Q's lengths: |L| = (l + 1/2) hbar,
// |s| = hbar (spin of the lighter particle, s = sign(q) m^),
// k = round(|L + s|/hbar) in [l, l + 1] -- threshold cos(L, s) = -1/(2l + 1),
// isotropic basins (2j + 1)/(2(2l + 1)).  The assignment of k to |J| is the
// import; S states keep Langer + contact (import 17), equal to F(k = 1).
// Not for e+e- (audit 514: S ~ L there).  Energy only; the transport stays
// classical.  Returns L when off.
inline bool sommerfeldJEnabled() {
    static const bool on=std::getenv("CREM_NO_SOMMERFELD_J")==nullptr;
    return on;
}
inline double sommerfeldLevelAngularMomentum(Vec3 axis,
        const Vec3& firstMoment,const Vec3& secondMoment,
        double orbitalAngularMomentum) {
    const double axisNorm=axis.norm();
    if(!sommerfeldJEnabled()||particleAntiparticlePair()||!(axisNorm>0.0)
       ||orbitalAngularMomentum<hbar*(1.0-1.0e-9))
        return orbitalAngularMomentum;
    const bool firstLighter=firstMass<secondMass;
    const Vec3& moment=firstLighter?firstMoment:secondMoment;
    const double charge=firstLighter?firstCharge:secondCharge;
    const double momentNorm=moment.norm();
    if(!(momentNorm>0.0)) return orbitalAngularMomentum;
    const int l=std::max(1,static_cast<int>(
        std::lround(orbitalAngularMomentum/hbar-0.5)));
    const Vec3 total=axis*((l+0.5)*hbar/axisNorm)
        +moment*((charge<0.0?-1.0:1.0)*hbar/momentNorm);
    const int k=std::clamp(static_cast<int>(std::lround(total.norm()/hbar)),
                           l,l+1);
    return k*hbar;
}
// SPIN-ORBIT FROM PRECESSION (audit 763; opt-in CREM_LS_FROM_PRECESSION=1).
// The j-dependent part of the level energy of a pair that is not particle-antiparticle at l >= 1, taken from the
// spin precession (BMT with Thomas; audits 761-762) instead of Sommerfeld's lambda [F(k) - F(L_l)]:
//   E_LS = [(g - 1) + g m/M] (alpha hbar c)/(2 m^2 c^2) <r^-3> hbar^2 c_LS,   c_LS = (k^2 - (l + 1/2)^2)/2 - 3/8 (k in hbar),
// m, g -- lighter particle, M -- heavier.  c_LS is L.S from the EBK lengths (|J| = k, |L| = l + 1/2, |S| = 1) with the (2j + 1)
// centroid 3/8 removed (the centroid belongs to F(L_l)): k = l + 1 -> l/2, k = l -> -(l + 1)/2.  <r^-3> = rho3(n, l)/a_pair^3 with
// rho3 from the EBK wave of principle I at order hbar^4 (audits 764-767, two Schwarzian iterations, window method; table from
// audits/data/section-767/out/rho3_k2_fine2_table.txt via section-768/gen768.py, n = 2..8; |rho3/QM - 1| <= 2.5e-6).  Outside the
// table the caller keeps Sommerfeld.  Offline (767): 2P3/2 - 2P1/2 = 10968.715 MHz vs measured 10969.045.
inline bool lsFromPrecessionEnabled() {
    static const bool on=std::getenv("CREM_LS_FROM_PRECESSION")!=nullptr;
    return on;
}
inline bool precessionSpinOrbitEnergy(double semiMajorAxis,int l,double kHbar,double& energy) {
    static const double rho3[9][8]={
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {0.0, 4.16667700133053001e-02, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {0.0, 1.23457023857999251e-02, 2.46913670438861322e-03, 0.0, 0.0, 0.0, 0.0, 0.0},
        {0.0, 5.20834541316486307e-03, 1.04166701495762067e-03, 3.72023788374383651e-04, 0.0, 0.0, 0.0, 0.0},
        {0.0, 2.66667217013164416e-03, 5.33333391613917819e-04, 1.90476194952147061e-04, 8.88888879701005865e-05, 0.0, 0.0, 0.0},
        {0.0, 1.54321303164015717e-03, 3.08642019678440278e-04, 1.10229281151333691e-04, 5.14403293985846979e-05, 2.80583605729911644e-05, 0.0, 0.0},
        {0.0, 9.71819241036666064e-04, 1.94363480207837466e-04, 6.94155232178847068e-05, 3.23939101351162383e-05, 1.76694054183998806e-05, 1.06793114496829761e-05, 0.0},
        {0.0, 6.51042882400271672e-04, 1.30208344016395839e-04, 4.65029774380564131e-05, 2.17013884960565946e-05, 1.18371212304295752e-05, 7.15430396516272364e-06, 4.65029753556307979e-06}};
    const double aPair=pairBohrRadius(activePair);
    if(!(semiMajorAxis>0.0)||!(aPair>0.0)) return false;
    const int n=static_cast<int>(std::lround(std::sqrt(semiMajorAxis/aPair)));
    if(n<2||n>8||l<1||l>n-1) return false;
    const double m=std::min(firstMass,secondMass), M=std::max(firstMass,secondMass);
    const double g=std::abs(firstMass<secondMass?firstGFactor:secondGFactor);
    const double k=kHbar/hbar, L=l+0.5, cLS=0.5*(k*k-L*L)-0.375;
    const double r3=rho3[n][l]/(aPair*aPair*aPair);
    energy=((g-1.0)+g*m/M)*fineStructureConstant*hbar*c/(2.0*m*m*c*c)*r3*hbar*hbar*cLS;
    return true;
}
// ANOMALOUS PART AT LEADING ORDER ONLY (audit 1030; default, CREM_H_ANOM_EXACT=1 restores 1029).  With the hydrogen
// alpha (Z alpha)^6 import on (1013), its G_SE is the complete one-loop self-energy minus lower orders (CODATA 2010,
// RMP 84, 1527, eqs. 36-37; Jentschura-Mohr numerics), so it holds the magnetic a_e (Z alpha)^6 order; the exact
// Sommerfeld difference times (|g| - 2) counted it again (1028: 2P1/2 -0.70 kHz).  Then the anomalous part is A40's
// magnetic term with (m_r/m)^2 and the measured a_e: (|g| - 2) x lead, lead = -x m c^2 alpha^4/(2 n^3) (1/k - 1/(l + 1/2)).
// False (keep the exact Sommerfeld difference) for other pairs and with the import off; since 1161 muonium is gated in (qedNucleusGate).
inline bool hydrogenAnomalousLeadingOnly(double semiMajorAxis,int l,double kHbar,double& lead) {
    static const bool off=std::getenv("CREM_H_ANOM_EXACT")!=nullptr||std::getenv("CREM_NO_H_LAMB")!=nullptr
        ||std::getenv("CREM_NO_H_LAMB6")!=nullptr;
    if(off||l<1||!qedHigherOrder()||particleAntiparticlePair()||!(semiMajorAxis>0.0)) return false;
    const double me=std::min(firstMass,secondMass), mp=std::max(firstMass,secondMass);
    bool pointNucleus=false; if(!qedNucleusGate(me,mp,pointNucleus)) return false;   // 1161
    const int n=std::max(1,static_cast<int>(std::lround(
        std::sqrt(semiMajorAxis/pairBohrRadius(activePair)))));
    if(l>n-1) return false;
    const double a=fineStructureConstant, x=mp/(me+mp), k=kHbar/hbar;
    lead=-x*me*c*c*a*a*a*a/(2.0*n*n*n)*(1.0/k-1.0/(l+0.5));
    return true;
}
// SECOND-ORDER RECOIL IN THE P LEVELS (audit 1298; default).  Two terms the
// Sommerfeld k = j + 1/2 level at the reduced mass (import 21) leaves out:
// (A) the l-dependent Barker-Glover term (audit 1296): the two-body Breit
//     spin-orbit of the lighter spin, 1/(2m^2) + 1/(mM), equals
//     1/(2 m_r^2) - 1/(2 M^2), so the reduced-mass level carries an excess
//     whose average is  alpha^4 m_r^3 c^2/(2 n^3 M^2) (1/(j + 1/2) - 1/(l + 1/2))
//     (mu- p 2P1/2 +0.05747 meV = Antognini et al. 2013 #17; H +2.162 kHz).
//     CREM_NO_BG_L=1 drops it.
// (B) the off-diagonal hyperfine recoil (audit 1297; Yerokhin, Pachucki,
//     Patkos, Ann. Phys. 531, 1800324 (2019) eq. 42, part of import 25):
//     hfs mixing of nP1/2 and nP3/2 (F = 1 only, I = 1/2) shifts F = 1 by
//     -/+ X, X = (4/3)(m/M)^2 (g_N/2)^2 alpha^4 m c^2/(54 n^3); as a level
//     energy the (2F + 1) centroid: P1/2 -3X/4 (= eq. 42, H -1.876 kHz),
//     P3/2 +3X/8.  Only behind qedNucleusGate (electron on proton / muon);
//     for mu- p the mixing belongs to the 2P structure, not to the Lamb
//     shift (CREMA).  CREM_NO_REC_HFS=1 drops it.
inline double recoilSecondOrderLevel(double semiMajorAxis,int l,double k) {
    static const bool noBG=std::getenv("CREM_NO_BG_L")!=nullptr;
    static const bool noHfs=std::getenv("CREM_NO_REC_HFS")!=nullptr;
    if(particleAntiparticlePair()||l<1||!(semiMajorAxis>0.0)||!(k>0.0)) return 0.0;
    const double m1=firstMass, m2=secondMass, mu=m1*m2/(m1+m2);
    const double heavy=std::max(m1,m2), light=std::min(m1,m2);
    const double kc=pairCoulombStrength, a=kc/(hbar*c), a4=a*a*a*a;
    const double n=std::sqrt(mu*kc*semiMajorAxis)/hbar, n3=n*n*n;
    double e=0.0;
    if(!noBG)
        e+=a4*mu*mu*mu*c*c/(2.0*n3*heavy*heavy)*(hbar/k-1.0/(l+0.5));
    bool pointNucleus=false;
    if(!noHfs&&l==1&&qedNucleusGate(light,heavy,pointNucleus)) {
        const double gN=std::abs(m1>m2?firstGFactor:secondGFactor);
        const double r=light/heavy;
        const double X=(4.0/3.0)*r*r*(gN/2.0)*(gN/2.0)*a4*light*c*c/(54.0*n3);
        e+=(k<1.5*hbar)?-0.75*X:0.375*X;
    }
    return e;
}
// Level energy F with import 21 and the anomalous moment (audit 516,
// default; CREM_SOMMERFELD_DIRAC_G=1 keeps g = 2).  F(L_l) at Langer's
// L_l = (l + 1/2) hbar is the (2j + 1)-weighted mean of F(k = l) and
// F(k = l + 1) (the 1/L term: c/(l + 1/2) = [l c/l + (l + 1) c/(l + 1)]/
// (2l + 1)), so F(k hbar) - F(L_l) is the level's spin-orbit energy at
// g = 2, Thomas included.  Scaled by lambda = |g| - 1 of the lighter
// particle, as in Breit-Pauli (audit 514a: hydrogen lambda = 1 + 2 a_e);
// linear, the only form that works (514).  Since 1029 lambda = 1 + (|g| - 2) m_r/m; since 1030 the anomalous part
// at leading order only when the hydrogen alpha (Z alpha)^6 import is on (hydrogenAnomalousLeadingOnly).
inline double sommerfeldLevelFineStructureEnergy(double semiMajorAxis,
        Vec3 axis,const Vec3& firstMoment,const Vec3& secondMoment,
        double orbitalAngularMomentum) {
    const double k=sommerfeldLevelAngularMomentum(axis,firstMoment,
        secondMoment,orbitalAngularMomentum);
    if(k==orbitalAngularMomentum)
        return levelFineStructureEnergy(semiMajorAxis,orbitalAngularMomentum);
    static const bool diracG=std::getenv("CREM_SOMMERFELD_DIRAC_G")!=nullptr;
    const int l=std::max(1,static_cast<int>(
        std::lround(orbitalAngularMomentum/hbar-0.5)));
    const double langer=levelFineStructureEnergy(semiMajorAxis,(l+0.5)*hbar);
    // audit 1029: the anomalous part (|g| - 2) carries x = m_r/m once more --
    // F(k) - F(L_l) is already at the reduced mass (x^1), Breit-Pauli's a_e
    // term is x^2 (Yerokhin, Pachucki, Patkos 2019; 1028: 2P1/2 -9.21 kHz).
    // CREM_H_ANOM_X1=1 restores lambda = |g| - 1 (audit 516).
    static const bool anomX1=std::getenv("CREM_H_ANOM_X1")!=nullptr;
    const double gLight=std::abs(firstMass<secondMass?firstGFactor:secondGFactor);
    const double xReduced=std::max(firstMass,secondMass)/(firstMass+secondMass);
    const double lambda=diracG?1.0
        :anomX1?gLight-1.0:1.0+(gLight-2.0)*xReduced;
    // audit 721: the hydrogen Lamb import is j-independent -- it stays at
    // Langer's value and is kept out of the spin-orbit difference (k = l + 1
    // would otherwise read the l + 1 Bethe logarithm).
    if(lsFromPrecessionEnabled()) {   // audit 763: j-dependent part from the spin precession
        double e=0.0;
        if(precessionSpinOrbitEnergy(semiMajorAxis,l,k,e))
            return langer+e+hydrogenAlpha6JSplit(semiMajorAxis,l,k)   // audit 1027
                +recoilSecondOrderLevel(semiMajorAxis,l,k);   // audit 1298
    }
    const double lamb=hydrogenLambShift(semiMajorAxis,(l+0.5)*hbar);
    const double so=levelFineStructureEnergy(semiMajorAxis,k)
        -hydrogenLambShift(semiMajorAxis,k)-(langer-lamb);
    double lead=0.0;
    if(!diracG&&!anomX1&&hydrogenAnomalousLeadingOnly(semiMajorAxis,l,k,lead))   // audit 1030
        return langer+so+(gLight-2.0)*xReduced*lead+hydrogenAlpha6JSplit(semiMajorAxis,l,k)
            +recoilSecondOrderLevel(semiMajorAxis,l,k);   // audit 1298
    return langer+lambda*so
        +hydrogenAlpha6JSplit(semiMajorAxis,l,k)   // audit 1027
        +recoilSecondOrderLevel(semiMajorAxis,l,k);   // audit 1298
}
// LEVEL ENERGY FROM THE TRANSPORT (audit 657; opt-in CREM_PS_TRANSPORT_LEVEL=1).
// The Ps spin rule's rates are the gradient of F_tr (positroniumTransportEnergy),
// which the transport conserves (656); the engine's level energy rounds it to
// rule Q's E_J and jumped between the 3P_J in the o-Ps transport in a field
// (5 / 8 ueV at 0.1 / 1 T).  With the switch the level energy the pair's
// ledger reads (exchange 334, the photon's "before") moves in the transport
// only by dF_tr: U_eng - C, C the sum of dU_eng - dF_tr over the half-steps
// where the rule acts, reset by the photon.  Hydrogen: F_tr undefined, C = 0.
inline bool psTransportLevelEnergy() {
    static const bool on=std::getenv("CREM_PS_TRANSPORT_LEVEL")!=nullptr;
    return on||pairTransportSwitch();   // 659: CREM_PAIR_TRANSPORT includes it
}
// Everything the secular level carries beyond Bohr's ladder: U + F.
inline double levelEnergyBeyondBohr(double semiMajorAxis,double eccentricity,
        Vec3 axis,Vec3 periapsis,const Vec3& firstMoment,
        const Vec3& secondMoment,double orbitalAngularMomentum) {
    return spinCouplingEnergy(semiMajorAxis,eccentricity,axis,periapsis,
               firstMoment,secondMoment,orbitalAngularMomentum)
        +sommerfeldLevelFineStructureEnergy(semiMajorAxis,axis,firstMoment,
            secondMoment,orbitalAngularMomentum);
}

// STARK PHOTON RULE S (audit 1411; acts only with --external-electric-field > 0,
// so the default path is unchanged).  The 2S state of a pair that is not
// particle-antiparticle (hydrogen, muonium, ...) has no E1 channel (|L| < hbar
// at n = 2); a static field mixes it with 2P.  Audit 1410: the classical
// dynamics alone cannot do it (L <= 0.522 up to 250 V/cm, threshold 3273 V/cm).
// Rule S is the Bethe-Lamb weak-field rate with rule Q + B's element (1408:
// midpoint torus n 2, L 1 gives |<2p0|z|2s>|^2 = 9 a^2, = QM) and the engine's
// own 2p rate and level energies:
//   G_S = G_2p w^2 [ (1/3)/(dL^2 + G_2p^2/4) + (2/3)/(dFS^2 + G_2p^2/4) ],
//   w = |q| E 3 a / hbar,  hbar dL = |E(2P1/2) - E(2S)|,  hbar dFS = |E(2P3/2) - E(2S)|.
// 2P_j at Sommerfeld k = 1 / 2 as in the Zeeman code of audit 685; hyperfine
// left out (centroid).  Valid for G_S << G_2p.  Returns 0 outside its domain.
// Audit 1418: shift = the real part of the same resolvent, the 2S level shift
//   hbar w^2 [ (1/3) dLs/(dL^2 + G_2p^2/4) + (2/3) dFSs/(dFS^2 + G_2p^2/4) ],
// dLs, dFSs = (E(2S) - E(2P_j))/hbar with sign; it is given to the recorded S
// photon only (as the natural width of audit 663), the orbit keeps its rung.
struct StarkQuenchRate {
    double rate=0.0;        // s^-1
    double shift=0.0;       // J, audit 1418
    double lambGap=0.0;     // hbar dL, J
    double fineGap=0.0;     // hbar dFS, J
    double rate2p=0.0;      // s^-1
};
inline StarkQuenchRate starkQuenchRate(double level,double angularHbar,
        const Vec3& firstMoment,const Vec3& secondMoment) {
    StarkQuenchRate r;
    const double field=gExternalElectricField.norm();
    if(!(field>0.0)||particleAntiparticlePair()||!actionPhotonRule()) return r;
    if(std::lround(level)!=2||!(angularHbar<1.0-1.0e-9)) return r;
    bool ok=false;
    r.rate2p=ebkDownRateTotal(2.0,1.5,ok);
    if(!ok||!(r.rate2p>0.0)) return r;
    const bool firstLight=firstMass<secondMass;
    const double sL=(firstLight?firstCharge:secondCharge)<0.0?-1.0:1.0;
    const double mL=(firstLight?firstMoment:secondMoment).norm();
    const double mH=(firstLight?secondMoment:firstMoment).norm();
    if(!(mL>0.0)) return r;
    const Vec3 b{0.0,0.0,1.0};
    const double a=pairBohrRadius(activePair), semi2=4.0*a;
    const auto levelAt=[&](double spinSign,double angular) {
        const Vec3 light=b*(spinSign*sL*mL), heavy=b*mH;
        return firstLight
            ?sommerfeldLevelFineStructureEnergy(semi2,b,light,heavy,angular)
            :sommerfeldLevelFineStructureEnergy(semi2,b,heavy,light,angular);
    };
    const double e2s=levelAt(1.0,0.5*hbar);
    const double e2p1=levelAt(-1.0,1.5*hbar), e2p3=levelAt(1.0,1.5*hbar);
    r.lambGap=std::abs(e2p1-e2s);
    r.fineGap=std::abs(e2p3-e2s);
    const double dL=r.lambGap/hbar, dFS=r.fineGap/hbar, g=r.rate2p;
    const double w=std::abs(firstCharge)*field*3.0*a/hbar;
    r.rate=g*w*w*((1.0/3.0)/(dL*dL+0.25*g*g)+(2.0/3.0)/(dFS*dFS+0.25*g*g));
    const double dLs=(e2s-e2p1)/hbar, dFSs=(e2s-e2p3)/hbar;   // audit 1418
    r.shift=hbar*w*w*((1.0/3.0)*dLs/(dL*dL+0.25*g*g)+(2.0/3.0)*dFSs/(dFS*dFS+0.25*g*g));
    return r;
}

// ZEEMAN PHOTON (audit 504; default since 505; counted as import 20 until audit
// 523, since then part of import 2 -- the photon is one mode (s, m), its axis
// B^ in a field and L^ without).  In a
// uniform external field the E1 photon carries an INTEGER Delta m hbar along
// B (the import) and is emitted with the angular law of its component about
// B -- pi (Delta m = 0) sin^2, sigma (+-1) 1 + cos^2 with helicity weight
// (1 + Delta m cos)^2/(2(1 + cos^2)).  Which Delta m is not drawn freely:
// angular-momentum conservation with the ladder's lengths (|L| -> |L| -
// hbar) allows only |L.B^ - Delta m hbar| <= |L'|; among the allowed ones the
// classical (Lorentz) decomposition of the rotating dipole about B weighs
// sigma+- by (1 +- c)^2/4 and pi by (1 - c^2)/2, c = L^.B^ (for 2p -> 1s the
// allowed set has one element: rule Q's basins of L.B^).  The photon energy
// gets the orbital magnetic energy it releases, omega_L . (L - L') =
// Delta m hbar omega_L.B^ (classical: U = omega_L . L), paid from that energy
// and not from the Kepler orbit.
// DEFAULT since audit 505 (the author's decision); CREM_NO_ZEEMAN_PHOTON=1
// restores the photon of audit 503 (no Zeeman structure).  Without an external
// field nothing changes.
inline bool zeemanPhotonEnabled() {
    static const bool on=std::getenv("CREM_NO_ZEEMAN_PHOTON")==nullptr;
    return on;
}
// Audit 663 (opt-in CREM_NATURAL_WIDTH=1): every photon takes a shift delta
// from the Lorentzian of FWHM hbar Gamma, Gamma = the engine's own total
// emission rate at the photon's checkpoint (the rate that sets the lifetime),
// the spectrum of an exponential decay at that rate.  Only the photon's
// recorded energy moves; the orbit keeps its rung, so delta is booked in
// naturalWidthImportJoules.  The lower level's width is not included.
inline bool naturalWidthEnabled() {
    static const bool on=std::getenv("CREM_NATURAL_WIDTH")!=nullptr;
    return on;
}
struct ZeemanPhotonChoice {
    bool valid=false;
    double deltaM=0.0;   // photon angular momentum along B, units of hbar
    Vec3 afterHat;       // direction of L' (|L'| from the ladder rule)
    double weight[3]={0.0,0.0,0.0};   // normalized weights of -1, 0, +1
};
// The choice of Delta m, shared by the emission and the audit probes: allowed
// |L.B^ - Delta m hbar| <= |L'|, Lorentz weights among the allowed, one uniform.
// modeSign: the axis of import 2's mode is modeSign L^ -- +1 co-rotating
// (Delta l = -1), -1 counter-rotating (|L| < hbar, Delta l = +1;
// axialPhotonSpinSign).  The Zeeman weights decompose THAT mode about B^
// (audit 523): without the sign the s -> p weights were 0.075 / 0.849 /
// 0.075 instead of 1/3 each.
inline ZeemanPhotonChoice zeemanPhotonChoice(const Vec3& orbitalDirection,
        double angularNow,double angularAfter,const Vec3& fieldAxis,double u,
        double modeSign=1.0) {
    ZeemanPhotonChoice r;
    if(!(angularAfter>0.0)) return r;
    const double along=dot(orbitalDirection,fieldAxis)*angularNow;
    const double cosine=std::clamp(dot(orbitalDirection,fieldAxis),-1.0,1.0);
    double total=0.0;
    // Weights (audit 518, the author's rule; default, CREM_ZEEMAN_LORENTZ_WEIGHTS=1
    // restores the Lorentz weights of 504/505): the geometric mean of the
    // classical sigma weights (1 +- M/L)^2/4 at the initial and the final
    // projection, M and M - Delta m hbar, with L at the midpoint
    // L_mid = (|L| + |L'|)/2 (Langer: l hbar); pi (1 - M^2/L_mid^2)/2.  At
    // M = m hbar this is (l +- m)(l +- m - 1) : 2(l^2 - m^2), Clebsch-Gordan
    // exactly, and the forbidden components vanish by themselves; with the
    // engine's continuous M the basin means are within 0.014 (3d) of CG^2.
    static const bool lorentz=std::getenv("CREM_ZEEMAN_LORENTZ_WEIGHTS")!=nullptr;
    const double middle=0.5*(angularNow+angularAfter);
    for(int k=0;k<3;++k) {
        const double m=k-1.0;
        const bool allowed=std::abs(along-m*hbar)<=angularAfter*(1.0+1.0e-12);
        double w;
        if(lorentz) w=k==1?0.5*(1.0-cosine*cosine)
            :0.25*(1.0+m*cosine)*(1.0+m*cosine);
        else {
            const double initial=along/middle, final=(along-m*hbar)/middle;
            const double ms=m*(modeSign<0.0?-1.0:1.0);
            w=k==1?0.5*(1.0-initial*initial)
                :0.25*(1.0+ms*initial)*(1.0+ms*final);
        }
        r.weight[k]=allowed?std::max(0.0,w):0.0;
        total+=r.weight[k];
    }
    if(!(total>0.0)) return r;
    for(int k=0;k<3;++k) r.weight[k]/=total;
    double acc=0.0; int pick=2;
    for(int k=0;k<3;++k) { acc+=r.weight[k]; if(u<acc) { pick=k; break; } }
    r.deltaM=pick-1.0;
    const double alongAfter=std::clamp((along-r.deltaM*hbar)/angularAfter,-1.0,1.0);
    Vec3 perp=orbitalDirection-fieldAxis*dot(orbitalDirection,fieldAxis);
    if(!(perp.norm()>1.0e-12)) perp=orbitPlaneDirection(fieldAxis,{});
    perp=perp*(1.0/perp.norm());
    r.afterHat=fieldAxis*alongAfter
        +perp*std::sqrt(std::max(0.0,1.0-alongAfter*alongAfter));
    r.valid=true;
    return r;
}
// cos(theta) with density (3/4)(1 - x^2) on [-1, 1] from one uniform:
// x^3 - 3x + (4u - 2) = 0, the root in [-1, 1].
inline double sinSquaredCosineFromUniform(double u) {
    const double phi=std::acos(std::clamp(1.0-2.0*u,-1.0,1.0));
    return std::clamp(2.0*std::cos(phi/3.0-2.0*pi/3.0),-1.0,1.0);
}
inline bool photonSpinAlongOrbitalAxis() {
    static const bool axial=
        std::getenv("CREM_DIRECTIONAL_PHOTON_SPIN")==nullptr;
    return axial;
}

// axialPhotonSpinSign: defined in crem_trajectory.hpp since audit 399 (the
// mechanical window pays the same Delta l).

// actionStepQuanta: defined in crem_trajectory.hpp since audit 399.

// ACTION RULE -- DEFAULT since audit 352 (tested in 349; CREM_NO_ACTION_PHOTON
// restores the classical quantum k hbar omega).  The photon removes hbar of the
// principal Kepler action J = J_r + L (Delaunay), on which alone the energy
// depends: E = -B (hbar/J)^2, omega = dE/dJ.  Then E_gamma = integral of
// omega dJ = E(n) - E(n-1) for ANY eccentricity (harmonic k: Delta n = k,
// floored at n' = 1), with Delta l = -1 the radial action is conserved, and
// below n = 1 no orbit can take the photon (L' <= n' hbar), so n = 1 is the
// final state.  Under the switch the energy is fixed: a photon the e^2 >= 0
// ceiling cannot hold is refused, not trimmed.
// LAB CLOCK WITHOUT THE DIPOLE DRIFT (audit 382, default;
// CREM_LAB_DIPOLE_DRIFT=1 restores audit 110).  The drift is the total
// momentum one measured mechanical orbit gains, multiplied by the orbits a
// checkpoint skips.  Since audits 124-127 that per-orbit gain is at the
// integration residual (README), but the extrapolation sums it linearly:
// on the 3s orbit (e = 0.986) it reached beta ~ 0.7 after 6 ns and then a
// lab time of 1e153 ps (audit 381).  An isolated pair changes its
// centre-of-mass velocity only by photon recoil, which the stochastic branch
// books separately, so the lab clock uses that alone; the summed drift stays
// a printed diagnostic (centreOfMassDriftBeta).
inline double labDriftGamma(double driftBeta) {
    static const bool apply=std::getenv("CREM_LAB_DIPOLE_DRIFT")!=nullptr;
    if(!apply) return 1.0;
    return 1.0/std::sqrt(std::max(1.0e-300,1.0-driftBeta*driftBeta));
}

// actionPhotonRule() lives in crem_trajectory.hpp since audit 398 (both
// photon paths read it).

inline std::vector<double> annihilationPhotonEnergiesFor(
        double invariantEnergy,bool para,std::uint64_t& stream) {
    if(!(invariantEnergy>0.0)||!std::isfinite(invariantEnergy)) return {};
    if(para) return {0.5*invariantEnergy,0.5*invariantEnergy};
    // Joint Ore-Powell density (audit 320; the one-photon-spectrum sampler
    // used here before biased <x1> to 0.750).
    double x[3];
    drawOrePowellEnergyFractions(stream,x);
    const double half=0.5*invariantEnergy;
    return {x[0]*half,x[1]*half,x[2]*half};
}

struct OsculatingElements { double specificEnergy=0.0; double specificAngularMomentum=0.0; };

// --- Closed-form classical inspiral, used only as an external reference ---
//
// The pair carries electric dipole moment d = e*r, so it radiates at the
// Larmor rate P = |d''|^2/(6 pi eps0 c^3) with |d''| = 2 k e^3/(m r^2).
// Feeding that into dE/dt with E = -k e^2/(2a) gives da/dt = -C/a^2 with
//
//     C = 8 k e^4 / (6 pi eps0 c^3 m^2),
//
// so the time from a_i to a_f is (a_i^3 - a_f^3)/(3 C).  Nothing in the CREM
// engine is used to obtain this; it is the textbook answer the engine is
// being compared against.
// C = 2 q_eff^2 k|q1 q2| / (6 pi eps0 c^3 mu^2), with q_eff the pair's
// effective dipole charge and mu the reduced mass.  For e+e- (q_eff = e,
// mu = m/2) this collapses to the familiar 8 k e^4/(6 pi eps0 c^3 m^2), which
// is what the previous form hard-coded along with the equal-mass assumption.
// The active pair is selected by --pair, so these inputs are runtime globals.
// Keeping this function constexpr is ill-formed even though GCC historically
// accepted it as an extension with -Winvalid-constexpr.
// Specific energy of the pair's n=1 Bohr state, -k/(2 a_Ps) per reduced mass.
//
// NOT a prediction of anything, and the earlier wording here ("verified
// against the physical binding") was wrong to imply otherwise.  a_Ps is
// DEFINED as hbar^2/(mu k), so k/(2 a_Ps) is algebraically mu k^2/(2 hbar^2),
// the Bohr-Rydberg expression itself; the two agree to 1.8e-16, which is
// machine epsilon, because they are the same formula.  The 6.802847 eV it
// returns is 13.605693/2, arithmetic from hbar, e, epsilon0 and the reduced
// mass m_e/2, with no CREM dynamics anywhere in it.  Evaluating it checks
// that the constants are entered correctly -- a units check, not a physics
// one.
//
// This matters for how a --ground-state-floor run is read.  With the floor
// on, the collapse will terminate at exactly this energy, and that is the
// value the floor was GIVEN, not a value the model found.  a_Ps is an input
// to this model (it is the initial separation); without the floor the pair
// flies straight past it.  Measured on six seeds under the CURRENT default
// (level 1, sharp preparation, retardation stop), the terminal binding is
// 708.7 to 753.9 eV against this function's 6.802847 eV, i.e. 104 to 111
// times deeper, every one of them stopping on the retardation limit; from
// level 2 it is 173 to 177 times a_Ps.  The 375 that stood here was
// inherited from a configuration that no longer exists and matched neither
// level when checked.  Nothing here shows CREM reproducing the ground state
// as a state: the preparation IS the Bohr state by construction -- a
// circular orbit at n^2 a_Ps has L = n hbar and E = -R/n^2 identically, and
// the sharp preparation puts it exactly there -- and the model then leaves
// it by two orders of magnitude.
inline double groundStateSpecificEnergy() {
    return -pairCoulombStrength
        /(2.0*pairBohrRadius(activePair)*reducedMassOf(activePair));
}

// The floor applied as a clamp.  Gating the photon hazard alone is NOT
// enough and this was measured: the stochastic branch also credits the
// measured orbit's own radiated energy straight into the elements
// (elements.specificEnergy += deltaEnergyPerOrbit), bypassing the photon
// machinery entirely, and with only the hazard gated a trajectory sank to
// 0.84 a_Ps -- 19% below the floor -- while another stopped correctly at
// 0.998.  Clamping at every write closes that second channel.
// The angular-momentum half of the same floor, and the reason the energy
// floor alone is not enough.
//
// Measured with only the energy clamped: the mean terminal binding came out
// 7.511 eV against the 6.803 eV floor, i.e. 10% too deep, because a floor on
// the ENERGY fixes the semi-major axis and says nothing about the periapsis.
// An eccentric orbit sitting at a = a_Ps still has periapsis a(1-e), which
// for large e reaches the Compton barrier, so those trajectories terminated
// there rather than at the ground state.
//
// Bohr-Sommerfeld closes exactly that: the azimuthal quantum number runs
// 1..n, so n=1 admits only k=1, which is L = hbar and eccentricity ZERO.
// Flooring L at one quantum therefore makes the ground state a genuine
// circular orbit at a_Ps, whose periapsis is a_Ps and which cannot reach the
// barrier at all.  k=0, the radial fall through the origin, is excluded in
// Bohr-Sommerfeld for the same reason it has to be excluded here.
//
// The floor is global rather than applied only at n=1: k >= 1 holds for every
// bound state, and at shallower energies L = hbar is just the eccentric k=1
// orbit, which is a legitimate state rather than a clamped artefact.
//
// Like the energy floor, this is IMPORTED, not derived.  It is a second
// quantum fact of the same kind, and it earns the same caveat: the model ends
// on a circular a_Ps orbit because it was told to, not because its dynamics
// found one.
inline double groundStateSpecificAngularMomentum() {
    return hbar/reducedMassOf(activePair);
}

inline double clampAboveGroundStateAngularMomentum(double specific) {
    return gGroundStateEmissionFloor
        ?std::max(specific,groundStateSpecificAngularMomentum())
        :specific;
}

inline double clampAboveGroundState(double specificEnergy) {
    return gGroundStateEmissionFloor
        ?std::max(specificEnergy,groundStateSpecificEnergy())
        :specificEnergy;
}

inline double classicalInspiralCoefficient() {
    return 2.0*pairDipoleCharge*pairDipoleCharge*pairCoulombStrength
        /(6.0*pi*epsilon0*c*c*c*pairReducedMass*pairReducedMass);
}

// Orbit-averaged enhancement of DIPOLE radiation on a Kepler ellipse.
// P ~ r^-4, and <r^-4> = (1 + e^2/2)/(a^4 (1-e^2)^(5/2)) by direct
// integration with dt = (r^2/h) dtheta.  This is NOT the Peters factor
// (1 + 73e^2/24 + 37e^4/96)/(1-e^2)^(7/2), which belongs to QUADRUPOLE
// (gravitational) radiation with P ~ r^-6 and is far larger: at e = 0.5 the
// two differ by more than a factor of two.
inline double dipoleEccentricityFactor(double eccentricity) {
    const double e2=eccentricity*eccentricity;
    if(!(e2<1.0)) return std::numeric_limits<double>::quiet_NaN();
    return (1.0+0.5*e2)/std::pow(1.0-e2,2.5);
}

// Larmor power of the coherent electric dipole, orbit-averaged over the
// Kepler ellipse with the given elements.
inline double larmorOrbitAveragedPower(double semiMajorAxis,double eccentricity) {
    if(!(semiMajorAxis>0.0)) return std::numeric_limits<double>::quiet_NaN();
    // |d''| = |q_eff| k|q1 q2| / (mu a^2), so P = |d''|^2/(6 pi eps0 c^3).
    const double secondDerivative=magnitude(pairDipoleCharge)
        *pairCoulombStrength/(pairReducedMass*semiMajorAxis*semiMajorAxis);
    const double circular=secondDerivative*secondDerivative
        /(6.0*pi*epsilon0*c*c*c);
    return circular*dipoleEccentricityFactor(eccentricity);
}

// Orbit-averaged E1 power for the photon hazard of the skipped orbits, with
// the two corrections audit section 78 found missing from
// larmorOrbitAveragedPower:
//
//   1. The dipole force in the acceleration.  The full far-zone flux follows
//      the actual relative acceleration, which includes the dipole-dipole
//      and charge-dipole forces; Coulomb-only Larmor does not.  With moments
//      along L that moved the engine's E1 power by -16% (para) and +46%
//      (ortho) at 5.5 r*, -1.2e-3 (para) at 55 r*.
//   2. The relativistic correction.  Without moments the engine flux sits at
//      -0.60 beta^2 against Coulomb Larmor on circular orbits (548 to
//      2.7 r*).
//
// Built as a product of two orbit averages on the carried Kepler ellipse:
//
//   forcePower   <|sum_i q_i a_i|^2>/(6 pi eps0 c^3), with a_i =
//                relativisticAcceleration(v_i, F_i, m_i) and F_i the
//                production force assembly retardedExternalForces on a
//                synthetic history of the same ellipse, moments included.
//                On a circle this alone gives -0.50 beta^2 against Coulomb
//                Larmor (gamma and the retarded interaction), -0.78 beta^2 at
//                e=0.5, and it carries the dipole force.  A one-state history
//                agrees to 1e-3 beta^2 except deep and eccentric (-7.05
//                against -6.50 beta^2 at 5.5 r*, e=0.9).
//   spectral     <far-zone flux>/<kinematic Larmor> for an ideal Kepler
//                ellipse, from electromagneticFieldFluxRates on a synthetic
//                history of that ellipse.  It holds what no instantaneous
//                acceleration can: retardation across the pair, harmonic
//                content, E3/M2 and their interference.  -0.10 beta^2 on a
//                circle, +0.054 beta^2 at e=0.5, +1.72 beta^2 at e=0.9.
//
// Together, -0.60 beta^2 on a circle, the engine's value.  Checked on engine
// trajectories at 5.5 r* over 8 periods: the engine's stored accelerations
// give Larmor within 0.02 beta^2 of the force average, and the flux over
// that Larmor is -0.105, -0.061 and +0.056 beta^2 at e=0, 0.3, 0.5 against
// the ideal-ellipse factor's -0.098, -0.048 and +0.065.  (Over only 2
// periods the e=0.5 flux read +0.98 beta^2: the flux lags the acceleration
// by the source radius over c, which does not cancel at the edges of a
// window that is not a whole period of the deformed orbit.)  The
// factorisation neglects the cross term between the dipole-force shift and
// the spectral shape, i.e. (dipole force share) x beta^2.
//
// The external field and the ZPF enter the force sum exactly as they enter
// the engine's own leadingElectricDipolePower.
//
// Nodes: eccentric anomaly with dt weights, 32/sqrt(1-e) up to 2048;
// 32 history samples spanning eight light-crossing times.  Against 256 nodes
// and 128 samples the spectral factor agrees to 2e-3 beta^2 relative (e=0,
// 0.5) and 3e-3 beta^2 (e=0.9, 128 nodes).
struct SecularElectricDipoleEmission {
    double power=0.0;          // W, what the hazard uses
    double forcePower=0.0;     // W, force-based Larmor average
    double kinematicPower=0.0; // W, Coulomb Kepler Larmor by the same nodes
    double spectralFactor=1.0;
    int phaseNodes=0;
    bool valid=false;
};

inline SecularElectricDipoleEmission secularElectricDipoleOrbitAveragedEmission(
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole,double reducedMass,
        const Vec3& periapsisDirection) {
    SecularElectricDipoleEmission result;
    if(!(semiMajorAxis>0.0)||!std::isfinite(semiMajorAxis)
       ||!(reducedMass>0.0)||!isFinite(orbitalAngularMomentum)
       ||!isFinite(firstDipole)||!isFinite(secondDipole)) return result;
    const double orbitalNorm=orbitalAngularMomentum.norm();
    if(!(orbitalNorm>0.0)) return result;
    const double oneMinusEccentricitySquared=std::min(1.0,
        orbitalNorm*orbitalNorm
        /(reducedMass*pairCoulombStrength*semiMajorAxis));
    if(!(oneMinusEccentricitySquared>0.0)) return result;
    const double eccentricity=
        std::sqrt(std::max(0.0,1.0-oneMinusEccentricitySquared));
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
    // Kepler state at time t since periapsis, with the exact Coulomb
    // acceleration stored for the history interpolation.
    const auto keplerState=[&](double time) {
        const double meanAnomaly=meanMotion*time;
        double anomaly=meanAnomaly;
        // Newton safeguarded by the bracket E - M = e sin E in [-e, e]
        // (audit 348).  Bare Newton from E = M diverges at e >= 0.985 for
        // some M (residual up to 1e12 at e = 0.985): the history samples
        // then sit at garbage positions and the spectral flux came out
        // 1.8e81 x Larmor, a hazard of 2.8e77 photons per orbit that hung
        // the photon loop.  A step leaving the bracket is replaced by
        // bisection; where bare Newton converged, every step is unchanged.
        double lower=meanAnomaly-eccentricity,upper=meanAnomaly+eccentricity;
        for(int iteration=0;iteration<50;++iteration) {
            const double residual=anomaly-eccentricity*std::sin(anomaly)
                -meanAnomaly;
            if(residual<0.0) lower=anomaly;
            else if(residual>0.0) upper=anomaly;
            else break;
            double correction=residual/(1.0-eccentricity*std::cos(anomaly));
            if(!(anomaly-correction>lower&&anomaly-correction<upper))
                correction=anomaly-0.5*(lower+upper);
            anomaly-=correction;
            if(std::abs(correction)<1.0e-15) break;
        }
        const double cosine=std::cos(anomaly);
        const double sine=std::sin(anomaly);
        const double timeWeight=1.0-eccentricity*cosine;
        const Vec3 position=radialHat*(semiMajorAxis*(cosine-eccentricity))
            +tangentialHat*(semiMajorAxis*eccentricityComplement*sine);
        const Vec3 velocity=(radialHat*(-semiMajorAxis*meanMotion*sine)
            +tangentialHat*(semiMajorAxis*meanMotion
                *eccentricityComplement*cosine))/timeWeight;
        const double distance=position.norm();
        const Vec3 acceleration=
            position*(-attraction/(distance*distance*distance));
        State state{};
        state.time=time;
        state.firstPosition=position*(secondMass/totalMassHere);
        state.secondPosition=position*(-firstMass/totalMassHere);
        state.firstVelocity=velocity*(secondMass/totalMassHere);
        state.secondVelocity=velocity*(-firstMass/totalMassHere);
        state.firstAcceleration=acceleration*(secondMass/totalMassHere);
        state.secondAcceleration=acceleration*(-firstMass/totalMassHere);
        return state;
    };
    const double targetPhaseNodes=
        32.0/std::sqrt(std::max(1.0-eccentricity,1.0e-12));
    int phaseNodes=32;
    while(phaseNodes<2048&&phaseNodes<targetPhaseNodes) phaseNodes*=2;
    result.phaseNodes=phaseNodes;
    constexpr int historySamples=32;
    const double larmorCoefficient=1.0/(6.0*pi*epsilon0*c*c*c);
    double forceSum=0.0,kinematicSum=0.0,fluxSum=0.0;
    for(int node=0;node<phaseNodes;++node) {
        const double eccentricAnomaly=2.0*pi*node
            /static_cast<double>(phaseNodes);
        const double timeWeight=1.0-eccentricity*std::cos(eccentricAnomaly);
        if(!(timeWeight>0.0)) return result;
        const double time=(eccentricAnomaly
            -eccentricity*std::sin(eccentricAnomaly))/meanMotion;
        State bare=keplerState(time);
        if(!(bare.firstVelocity.norm()<c)||!(bare.secondVelocity.norm()<c))
            return result;
        synchronizeCovariantDipoles(bare);
        State withMoments=bare;
        withMoments.firstProperDipole=firstDipole;
        withMoments.secondProperDipole=secondDipole;
        synchronizeCovariantDipoles(withMoments);
        // Two histories of the same ellipse: the bare one feeds the
        // spectral flux, which must not see the moments' own M1 field; the
        // one with moments feeds the retarded force.
        const double span=8.0*separation(bare)/c;
        StateHistory history,historyWithMoments;
        for(int sample=historySamples;sample>=0;--sample) {
            State past=keplerState(time-span*sample/historySamples);
            State pastWithMoments=past;
            synchronizeCovariantDipoles(past);
            history.push_back(past);
            pastWithMoments.firstProperDipole=firstDipole;
            pastWithMoments.secondProperDipole=secondDipole;
            synchronizeCovariantDipoles(pastWithMoments);
            historyWithMoments.push_back(pastWithMoments);
        }
        const MutualForces forces=
            retardedExternalForces(withMoments,historyWithMoments);
        const Vec3 forceDipoleSecondDerivative=
            relativisticAcceleration(withMoments.firstVelocity,forces.first,
                                     firstMass)*firstCharge
            +relativisticAcceleration(withMoments.secondVelocity,
                                      forces.second,secondMass)*secondCharge;
        const Vec3 kinematicDipoleSecondDerivative=
            bare.firstAcceleration*firstCharge
            +bare.secondAcceleration*secondCharge;
        forceSum+=forceDipoleSecondDerivative.squaredNorm()*timeWeight;
        kinematicSum+=kinematicDipoleSecondDerivative.squaredNorm()*timeWeight;
        fluxSum+=electromagneticFieldFluxRates(bare,history).energy
            *timeWeight;
    }
    const double nodeCount=static_cast<double>(phaseNodes);
    result.forcePower=forceSum*larmorCoefficient/nodeCount;
    result.kinematicPower=kinematicSum*larmorCoefficient/nodeCount;
    const double idealFlux=fluxSum/nodeCount;
    if(!(result.kinematicPower>0.0)||!std::isfinite(idealFlux)
       ||!(idealFlux>0.0)) return result;
    result.spectralFactor=idealFlux/result.kinematicPower;
    result.power=result.forcePower*result.spectralFactor;
    result.valid=std::isfinite(result.power)&&result.power>0.0;
    return result;
}

// Orbit-averaged coherent M1 power from the pair's OWN carried magnetic
// moments, precessing at the Thomas-BMT rates orbitAveragedBmtAngularVelocities
// derives for the coupled secular spin-orbit solver (secular_spin_orbit.hpp).
// Coherent because amplitudes add before squaring (the second derivative of
// mu=mu1+mu2, not the sum of the two particles' individual powers), matching
// coherentMagneticDipoleRadiationReaction's mu0/(6 pi c^3) coefficient
// exactly.  Two precession rates rather than one shared rate: they differ
// whenever the gyromagnetic ratios do (e.g. p+e-), and nothing here assumes
// otherwise.
//
// The average is a REAL orbit average of the squared second derivative,
// < |mu1''(E)+mu2''(E)|^2 >, accumulated node by node inside
// orbitAveragedBmtAngularVelocities (which already walks the eccentric
// anomaly with the fields in hand, so this costs no extra field evaluation).
// It previously built mu'' out of the orbit-AVERAGED rates and squared that
// instead, which is a different quantity in two ways, neither of them a
// refinement:
//
//   - |mu''(<omega>)|^2 is not < |mu''(omega)|^2 >.  The power is quartic in
//     omega while omega itself swings by (1+e)^3/(1-e)^3 across an eccentric
//     orbit, so averaging before squaring throws away the periapsis spike
//     that dominates the emission, and loses the correlation between the two
//     moments' contributions and the orbital phase.
//
//   - It dropped omega' x mu from mu'' = omega' x mu + omega x (omega x mu)
//     altogether, because a single averaged rate is by construction constant.
//     That term is not small: |omega'| ~ n |omega| over the orbit, so it
//     exceeds the retained one by n/|omega|, which for a fine-structure-scale
//     spin-orbit precession is large.  The old form was missing the leading
//     term, not a correction to it.
//
// Previously missing from expectedLossPerOrbit below with the justification
// that "the osculating elements carry no spin state for an M1 power to be
// reconstructed from" and that the bound phenomena this path measures have
// it cancel exactly.  Both were true before the coupled secular spin-orbit
// solver started carrying firstDipole/secondDipole through this same
// checkpoint loop, and the second is specifically false for para-positronium
// (S=0): its moments are ALIGNED, not cancelling -- opposite charges invert
// the spin-moment relation, so anti-parallel spins give parallel moments
// (see crem_trajectory.hpp's ground-state-floor comment and README's Sonda
// 4). Only ortho (S=1, parallel spins, anti-aligned moments) has the exact
// cancellation the removed justification described.
// Power AND the axis an M1 photon from this channel is emitted about, returned
// together because both come from the same orbit walk and re-running it just
// to recover the axis would double the cost of every checkpoint.  The axis is
// cross(m,mdot) for the COHERENT moment m=mu1+mu2, matching what the resolved
// mechanical path (crem_trajectory.hpp) builds from
// historicalDipoleKinematics: an M1 photon does not come from the orbiting
// charge, so it must not be drawn about the orbital normal.  mdot is taken
// from the same orbit-averaged rates the power is, mdot=omega1 x mu1 +
// omega2 x mu2.
struct CoherentMagneticDipoleEmission {
    double power=0.0;
    // Zero when the coherent moment is not precessing (m parallel to mdot, or
    // either vanishing).  Callers fall back to the orbital normal there, as
    // the mechanical path does: a non-precessing coherent moment radiates
    // negligibly, so only the AXIS estimate degenerates, never the power.
    Vec3 precessionAxis;
};
inline CoherentMagneticDipoleEmission coherentMagneticDipoleOrbitAveragedEmission(
        double semiMajorAxis,const Vec3& orbitalAngularMomentum,
        const Vec3& firstDipole,const Vec3& secondDipole,
        double reducedMass,double zeroPointPhase=0.0,
        Vec3 periapsisDirection={}) {
    // S STATES (audit 469; CREM_M1_S_STATE_RAW=1 restores the raw average).
    // At l = 0 there is no spin-orbit coupling quantum mechanically, so the
    // moments move only under the contact (hyperfine) coupling the s-state
    // rule keeps (audits 357, 378): omega_i = c_i m_j, c_i = -gamma_i (2/3)
    // mu0 n_QR.  The raw orbit average instead read the classical spin-orbit
    // precession of the L = hbar/2 orbit (1.7e12 rad/s in Ps 1s, 4.4e12 in
    // hydrogen), quartically peaked at periapsis -- an M1 power ~1e21 times
    // the hyperfine one.  Under the contact flow the coherent kinematics are
    // exact and constant in time:
    //   m_i' = c_i m_j x m_i,
    //   m_i'' = c_i (m_j' x m_i + m_j x m_i').
    static const bool rawSState=std::getenv("CREM_M1_S_STATE_RAW")!=nullptr;
    if(!rawSState&&sStateIsotropyActive(orbitalAngularMomentum)
       &&qrContactSpinRule()) {
        const double fermi=(2.0/3.0)*mu0*quiggaRosnerContactDensity(
            semiMajorAxis,orbitalAngularMomentum.norm());
        const double c1=-firstGyromagneticRatioOf()*fermi;
        const double c2=-secondGyromagneticRatioOf()*fermi;
        const Vec3 rate1=cross(secondDipole,firstDipole)*c1;
        const Vec3 rate2=cross(firstDipole,secondDipole)*c2;
        const Vec3 second1=(cross(rate2,firstDipole)
            +cross(secondDipole,rate1))*c1;
        const Vec3 second2=(cross(rate1,secondDipole)
            +cross(firstDipole,rate2))*c2;
        CoherentMagneticDipoleEmission emission;
        emission.power=mu0*(second1+second2).squaredNorm()/(6.0*pi*c*c*c);
        const Vec3 axis=cross(firstDipole+secondDipole,rate1+rate2);
        if(isFinite(axis)&&axis.norm()>0.0) emission.precessionAxis=axis;
        return emission;
    }
    const OrbitAveragedBmtAngularVelocities rates=
        orbitAveragedBmtAngularVelocities(semiMajorAxis,
            orbitalAngularMomentum,firstDipole,secondDipole,reducedMass,
            zeroPointPhase,periapsisDirection);
    if(!rates.valid) return {};
    CoherentMagneticDipoleEmission emission;
    emission.power=mu0*rates.coherentSecondDerivativeSquared/(6.0*pi*c*c*c);
    const Vec3 coherentMoment=firstDipole+secondDipole;
    const Vec3 coherentMomentRate=cross(rates.first,firstDipole)
        +cross(rates.second,secondDipole);
    const Vec3 axis=cross(coherentMoment,coherentMomentRate);
    if(isFinite(axis)&&axis.norm()>0.0) emission.precessionAxis=axis;
    return emission;
}

// --- Eccentric-orbit harmonic content, CREM_HARMONIC ---
//
// electricDipoleRadiatedPower/larmorOrbitAveragedPower above give the exact
// TOTAL power for an eccentric Kepler dipole (dipoleEccentricityFactor is
// the correct orbit average, not a circular-orbit approximation).  What they
// do not address is how that power is DISTRIBUTED in frequency: an eccentric
// dipole moment is not a pure sinusoid at the orbital frequency omega_orb,
// it has a full harmonic series n*omega_orb (n=1,2,3,...), because the
// motion is fast and radiates strongly near periapsis and slow (radiating
// weakly) near apoapsis -- exactly the classical "impulsive burst" mechanism
// that broadens a time-domain pulse into a wide frequency-domain spectrum.
// stochasticElectricDipole's hazard/photon-energy machinery, by contrast,
// has always used ONLY the fundamental (photonEnergyReference=hbar*omega_orb)
// -- correct in the n=1-dominated near-circular limit this code started in,
// but the spin-based angular-momentum fix (see stochasticElectricDipole's
// own comment) now routinely drives orbits to e^2~0.9-0.95, where n=1 is far
// from dominant.
//
// Measured directly (Python, Kepler's equation solved numerically, DFT of
// the resulting r(t)e^{i nu(t)} against mean anomaly, N=8192 samples): at
// e=0.9, only 0.37% of radiated POWER is in the fundamental; the harmonic
// carrying the MOST power is n=16, the median is n=27, 90% of power needs
// n<=62.  At e=0.945 (the eccentricity actually reached investigating the
// guard fix above): peak n=39, median n=66.  The harmonic where power PEAKS
// fits, to 3 significant figures across e=0.5..0.97 (checked against
// e=0.9/0.945/0.97 independently, residual <0.6%):
//
//     n_peak(e) ~= 0.504 * (1-e)^-1.5
//
// This changes two separate things, not one, and they are NOT the same
// correction:
//
// (1) THE EVENT RATE.  A photon's own quantum ties it to ONE specific
//     harmonic, so treating each harmonic n as its own independent Poisson
//     channel (rate = power_n/(hbar*n*omega_orb), the same Bohr-
//     correspondence logic already applied to n=1 alone, just generalized)
//     gives a total hazard rate hazard = (P_total/(hbar*omega_orb)) * S(e),
//     where S(e) = sum_n (power fraction at harmonic n)/n.  Measured
//     (same numerical decomposition): S(e) drops from 1 at e=0 to 0.061 at
//     e=0.9, 0.022 at e=0.945, 0.0010 at e=0.99 -- far fewer total photon
//     events than the n=1-only estimate, because dividing by n suppresses
//     the very high harmonics that carry most of the POWER but would, if
//     counted at n=1's rate, wildly over-count events.
//
// (2) WHICH HARMONIC A GIVEN EVENT IS.  Given that an event fires, the
//     probability it belongs to harmonic n is proportional to (power
//     fraction at n)/n -- NOT to the power fraction alone: a rare, huge
//     event still only happens once, however much power it carries.
//     Checked: even count-weighted, the modal single harmonic is still
//     n=1 at every tested e (dividing by n keeps low n individually most
//     likely) -- but the DISTRIBUTION is heavy-tailed enough that the
//     MEDIAN event is still far from n=1 (median n=11 at e=0.9, n=27 at
//     e=0.945, n=64 at e=0.97): only ~6% of events are literally n=1 at
//     e=0.9, dropping to ~1.4% at e=0.97.  So "many small photons instead
//     of few big ones" was the right qualitative worry, just imprecise on
//     the exact split between count and size.
//
// What is NOT re-derived: the (1+cos^2 theta) angular pattern and the
// P(h=+-1|theta) helicity split (stochasticElectricDipole's own comment)
// are kept UNCHANGED for every harmonic.  Justified, not assumed: for
// PLANAR Kepler motion, x(t)+iy(t) decomposed into z=x+iy has a
// "prograde" component (co-rotating with the orbit) and a "retrograde"
// one; a pure rotating dipole (n=1, e=0) is 100% prograde, which is
// exactly what makes (1+cos^2 theta)/Delta-m=+1 exact for it.  Checked
// directly at the harmonics that actually matter (peak/median/90%-power n,
// e=0.9/0.945/0.97): retrograde power is 0.10-0.95%, i.e. these harmonics
// are themselves >99% circularly polarized in the SAME sense as the
// orbit -- so reusing the n=1 angular/helicity machinery at the SAMPLED
// harmonic's frequency is a <1%-level approximation, not a new one.
//
// S(e) below is tabulated directly per eccentricity from the same
// numerical decomposition -- no closed form was found (or, unlike the
// Cardano cubic elsewhere in this file, safely re-derivable under this
// session's time budget) for the harmonic content of an eccentric
// Kepler dipole, so this is a verified numerical table, not an
// unverified guess dressed as one.
//
// eccentricOrbitHarmonicNumber (further below) used to be built the
// same way but on a SEPARATE, scale-invariance assumption: fit a single
// "peak harmonic" n_peak(e)~=0.504(1-e)^-1.5 and one universal quantile
// shape in x=n/n_peak, checked only across e=0.75-0.98.  Checked again,
// on request, against a finer, direct per-quantile comparison at
// e=0.2-0.75 rather than left on that first check: the picture was more
// nuanced than "breaks down below e~0.6-0.7" -- the MEDIAN and 90%
// quantile were already good (within 0/+1 harmonic) all the way down to
// e=0.2, it was specifically the 99%+ tail that the universal-shape
// extrapolation got wrong outside its calibrated range (e.g. e=0.2:
// real 99% is n=2, the extrapolated table implied n=5).  A hard gate at
// e>=0.6 (the first fix) was therefore both too conservative (discarding
// real median/90% structure already present at e=0.3-0.5) and not fully
// sufficient (residual +1/+2-harmonic tail error persisted even above
// the gate, at e=0.6-0.75).  Replaced below with a directly tabulated
// 2D table (eccentricity x quantile -> harmonic, no scale-invariance
// assumption anywhere), removing the gate entirely: every entry is a
// real, independently computed number, not an extrapolation, so there
// is no boundary left to be conservative about.
inline double interpolateMonotonicTable(
        const double* keys,const double* values,int count,double key) {
    if(key<=keys[0]) return values[0];
    if(key>=keys[count-1]) return values[count-1];
    for(int i=1;i<count;++i) {
        if(key<=keys[i]) {
            const double span=keys[i]-keys[i-1];
            const double t=span>0.0?(key-keys[i-1])/span:0.0;
            return values[i-1]+t*(values[i]-values[i-1]);
        }
    }
    return values[count-1];
}

// S(e): hazard-rate suppression from spreading power over many harmonics
// instead of crediting it all to n=1 (see derivation above).
inline double eccentricOrbitHazardSuppression(double eccentricity) {
    static constexpr double keys[]={0.0000,0.0500,0.1000,0.1500,0.2000,
        0.2500,0.3000,0.3500,0.4000,0.4500,0.5000,0.5500,0.6000,0.6500,
        0.7000,0.7500,0.8000,0.8500,0.9000,0.9300,0.9500,0.9700,0.9900};
    static constexpr double values[]={1.000000,0.995009,0.980140,0.955704,
        0.922208,0.880335,0.830924,0.774946,0.713472,0.647646,0.578663,
        0.507742,0.436110,0.364990,0.295604,0.229184,0.167007,0.110485,
        0.061352,0.036433,0.022231,0.010466,0.000853};
    // INTERPOLATED IN e^2, not in e (audit 340).  Near a circle S(e) is
    // quadratic, S = 1 - 2 e^2 + O(e^4) (it equals the classical
    // dL/dE ratio f(e) = (1-e^2)^(3/2)/(1+e^2/2) there, audit 329, and the
    // node 0.05 -> 0.995009 = f(0.05) shows it).  Linear interpolation in e
    // made it LINEAR between the nodes 0 and 0.05 and overstated the
    // suppression 5-25x at e ~ 1e-3..1e-2 -- the eccentricities the
    // spin-orbit transport gives a circular orbit -- which produced the
    // systematic o-Ps/p-Ps cascade-time difference of -1e-4 (audit 339).
    // The node values are unchanged.
    static const auto squaredKeys=[]{
        std::array<double,std::size(keys)> squared{};
        for(std::size_t i=0;i<std::size(keys);++i) squared[i]=keys[i]*keys[i];
        return squared;
    }();
    const double e=std::clamp(eccentricity,0.0,0.999);
    return interpolateMonotonicTable(squaredKeys.data(),values,
        static_cast<int>(std::size(keys)),e*e);
}

// Count-weighted (power_n/n) quantile of harmonic number, tabulated
// DIRECTLY over (eccentricity, cumulative probability) -- see the
// comment above interpolateMonotonicTable for why this replaced an
// earlier, scale-invariance-based version.  18 eccentricities x 16
// quantile levels, each entry independently computed (same DFT-based
// decomposition as eccentricOrbitHazardSuppression, N=8192 samples,
// nmax up to 6000, i.e. this is not an extrapolation of a smaller
// calibration set the way the replaced version was); bilinearly
// interpolated in both dimensions.  The final quantile column (u=1)
// caps each row at 1.5x its own 0.999 entry -- a deliberately
// conservative ceiling for the near-never-hit u->1 edge of a continuous
// draw, not a truncation artifact the way an earlier draft's naive
// summation cutoff was.
inline double eccentricOrbitHarmonicNumberTable(double eccentricity,double uniformDraw) {
    static constexpr double eccentricityGrid[]={0.0000,0.1000,0.2000,
        0.3000,0.4000,0.5000,0.6000,0.6500,0.7000,0.7500,0.8000,0.8500,
        0.9000,0.9300,0.9450,0.9600,0.9700,0.9800};
    static constexpr double quantileGrid[]={0.0000,0.0500,0.1000,0.2000,
        0.3000,0.4000,0.5000,0.6000,0.7000,0.8000,0.9000,0.9500,0.9900,
        0.9950,0.9990,1.0000};
    static constexpr double harmonicTable[][16]={
        {1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1},
        {1,1,1,1,1,1,1,1,1,1,1,1,2,2,2,3},
        {1,1,1,1,1,1,1,1,1,1,1,2,2,3,3,4},
        {1,1,1,1,1,1,1,1,1,1,2,2,3,3,4,6},
        {1,1,1,1,1,1,1,1,1,2,2,3,4,5,6,9},
        {1,1,1,1,1,1,1,2,2,2,3,4,6,6,8,12},
        {1,1,1,1,1,1,2,2,3,3,4,6,8,10,12,18},
        {1,1,1,1,1,2,2,3,3,4,6,7,10,12,15,22},
        {1,1,1,1,2,2,3,3,4,5,7,9,13,15,20,30},
        {1,1,1,1,2,3,3,4,5,7,9,12,18,20,26,39},
        {1,1,1,2,3,3,4,6,7,9,13,17,25,29,38,57},
        {1,1,1,2,4,5,6,8,11,14,20,26,40,46,59,88},
        {1,1,2,4,6,8,11,15,19,26,37,48,74,85,111,166},
        {1,2,3,6,10,14,19,25,33,44,63,82,127,146,191,286},
        {1,2,4,9,14,20,27,35,47,63,91,118,183,210,275,412},
        {1,3,6,13,21,31,42,56,75,101,146,191,295,340,445,668},
        {1,4,9,19,32,46,64,86,115,155,224,294,455,525,687,1030},
        {1,7,15,34,56,84,116,157,209,284,411,540,840,970,1286,1929},
    };
    constexpr int eCount=static_cast<int>(std::size(eccentricityGrid));
    constexpr int qCount=static_cast<int>(std::size(quantileGrid));
    const double e=std::clamp(eccentricity,0.0,eccentricityGrid[eCount-1]);
    const double u=std::clamp(uniformDraw,0.0,1.0);
    int ei=1;
    while(ei<eCount-1&&e>eccentricityGrid[ei]) ++ei;
    int qi=1;
    while(qi<qCount-1&&u>quantileGrid[qi]) ++qi;
    const double eSpan=eccentricityGrid[ei]-eccentricityGrid[ei-1];
    const double eT=eSpan>0.0?(e-eccentricityGrid[ei-1])/eSpan:0.0;
    const double qSpan=quantileGrid[qi]-quantileGrid[qi-1];
    const double qT=qSpan>0.0?(u-quantileGrid[qi-1])/qSpan:0.0;
    const double lowELowQ=harmonicTable[ei-1][qi-1];
    const double lowEHighQ=harmonicTable[ei-1][qi];
    const double highELowQ=harmonicTable[ei][qi-1];
    const double highEHighQ=harmonicTable[ei][qi];
    const double lowE=lowELowQ+qT*(lowEHighQ-lowELowQ);
    const double highE=highELowQ+qT*(highEHighQ-highELowQ);
    return lowE+eT*(highE-lowE);
}

// exactHarmonicShare, coRotatingHarmonicShare, coRotatingOverNetCount,
// eccentricOrbitHarmonicNumberExact: multipole_photons.hpp since audit 410
// (the mechanical path draws the same harmonic).

// The rule functions of audits 560, 583, 585 and 613 (s-state, up-channel,
// down-channel and s-state E2 rates): crem_trajectory.hpp since audit 624, so
// that the mechanical path calls the same functions.

inline double eccentricOrbitHarmonicNumber(double eccentricity,
                                           double uniformDraw,
                                           bool coRotating=false) {
    static const bool table=std::getenv("CREM_HARMONIC_TABLE")!=nullptr;
    return table?eccentricOrbitHarmonicNumberTable(eccentricity,uniformDraw)
                :eccentricOrbitHarmonicNumberExact(eccentricity,uniformDraw,
                                                   coRotating);
}

// Time for the closed-form inspiral to carry the orbit from a_i to a_f at
// fixed eccentricity.  Radiation actually circularizes the orbit, so holding
// e fixed is an approximation; it is stated on the panel that uses this.
inline double classicalInspiralSeconds(double initialSemiMajorAxis,
                                double finalSemiMajorAxis,
                                double eccentricity) {
    const double factor=dipoleEccentricityFactor(eccentricity);
    if(!(initialSemiMajorAxis>finalSemiMajorAxis)||!std::isfinite(factor))
        return std::numeric_limits<double>::quiet_NaN();
    return (std::pow(initialSemiMajorAxis,3.0)-std::pow(finalSemiMajorAxis,3.0))
        /(3.0*classicalInspiralCoefficient()*factor);
}

// DIPOLE ANALOGUE OF PETERS (audit 857): orbit-averaged electric-dipole
// radiation on a Kepler ellipse, letting e evolve (classicalInspiralSeconds
// above holds e fixed).  With <r^-4> = (1+e^2/2)/(a^4 (1-e^2)^(5/2)) and
// <r^-3> = 1/(a^3 (1-e^2)^(3/2)):
//   da/dt = -C (1+e^2/2)/(a^2 (1-e^2)^(5/2)),  de/dt = -(3C/4) e/(a^3 (1-e^2)^(3/2)),
// so a (1-e^2)/e^(4/3) is conserved, and the time from (a0, e0) until a = r is
//   T = (4/(3C)) [a0^3 s0^5/(1+s0)^2 - r^3 s^5/(1+s)^2],  s = sqrt(1-e^2),
// with e at a = r from the invariant.  e0 -> 0 gives (a0^3 - r^3)/(3C).
// Peters (1964) is the QUADRUPOLE (gravitational) counterpart; this is the
// same orbit-averaging for the dipole.
inline double dipoleCircularizingInspiralSeconds(double initialSemiMajorAxis,
                                                 double initialEccentricity,
                                                 double finalSemiMajorAxis) {
    const double C=classicalInspiralCoefficient();
    const double e0=initialEccentricity;
    if(!(initialSemiMajorAxis>finalSemiMajorAxis)||!(e0>=0.0)||!(e0<1.0))
        return std::numeric_limits<double>::quiet_NaN();
    const auto piece=[](double a,double e){
        const double s=std::sqrt(1.0-e*e);
        return a*a*a*std::pow(s,5.0)/((1.0+s)*(1.0+s)); };
    double ef=0.0;
    if(e0>0.0) {
        const double invariant=initialSemiMajorAxis*(1.0-e0*e0)/std::cbrt(e0*e0*e0*e0);
        double lo=0.0, hi=e0;                // a(e) = invariant e^(4/3)/(1-e^2) rises with e
        for(int i=0;i<200;++i) {
            const double mid=0.5*(lo+hi);
            const double a=invariant*std::cbrt(mid*mid*mid*mid)/(1.0-mid*mid);
            (a<finalSemiMajorAxis?lo:hi)=mid;
        }
        ef=0.5*(lo+hi);
    }
    return 4.0/(3.0*C)*(piece(initialSemiMajorAxis,e0)-piece(finalSemiMajorAxis,ef));
}

// Audit 858 (print only): eccentricity the orbit-averaged dipole equations
// above predict at semi-major axis a, from the invariant a(1-e^2)/e^(4/3).
inline double dipoleCircularizingEccentricity(double initialSemiMajorAxis,
                                              double initialEccentricity,
                                              double semiMajorAxis) {
    const double e0=initialEccentricity;
    if(!(e0>0.0)||!(e0<1.0)) return 0.0;
    if(!(semiMajorAxis<initialSemiMajorAxis)) return e0;
    const double invariant=initialSemiMajorAxis*(1.0-e0*e0)/std::cbrt(e0*e0*e0*e0);
    double lo=0.0, hi=e0;
    for(int i=0;i<200;++i) {
        const double mid=0.5*(lo+hi);
        const double a=invariant*std::cbrt(mid*mid*mid*mid)/(1.0-mid*mid);
        (a<semiMajorAxis?lo:hi)=mid;
    }
    return 0.5*(lo+hi);
}

// Periapsis distance of the two-body Kepler ellipse with the given specific
// (per unit reduced mass) energy and angular momentum -- the same formula
// simulate() already uses for its InitialConditions.predictedClosestApproach.
inline double osculatingPeriapsis(const OsculatingElements& elements,
                           double attractionParameter) {
    if(!(elements.specificAngularMomentum!=0.0)) return 0.0;
    const double eccentricity=std::sqrt(std::max(0.0,1.0
        +2.0*elements.specificEnergy*elements.specificAngularMomentum
            *elements.specificAngularMomentum
            /(attractionParameter*attractionParameter)));
    return elements.specificAngularMomentum*elements.specificAngularMomentum
        /(attractionParameter*(1.0+eccentricity));
}

// Apoapsis of the two-body Kepler ellipse -- osculatingPeriapsis's mirror
// root (a(1+e) instead of a(1-e)).  Infinity for an unbound (e>=1) orbit.
inline double osculatingApoapsis(const OsculatingElements& elements,
                          double attractionParameter) {
    const double L=elements.specificAngularMomentum;
    if(!(L!=0.0)) return 0.0;
    const double eccentricity=std::sqrt(std::max(0.0,1.0
        +2.0*elements.specificEnergy*L*L
            /(attractionParameter*attractionParameter)));
    if(!(eccentricity<1.0)) return std::numeric_limits<double>::infinity();
    return L*L/(attractionParameter*(1.0-eccentricity));
}

// Unperturbed Kepler period at the given specific energy; used only to size
// the one-orbit measurement window, not to compute the reported lifetime.
inline double osculatingPeriod(double specificEnergy,double attractionParameter) {
    const double semiMajorAxis=-attractionParameter/(2.0*specificEnergy);
    return 2.0*pi*std::sqrt(semiMajorAxis*semiMajorAxis*semiMajorAxis
        /attractionParameter);
}

// Radial potential energy (per unit reduced mass) of the Plummer-softened
// Coulomb interaction the dynamics uses (section 73):
//
//     U(r) = -attractionParameter / sqrt(r^2 + floor^2),
//     F_r(r) = -dU/dr = -attractionParameter * r / (r^2 + floor^2)^(3/2),
//
// the same potential as conservativeParticleEnergy and coulombForces, and
// the static limit of lienardWiechertField.  It used to be
// -(attractionParameter/floor) atan(floor/r), the potential of the force
// -attractionParameter/(r^2+floor^2) that clampedSeparationVector produced
// before the forces were made gradients of the energies (section 60) and
// the retarded fields were softened the same way (65-66), so the secular
// turning points and period described a different force law than the
// trajectory.  One smooth formula for every r > 0; -> -attractionParameter/r
// for r >> floor.
inline double regularizedPotentialEnergy(double r,double attractionParameter,
                                  double floor) {
    return -attractionParameter/std::sqrt(r*r+floor*floor);
}

// Radius where the softened force balances the centrifugal term for angular
// momentum L -- the circular-orbit radius under this force law.  Setting
// -dU/dr = L^2/r^3 gives
//
//     attractionParameter * r^4 = L^2 * (r^2 + floor^2)^(3/2),
//
// whose left side over the right, r^4/(r^2+floor^2)^(3/2), increases
// monotonically from 0 to infinity, so there is exactly one positive root.
// It reduces to the Kepler circular radius L^2/attractionParameter as
// floor -> 0.  Found by bisection on a bracket doubled until it holds a root.
inline double criticalRadius(double L,double attractionParameter,double floor) {
    const auto balance=[&](double r) {
        return attractionParameter*r*r*r*r
            -L*L*std::pow(r*r+floor*floor,1.5);
    };
    double lo=std::numeric_limits<double>::min();
    double hi=2.0*(floor+L*L/attractionParameter);
    for(int i=0;i<200&&!(balance(hi)>0.0);++i) hi*=2.0;
    for(int i=0;i<200;++i) {
        const double mid=0.5*(lo+hi);
        if(balance(mid)>0.0) hi=mid; else lo=mid;
    }
    return 0.5*(lo+hi);
}

struct RegularizedTurningPoints {
    double periapsis,apoapsis;
    // False only in the naive-fallback branch below: there periapsis/
    // apoapsis are NOT roots of h(r) (h(r_min) missed even the marginal
    // circular-orbit tolerance, so no such roots exist), they are the plain
    // osculatingPeriapsis/osculatingApoapsis values returned as the
    // least-bad guess for STATE CONSTRUCTION (regularizedPeriapsis, via
    // osculatingPeriapsisState, where any single r is better than none).
    // regularizedPeriod's quadrature integrates h(r) between periapsis and
    // apoapsis, which is only valid when they truly are h's roots -- with
    // the naive fallback pair instead, h is negative at every quadrature
    // node (that is exactly what "not even marginal" means), so every node
    // gets skipped and the sum silently comes out zero.  Measured directly
    // (seed 5, the checkpoint where h(r_min)/localScale missed the 5%
    // margin by roughly a percentage point): regularizedPeriod returned
    // 0 ps before this flag existed to stop it from even trying.
    bool exact;
};

// Periapsis and apoapsis under the Plummer-softened force law
// (regularizedPotentialEnergy), replacing the naive (pure 1/r) formulas
// osculatingPeriapsis/osculatingApoapsis wherever the orbit's own scale
// approaches separationFloor().  h(r) = specificEnergy -
// regularizedPotentialEnergy(r) - L^2/(2r^2) is smooth for every r > 0 --
// no piecewise construction, unlike the hard-clamp regularization this
// replaces, since the force itself is now one formula everywhere -- concave
// with a single interior maximum at r = criticalRadius(...), and
// h -> -infinity as r -> 0 (centrifugal term dominates) or r -> infinity
// (bound orbit, specificEnergy < 0), so it has at most two roots straddling
// that maximum, found by bisecting on each side of it.  Cost is negligible
// (a few hundred evaluations of an elementary function) against the
// mechanical integration this sizes a measurement for, so -- unlike the
// hard-clamp predecessor -- there is no need to shortcut to the naive
// formula when the orbit is far from the barrier: the exact formula already
// reduces to it there (the correction is a part in 10^7 at Bohr-radius
// scale), so always using it is both simpler and correct everywhere.
//
// If h(r_min) itself is not positive, the (E,L) pair has no strictly
// accessible orbit at all under this force law -- but h is smooth in (E,L),
// so a small negative h(r_min) means the pair is almost exactly circular AT
// r_min (h(r_min)=0 is precisely that circular orbit), not that no orbit
// exists.  Comparing |h(r_min)| against the local force scale there
// (attractionParameter*r_min^2/(r_min^2+floor^2)^(3/2), force(r_min)*r_min, the
// specific potential step across a distance ~r_min) keeps the margin
// scale-free.  Within that margin both turning points collapse to r_min (a
// genuinely circular orbit); beyond it the naive values are returned as the
// least-bad fallback, since fabricating a root that is not there would be
// worse than saying so.
inline RegularizedTurningPoints regularizedTurningPoints(
    const OsculatingElements& elements,double attractionParameter,
    double floor) {
    const double naivePeriapsis=
        osculatingPeriapsis(elements,attractionParameter);
    const double naiveApoapsis=
        osculatingApoapsis(elements,attractionParameter);
    const double L=elements.specificAngularMomentum;
    if(!(floor>0.0)||!(L!=0.0)) return {naivePeriapsis,naiveApoapsis,false};
    const double rMin=criticalRadius(L,attractionParameter,floor);
    if(!(rMin>0.0)||!std::isfinite(rMin))
        return {naivePeriapsis,naiveApoapsis,false};
    const auto h=[&](double r) {
        return elements.specificEnergy
            -regularizedPotentialEnergy(r,attractionParameter,floor)
            -L*L/(2.0*r*r);
    };
    const double hAtMin=h(rMin);
    if(!(hAtMin>0.0)) {
        const double localScale=attractionParameter*rMin*rMin
            /std::pow(rMin*rMin+floor*floor,1.5);
        constexpr double marginalRelativeTolerance=0.05;
        if(localScale>0.0&&-hAtMin<=marginalRelativeTolerance*localScale)
            return {rMin,rMin,true};
        return {naivePeriapsis,naiveApoapsis,false};
    }
    double periapsisLo=std::numeric_limits<double>::min();
    double periapsisHi=rMin;
    for(int i=0;i<200;++i) {
        const double mid=0.5*(periapsisLo+periapsisHi);
        if(h(mid)>0.0) periapsisHi=mid; else periapsisLo=mid;
    }
    double apoapsisLo=rMin;
    double apoapsisHi=(std::isfinite(naiveApoapsis)&&naiveApoapsis>rMin)
        ?naiveApoapsis:2.0*rMin;
    for(int i=0;i<200&&!(h(apoapsisHi)<0.0);++i) apoapsisHi*=2.0;
    for(int i=0;i<200;++i) {
        const double mid=0.5*(apoapsisLo+apoapsisHi);
        if(h(mid)>0.0) apoapsisLo=mid; else apoapsisHi=mid;
    }
    return {0.5*(periapsisLo+periapsisHi),0.5*(apoapsisLo+apoapsisHi),true};
}

inline double regularizedPeriapsis(const OsculatingElements& elements,
                            double attractionParameter,double floor) {
    return regularizedTurningPoints(elements,attractionParameter,floor)
        .periapsis;
}

// Regularized orbital period, replacing osculatingPeriod() once the orbit's
// own scale approaches separationFloor().  osculatingPeriod() sizes the
// one-orbit measurement window in estimateCremCollapse(); once
// regularizedTurningPoints() starts differing materially from the naive
// values, that window is no longer one true period of the actual (softened)
// orbit, and the mismatch compounds into the jump extrapolation the same
// way periapsis's own mismatch did before it was fixed (c909ee8/2bb2751).
//
// No closed form exists here in general -- the softened force does not
// admit the standard eccentric-anomaly substitution -- so the period is
// found by direct quadrature of T = 2 * integral[r_p,r_a] dr / sqrt(2 h(r)),
// using the substitution r(theta) = (r_p+r_a)/2 + (r_a-r_p)/2 * cos(theta),
// theta in (0,pi): this removes BOTH endpoint (turning-point) singularities
// for ANY smooth h with simple roots there, because near either root
// h(r) ~ h'(r_root)*(r-r_root) while r(theta)-r_root ~ -/+(r_a-r_p)/4 *
// theta^2 near theta=0/pi, so h(r(theta)) ~ theta^2 while dr/dtheta ~ theta,
// and the ratio in the integrand stays finite.  h is now the single smooth
// formula everywhere (no piecewise potential to match across a boundary the
// way the hard-clamp version needed), so this integral is, if anything,
// better conditioned than its predecessor: there is no interior kink in
// curvature left for the quadrature to sit near.
//
// Fixed-node midpoint quadrature is used rather than Gauss-Legendre so no
// tabulated node/weight constants need transcribing; every node falls
// strictly inside (0,pi), so the removable endpoint singularities are never
// evaluated at all.  N=200 carries over unchanged from the hard-clamp
// version (checked there to machine precision against the closed form in
// the far-field limit); cost is negligible either way (a few hundred h(r)
// evaluations against the full mechanical integration this sizes the window
// for), and always running the same quadrature -- rather than shortcutting
// to osculatingPeriod() far from the barrier -- keeps this function as
// simple as regularizedTurningPoints() above for the same reason.
inline double regularizedPeriod(const OsculatingElements& elements,
                         double attractionParameter,double floor) {
    const double naive=osculatingPeriod(
        elements.specificEnergy,attractionParameter);
    if(!(floor>0.0)) return naive;
    const RegularizedTurningPoints turningPoints=
        regularizedTurningPoints(elements,attractionParameter,floor);
    // Naive fallback (turningPoints.exact == false): periapsis/apoapsis are
    // NOT roots of h(r) below, so integrating between them is meaningless --
    // h is negative at every quadrature node (that is exactly what "missed
    // even the marginal tolerance" means), every node gets skipped, and the
    // sum silently comes out zero.  Measured directly: this is precisely
    // what happened before this check existed (seed 5, one checkpoint whose
    // h(r_min)/localScale missed the 5% margin by about a point -- naive is
    // still the least-bad state-construction guess regularizedPeriapsis
    // hands to osculatingPeriapsisState in that case, but it is not a valid
    // integration bound here, so this falls back to osculatingPeriod()
    // instead of the quadrature).
    if(!turningPoints.exact) return naive;
    const double periapsis=turningPoints.periapsis;
    const double apoapsis=turningPoints.apoapsis;
    const double L=elements.specificAngularMomentum;
    if(!(apoapsis>periapsis)) {
        // Degenerate: both turning points collapsed onto (about) the same
        // radius -- regularizedTurningPoints' own marginal branch, an orbit
        // sitting almost exactly at the bottom of the effective-potential
        // well.  The RADIAL period is not just small there, it is the wrong
        // question: for a force law that does not satisfy Bertrand's
        // theorem, radial and angular period differ, and "one orbit" for a
        // near-circular orbit means one REVOLUTION, not one (vanishing)
        // radial oscillation.  phi-dot = L/r^2 by definition of specific
        // angular momentum, so the angular period is 2*pi*r^2/L at the
        // shared radius.
        const double r=0.5*(periapsis+apoapsis);
        return (L!=0.0)?2.0*pi*r*r/std::abs(L):naive;
    }
    const auto h=[&](double r) {
        return elements.specificEnergy
            -regularizedPotentialEnergy(r,attractionParameter,floor)
            -L*L/(2.0*r*r);
    };
    constexpr int quadratureNodes=200;
    double halfPeriod=0.0;
    for(int i=0;i<quadratureNodes;++i) {
        const double theta=(static_cast<double>(i)+0.5)*pi
            /static_cast<double>(quadratureNodes);
        const double r=0.5*(periapsis+apoapsis)
            +0.5*(apoapsis-periapsis)*std::cos(theta);
        const double radialKineticEnergyTimesTwo=2.0*h(r);
        if(!(radialKineticEnergyTimesTwo>0.0)) continue; // guard only; every
            // node sits strictly between the turning points, so this should
            // not trigger, but a stray non-finite h must not poison the sum.
        halfPeriod+=std::sin(theta)/std::sqrt(radialKineticEnergyTimesTwo);
    }
    halfPeriod*=0.5*(apoapsis-periapsis)*pi/static_cast<double>(quadratureNodes);
    return 2.0*halfPeriod;
}

// Dipole-dipole interaction energy at separation r, averaged over the ONE
// thing the osculating representation genuinely does not know: where in its
// orbital plane the pair is.
//
// Older osculating checkpoints reset the plane to canonical x-y and put the
// separation along +x.  That was sound for a collapse-time estimate using
// only |E| and |L|, but not for the angular factor
// mu1.mu2 - 3(mu1.n)(mu2.n), which depends on the direction of n relative to
// the moments.  Using that convention's n = x gave an answer that was not
// merely imprecise but could carry the WRONG SIGN: checked against the
// correct average on random configurations, -0.268 against +0.484 in one of
// four trials.  The checkpoint now carries a real apsidal line, but this
// terminal-energy diagnostic deliberately retains its phase-marginalized
// definition so it stays independent of an unobserved terminal anomaly.
//
// The true anomaly at termination is unknowable here for the same reason the
// photon-firing code states for its own emission azimuth: only the elements
// survive the secular step, not the phase.  What IS tracked is the orbital
// plane normal.  So the azimuth is averaged out rather than guessed, using
//
//     <n_i n_j> = (delta_ij - L_i L_j)/2   for n uniform in the plane,
//
// which turns the angular factor into
//
//     <mu1.mu2 - 3(mu1.n)(mu2.n)> = -(mu1.mu2)/2 + 3(mu1.L)(mu2.L)/2,
//
// verified against brute-force azimuth integration to 1e-16.  No 1/r^3
// weighting enters: r is fixed at the terminal periapsis, so the average is
// uniform in azimuth at that one radius, not an orbit average.
//
// The radial profile is the regularized one the field code uses, so this
// agrees with regularizedDipoleInteractionEnergy term by term and reduces to
// the point-dipole result where the regulator is inactive.
inline double azimuthAveragedDipoleEnergy(double separation,
                                   const Vec3& firstDipole,
                                   const Vec3& secondDipole,
                                   const Vec3& orbitNormal) {
    if(!(separation>0.0)) return 0.0;
    if(magneticLoopSector()) {   // audit 1444: loop energy only in the legacy Ps loop sector
        // Plummer current-loop dipole (electrodynamics.hpp, pairDipoleField):
        // U = mu0/(4 pi) [mu1.mu2 - 3 (r^2/rho^2)(mu1.n)(mu2.n)] / rho^3
        //     - mu0/(4 pi) 3 eps^2 mu1.mu2 / rho^5,
        // the last term being the contact (magnetization) energy, which does
        // not depend on the azimuth.
        const double softening=magneticDipoleRadius();
        const double rhoSquared=separation*separation+softening*softening;
        const double moments=dot(firstDipole,secondDipole);
        const double alongNormal=dot(firstDipole,orbitNormal)
            *dot(secondDipole,orbitNormal);
        const double averagedRadial=0.5*(moments-alongNormal);
        return (mu0/(4.0*pi))*((moments
            -3.0*(separation*separation/rhoSquared)*averagedRadial)
            /std::pow(rhoSquared,1.5)
            -3.0*softening*softening*moments/std::pow(rhoSquared,2.5));
    }
    const MagneticRadialProfile profile=magneticRadialProfile(separation);
    const double transverse=2.0*profile.vectorPotentialFactor
        +separation*profile.firstDerivative;
    const double radial=-separation*profile.firstDerivative;
    const double moments=dot(firstDipole,secondDipole);
    const double alongNormal=dot(firstDipole,orbitNormal)
        *dot(secondDipole,orbitNormal);
    // U = -mu1 . B_reg(mu2), with <(mu1.n)(mu2.n)> substituted for the
    // unknown azimuth.
    const double averagedRadial=0.5*(moments-alongNormal);
    return -(mu0/(4.0*pi))*(moments*transverse+averagedRadial*radial);
}

// Periapsis of the FULL effective potential, dipole term included.
//
// Why this exists.  osculatingPeriapsis() inverts the Kepler relation, so it
// describes a potential that is Coulomb and centrifugal and nothing else.  For
// most of a collapse that is exact enough to ignore: the dipole term goes as
// 1/r^3 against Coulomb's 1/r, so at a_Ps it is 1e-6 of the potential.  At the
// terminal radius it is not.  Measured at the Compton barrier, the
// azimuth-averaged dipole energy has a spread of 3332 eV against 7449 eV of
// Coulomb -- 44.7% -- and is LARGER than the terminal binding it is being
// compared against (2561 eV).  Since the stopping rule tests periapsis against
// comptonBarrierRadius, that omission sat exactly where the decision is taken:
// a sensitivity test on the production terminal orbit put only 1.5% of
// orientations within +-5% of the Kepler turning point, 57% deeper and 36%
// unable to reach it at all.
//
// Why the element does not need changing.  elements.specificEnergy is seeded
// as (KE + U_coulomb) at a_Ps, where U_dipole is 1e-6 of the potential, and
// afterwards decreases only by the radiated energy.  What is conserved
// (radiation aside) is KE + U_coulomb + U_dipole, so
//
//     elements.specificEnergy = (KE + U_coulomb)|now + U_dipole|now,
//
// i.e. the element already IS the total specific energy; it is only the
// INVERSION back to a radius that assumed a Coulomb-only potential.  So the
// element keeps its Kepler meaning for a, e and the period -- the eight call
// sites that read it that way are untouched -- and the dipole enters here,
// where a radius is actually being solved for.
//
// Returns the innermost radius the pair can reach.  When the dipole term is
// repulsive enough that no radius below the current orbit is accessible, the
// pair stalls rather than continuing inward, and the stall radius is returned:
// that is a physical outcome the Coulomb-only rule could not express.
inline double dipoleAwarePeriapsis(const OsculatingElements& elements,
                            double attractionParameter,
                            const Vec3& firstDipole,const Vec3& secondDipole,
                            const Vec3& orbitNormal,double reducedMass) {
    const double keplerPeriapsis=
        osculatingPeriapsis(elements,attractionParameter);
    if(!(keplerPeriapsis>0.0)||!std::isfinite(keplerPeriapsis))
        return keplerPeriapsis;
    const double L=elements.specificAngularMomentum;
    if(!(L!=0.0)||!(reducedMass>0.0)) return keplerPeriapsis;
    // h(r) = eps - U_coulomb - U_dipole - centrifugal.  Positive where the
    // motion is allowed.
    // Charge-dipole (spin-orbit) energy at the TURNING POINT, where the form
    // is exact rather than an orbit average: v_r = 0 there, so the velocity is
    // purely tangential with magnitude L/(mu r), and v x r_hat lies along the
    // orbit normal with that same magnitude.  Substituting into
    //
    //     U_so = (mu0/4pi) q1 (mu2 - mu1).(v1 x r12) / r^2      (regularized)
    //
    // and using v1 = (mu/m1) v_rel gives a term that depends only on r and L,
    // which is what lets it enter this radial equation at all.  See
    // chargeDipoleInteractionEnergy in electrodynamics.hpp for the derivation
    // and for why it is the DIFFERENCE of the moments, not the sum.
    //
    // SIZE, measured on a real trajectory rather than estimated: |U_so|/|U_C|
    // is 2.52e-06 at a_Ps, where it is LARGER than the azimuth-averaged
    // dipole-dipole term beside it (1.37e-06).  It scales as L/r^2, and since
    // L itself falls from 1 hbar to ~0.045 hbar over the inspiral, it reaches
    // a few percent of the Coulomb term at the barrier for a typical
    // orientation -- not the 34% an audit estimate suggested, which assumed
    // both the maximising orientation and the full 2 mu_B rather than the
    // ~0.38 mu_B that |(mu2-mu1).n| actually measures.
    //
    // IT IS INDEPENDENTLY VERIFIED, contrary to what this comment used to
    // say.  The check is the obvious one and was simply not thought of:
    // evaluate the secular form and chargeDipoleInteractionEnergy on the SAME
    // turning-point state and require them to agree.  Run, it found two bugs
    // in the hand-derived closed form that used to sit here -- see the note at
    // spinOrbit below.  Since that form is now gone and this calls the ledger
    // function directly, the identity holds by construction.
    //
    // The null result that had been offered as reassurance -- "it changed
    // nothing across 20 paired trajectories" -- was true and carried no
    // information: a term whose orientation factor is randomly signed, and
    // whose overall sign was wrong, is statistically indistinguishable in
    // aggregate from the correct one.  The absence of an effect was evidence
    // that the test had no power, not that the term was harmless.
    //
    // Measured properly, with the corrected term and all 24 trajectories
    // completing so the comparison is paired rather than censoring-limited:
    // collapse median 208.007 ps and mean 223.308 +/- 37.95 ps are IDENTICAL
    // with and without it, terminal binding identical, and exactly one
    // trajectory in 24 moves from the retardation limit to the Compton
    // barrier.  So it remains nearly inert -- but that is now a measurement of
    // a correct term rather than of a broken one.
    const double normalNorm=orbitNormal.norm();
    const Vec3 normalHat=normalNorm>0.0?orbitNormal*(1.0/normalNorm):Vec3{};
    const double firstMass=activePair.first.mass;
    const double secondMassHere=activePair.second.mass;
    const double totalMassHere=firstMass+secondMassHere;
    // Any unit vector spanning the orbital plane; the turning-point geometry
    // is r along it and the velocity perpendicular, in the plane.
    const Vec3 seedAxis=std::abs(normalHat.x)<0.9
        ?Vec3{1.0,0.0,0.0}:Vec3{0.0,1.0,0.0};
    Vec3 radialHat=cross(seedAxis,normalHat);
    const double radialHatNorm=radialHat.norm();
    if(radialHatNorm>0.0) radialHat=radialHat*(1.0/radialHatNorm);
    const Vec3 tangentialHat=cross(normalHat,radialHat);
    const auto h=[&](double r) {
        if(!(r>0.0)) return -std::numeric_limits<double>::infinity();
        const double dipole=azimuthAveragedDipoleEnergy(
            r,firstDipole,secondDipole,orbitNormal)/reducedMass;
        // Evaluated by BUILDING the turning-point state and calling
        // chargeDipoleInteractionEnergy -- the same function the mechanical
        // ledger uses, not a second copy of its formula.
        //
        // The second copy is exactly what went wrong.  A hand-derived closed
        // form was used here first, and cross-checking it against this
        // function on the same state showed it wrong in TWO ways: the sign
        // (v x r_hat = -v L_hat, not +v L_hat, so the term entered with the
        // wrong sign on every trajectory) and the short-range regularization,
        // which drifted to a factor of 2 by the Compton barrier because the
        // ledger clamps the separation vector and the closed form did not.
        // Ratios measured against the ledger were -1.99992, -1.01 and
        // -1.00000 at 1, 10 and 547.5 r*.  One prescription, called once, is
        // the whole point -- the same lesson as quantumFor.
        double spinOrbit=0.0;
        if(firstMass>0.0&&totalMassHere>0.0&&radialHatNorm>0.0&&r>0.0) {
            const double tangentialSpeed=L/r;   // v_r = 0 at the turning point
            State turningPoint{};
            turningPoint.firstPosition=
                radialHat*(r*secondMassHere/totalMassHere);
            turningPoint.secondPosition=
                radialHat*(-r*firstMass/totalMassHere);
            turningPoint.firstVelocity=
                tangentialHat*(tangentialSpeed*secondMassHere/totalMassHere);
            turningPoint.secondVelocity=
                tangentialHat*(-tangentialSpeed*firstMass/totalMassHere);
            // The ledger term is the motional ELECTRIC dipole in the
            // partner's Coulomb field (-p.E), so the turning-point state
            // needs p as well as mu: set the carried moments as proper
            // moments and let synchronizeCovariantDipoles boost them.
            // Audit 854 (CREM_PERIAPSIS_SO_THOMAS=1, default off, without it
            // bit for bit): the Thomas term in the limit 1/2 (form Z, audit
            // 843): coupling kappa_p = g_p/2 - (1/2)(m_o/M) instead of g_p/2,
            // i.e. each moment scaled by f_p = 1 - (m_o/M)/g_p (the energy is
            // linear in each moment).  Positronium: f = 0.7503.
            static const bool thomas854=std::getenv("CREM_PERIAPSIS_SO_THOMAS")!=nullptr;
            double f1=1.0, f2=1.0;
            if(thomas854) {
                f1=1.0-(secondMassHere/totalMassHere)/std::abs(firstGFactor);
                f2=1.0-(firstMass/totalMassHere)/std::abs(secondGFactor);
                static bool printed854=false;
                if(!printed854) { printed854=true; std::fprintf(stderr,"PAIR PERISO854 on f1 %.6f f2 %.6f\n",f1,f2); }
            }
            turningPoint.firstProperDipole=firstDipole*f1;
            turningPoint.secondProperDipole=secondDipole*f2;
            synchronizeCovariantDipoles(turningPoint);
            spinOrbit=chargeDipoleInteractionEnergy(turningPoint)/reducedMass;
        }
        return elements.specificEnergy+attractionParameter/r
            -dipole-spinOrbit-L*L/(2.0*r*r);
    };
    // The Kepler periapsis is the answer when the dipole is negligible, so
    // start from it and walk outward or inward as the sign of h dictates.
    const double apoapsis=osculatingApoapsis(elements,attractionParameter);
    // Whether `outer` is a MEANINGFUL bound (the apoapsis of an eccentric
    // orbit) or an arbitrary one.  For a circular orbit apoapsis == periapsis,
    // so the ternary falls through to 2*periapsis, which bounds nothing
    // physical -- and the "nowhere accessible" exit below then RETURNS it.
    const bool outerIsPhysical=
        std::isfinite(apoapsis)&&apoapsis>keplerPeriapsis;
    const double outer=outerIsPhysical?apoapsis:keplerPeriapsis*2.0;
    // DEGENERATE DOUBLE ROOT -- a circular orbit.  There h has a double root
    // AT the Kepler periapsis, so h(keplerPeriapsis) is zero to round-off,
    // which is not > 0; the code below then took the outward branch, found
    // h(outer) <= 0 as well, and returned `outer` = 2a.  A factor of two in
    // the quantity the stopping rule reads, for exactly the orbits the sharp
    // preparation and the ground-state floor now produce BY CONSTRUCTION.
    //
    // Measured before the fix, on exactly circular orbits with the dipoles
    // zeroed: dipoleAwarePeriapsis/a came out 2 at discriminant 0 or -2e-16
    // and 1 at discriminant +1e-16 -- i.e. it hinged on the sign of round-off.
    // The default configuration's reported terminal periapsis was 1095 r*,
    // which is 2 a_Ps, where the pair actually sits at a_Ps.
    //
    // The right answer at a double root is the root itself.  Tested against
    // the scale of the specific energy, not against zero, so that a genuinely
    // closed region -- a dipole repulsive enough to leave nothing accessible
    // -- still falls through to the branch below.
    const double degeneracyScale=
        1.0e-9*std::abs(elements.specificEnergy);
    if(std::abs(h(keplerPeriapsis))<=degeneracyScale)
        return keplerPeriapsis;
    if(h(keplerPeriapsis)>0.0) {
        // Dipole is attractive here: the pair reaches deeper.  Bracket down.
        double lo=keplerPeriapsis*1.0e-6,hi=keplerPeriapsis;
        if(h(lo)>0.0) return lo;
        for(int i=0;i<200;++i) {
            const double mid=0.5*(lo+hi);
            if(h(mid)>0.0) hi=mid; else lo=mid;
        }
        return 0.5*(lo+hi);
    }
    // Dipole is repulsive here: the turning point has moved outward, so the
    // pair stalls before the Kepler periapsis.  Bracket up towards apoapsis.
    double lo=keplerPeriapsis,hi=outer;
    if(!(h(hi)>0.0)) {
        // Nothing accessible in [periapsis, outer].  For an ECCENTRIC orbit
        // that is a real statement -- the pair cannot get below its apoapsis
        // -- and returning it is right.  For a near-CIRCULAR one it is not:
        // `outer` there is the arbitrary 2*periapsis, and returning it
        // reported the pair at twice its actual radius.
        //
        // Measured, on the production default where the floor parks the pair
        // in an exactly circular ground state (a/a_Ps = 1, L/L_circ = 1,
        // discriminant -1e-14): r_p/a came out 2 whenever the dipole term was
        // repulsive at the Kepler periapsis and 0.998 whenever it was
        // attractive, so the reported terminal periapsis flipped between a
        // and 2a on the SIGN OF THE DIPOLE TERM.  The batch median was
        // 1095 r* -- exactly 2 a_Ps -- for a pair sitting at a_Ps.
        //
        // A circular orbit perturbed by a small repulsive term does not
        // acquire a turning point at 2a; its radial range collapses onto
        // a itself.  Returning the Kepler periapsis is both the right answer
        // there and a far better failure mode than an arbitrary bracket.
        //
        // CORRECTION (audit 341): "nothing accessible" does not follow from
        // h <= 0 at both ends.  A repulsive dipole energy (ortho's
        // antiparallel moments) makes h = -U_dip < 0 at BOTH Kepler turning
        // points while the region between them stays allowed.  On the radial
        // n = 1 orbit after the axial photon this returned the apoapsis,
        // 2a = 365 r*, as the periapsis; the Compton-barrier test never fired
        // and 10 of 48 ortho trajectories stopped on channel closure instead,
        // although h(r) > 0 all the way from 1e-4 r* outward.  So scan
        // outward for the first allowed radius before concluding.
        double previous=keplerPeriapsis,probe=keplerPeriapsis;
        bool allowed=false;
        const double growth=std::pow(outer/keplerPeriapsis,1.0/400.0);
        for(int step=0;step<400&&growth>1.0;++step) {
            probe=previous*growth;
            if(h(probe)>0.0) { allowed=true; break; }
            previous=probe;
        }
        if(!allowed) return outerIsPhysical?outer:keplerPeriapsis;
        lo=previous; hi=probe;
    }
    for(int i=0;i<200;++i) {
        const double mid=0.5*(lo+hi);
        if(h(mid)>0.0) hi=mid; else lo=mid;
    }
    return 0.5*(lo+hi);
}

// Apsidal angle of the FULL potential, in units of pi.
//
// Kepler closes: the angle swept between successive periapsis and apoapsis is
// exactly pi, so w_r = w_phi and the radiated spectrum sits on integer
// multiples of one frequency -- which is what the harmonic machinery below
// assumes when it draws an integer harmonicNumber against a single reference.
// A 1/r^3 term breaks Bertrand's theorem: the orbit precesses, w_r and w_phi
// separate, and the true spectrum moves onto combinations m*w_phi + n*w_r.
//
// This measures how far from pi the model's own orbits actually run.  It is
// diagnostic only -- nothing reads it -- and exists because the stopping rule
// was made dipole-aware while the harmonic, period and eccentricity layer
// stayed Keplerian, so the size of that remaining inconsistency is worth
// being able to measure rather than assume.
inline double apsidalAngleOverPi(const OsculatingElements& elements,
                          double attractionParameter,
                          const Vec3& firstDipole,const Vec3& secondDipole,
                          const Vec3& orbitNormal,double reducedMass) {
    const double L=elements.specificAngularMomentum;
    if(!(L!=0.0)||!(reducedMass>0.0))
        return std::numeric_limits<double>::quiet_NaN();
    const auto radial=[&](double r) {          // 2(eps-U) - L^2/r^2
        if(!(r>0.0)) return -std::numeric_limits<double>::infinity();
        const double dipole=azimuthAveragedDipoleEnergy(
            r,firstDipole,secondDipole,orbitNormal)/reducedMass;
        return 2.0*(elements.specificEnergy+attractionParameter/r-dipole)
            -L*L/(r*r);
    };
    const double keplerPeriapsis=
        osculatingPeriapsis(elements,attractionParameter);
    const double keplerApoapsis=
        osculatingApoapsis(elements,attractionParameter);
    if(!(keplerPeriapsis>0.0)||!(keplerApoapsis>keplerPeriapsis))
        return std::numeric_limits<double>::quiet_NaN();
    // Locate the maximum of the radial function, then bracket both roots.
    double best=-std::numeric_limits<double>::infinity(),peak=0.0;
    for(int i=0;i<2000;++i) {
        const double r=keplerPeriapsis*0.05
            *std::pow(keplerApoapsis*40.0/(keplerPeriapsis*0.05),i/1999.0);
        const double v=radial(r);
        if(v>best) { best=v; peak=r; }
    }
    if(!(best>0.0)) return std::numeric_limits<double>::quiet_NaN();
    double lo=keplerPeriapsis*1.0e-4,hi=peak;
    for(int i=0;i<120;++i) { const double m=0.5*(lo+hi);
        if(radial(m)>0.0) hi=m; else lo=m; }
    const double rMin=0.5*(lo+hi);
    lo=peak; hi=keplerApoapsis*40.0;
    for(int i=0;i<120;++i) { const double m=0.5*(lo+hi);
        if(radial(m)>0.0) lo=m; else hi=m; }
    const double rMax=0.5*(lo+hi);
    if(!(rMax>rMin)) return std::numeric_limits<double>::quiet_NaN();
    // r = A + B cos(psi) removes the inverse-square-root endpoint
    // singularities: the sin(psi) from dr cancels the one in sqrt.
    const double A=0.5*(rMin+rMax),B=0.5*(rMax-rMin);
    constexpr int steps=4000;
    double integral=0.0;
    for(int i=0;i<steps;++i) {
        const double psi=pi*(i+0.5)/steps;
        const double r=A+B*std::cos(psi);
        const double v=radial(r);
        if(!(v>0.0)) continue;
        integral+=(L/(r*r))*B*std::sin(psi)/std::sqrt(v)*(pi/steps);
    }
    return integral/pi;
}

// Radial period and eccentricity of the FULL potential, for the same reason:
// the period sizes the measurement window and the skip, the eccentricity
// drives the harmonic suppression, and both are currently Keplerian while the
// stopping rule is not.  Returns false when the frozen (E,L) admits no radial
// band -- which for a near-circular orbit means the perturbation moved the
// effective-potential minimum past E, not that no orbit exists.
inline bool fullPotentialOrbit(const OsculatingElements& elements,
                        double attractionParameter,
                        const Vec3& firstDipole,const Vec3& secondDipole,
                        const Vec3& orbitNormal,double reducedMass,
                        double& radialPeriod,double& eccentricity) {
    const double L=elements.specificAngularMomentum;
    if(!(L!=0.0)||!(reducedMass>0.0)) return false;
    const auto radial=[&](double r) {
        if(!(r>0.0)) return -std::numeric_limits<double>::infinity();
        const double dipole=azimuthAveragedDipoleEnergy(
            r,firstDipole,secondDipole,orbitNormal)/reducedMass;
        return 2.0*(elements.specificEnergy+attractionParameter/r-dipole)
            -L*L/(r*r);
    };
    const double kp=osculatingPeriapsis(elements,attractionParameter);
    const double ka=osculatingApoapsis(elements,attractionParameter);
    if(!(kp>0.0)||!(ka>kp)) return false;
    double best=-std::numeric_limits<double>::infinity(),peak=0.0;
    for(int i=0;i<2000;++i) {
        const double r=kp*0.05*std::pow(ka*40.0/(kp*0.05),i/1999.0);
        const double v=radial(r);
        if(v>best) { best=v; peak=r; }
    }
    if(!(best>0.0)) return false;
    double lo=kp*1.0e-4,hi=peak;
    for(int i=0;i<120;++i) { const double m=0.5*(lo+hi);
        if(radial(m)>0.0) hi=m; else lo=m; }
    const double rMin=0.5*(lo+hi);
    lo=peak; hi=ka*40.0;
    for(int i=0;i<120;++i) { const double m=0.5*(lo+hi);
        if(radial(m)>0.0) lo=m; else hi=m; }
    const double rMax=0.5*(lo+hi);
    if(!(rMax>rMin)) return false;
    const double A=0.5*(rMin+rMax),B=0.5*(rMax-rMin);
    constexpr int steps=4000;
    double period=0.0;
    for(int i=0;i<steps;++i) {
        const double psi=pi*(i+0.5)/steps;
        const double r=A+B*std::cos(psi);
        const double v=radial(r);
        if(!(v>0.0)) continue;
        period+=2.0*B*std::sin(psi)/std::sqrt(v)*(pi/steps);
    }
    radialPeriod=period;
    eccentricity=(rMax-rMin)/(rMax+rMin);
    return true;
}

// Fresh State at periapsis for the given osculating elements, carrying the
// supplied dipole vectors and ZPF phase over unchanged.  Both the plane and
// apsidal line are the same ones used by the eccentric secular BMT average;
// resetting them to global x-y would change the dipole geometry whenever the
// coupled spin-orbit solve or a photon tilted L.
inline State osculatingPeriapsisState(const OsculatingElements& elements,
                               double attractionParameter,
                               const Vec3& firstDipole,
                               const Vec3& secondDipole,
                               const Vec3& orbitalAngularMomentumDirection,
                               const Vec3& periapsisDirection,
                               double zeroPointPhase) {
    // regularizedPeriapsis(), not the naive formula: below separationFloor()
    // the naive value systematically overshoots how close the pair can
    // actually get (it assumes the force keeps growing as 1/r^2 rather than
    // being pinned), so teleporting a measurement orbit there starts it from
    // a position/speed pair that is not a real turning point of the clamped
    // force law -- exactly the mismatch that made the one-orbit measurement
    // fail outright once periapsis approached the barrier.  Tangential speed
    // is still L/r at any turning point regardless of the force law (that is
    // the definition of specific angular momentum at zero radial velocity),
    // so only the r fed into it needs correcting.
    const double periapsis=regularizedPeriapsis(
        elements,attractionParameter,separationFloor());
    const double tangentialSpeed=periapsis>0.0
        ?elements.specificAngularMomentum/periapsis:0.0;
    const Vec3 orbitalAngularMomentum=orbitalAngularMomentumDirection
        *elements.specificAngularMomentum;
    const Vec3 radialDirection=orbitPlaneDirection(
        orbitalAngularMomentum,periapsisDirection);
    const double orbitalNorm=orbitalAngularMomentumDirection.norm();
    const Vec3 normal=orbitalNorm>0.0
        ?orbitalAngularMomentumDirection/orbitalNorm:Vec3{0.0,0.0,1.0};
    const Vec3 tangentialDirection=cross(normal,radialDirection);
    const Vec3 relativePosition=radialDirection*periapsis;
    const Vec3 relativeVelocity=tangentialDirection*tangentialSpeed;
    State s;
    s.firstPosition=relativePosition*(secondMass/(firstMass+secondMass));
    s.secondPosition=relativePosition*(-firstMass/(firstMass+secondMass));
    s.firstVelocity=relativeVelocity*(secondMass/(firstMass+secondMass));
    s.secondVelocity=relativeVelocity*(-firstMass/(firstMass+secondMass));
    s.firstDipole=firstDipole;
    s.secondDipole=secondDipole;
    s.zeroPointPhase=zeroPointPhase;
    // Audit 795 (DEFAULT; CREM_KEPLER_START=1 restores the pre-795 state bit for bit).  The Kepler state above has the
    // non-relativistic speed L/(mu r_p) while the motion and its energy are relativistic ((gamma - 1) m c^2), so it sat
    // 3/8 m v_p^4/c^2 above its torus (hydrogen n = 3, L = 1: 0.51 % of the binding energy, ~400 x the Sommerfeld shift;
    // audit 794).  Move it onto the relativistic torus with the same actions: relativistic L = r p (|p1| = |p2| = p, zero
    // momentum) equal to mu h, and ORBITAL energy (conserved energy without the dipole-dipole and constraint terms, so the
    // spin energy does not move the orbit) equal to the Sommerfeld energy of (n, L), n = alpha c / sqrt(-2 eps), L in hbar.
    // The periapsis radius comes from bisection on the inner branch; a circular torus has no root and keeps r_p with
    // p = L/r.  Unbound, L <= alpha hbar or non-finite: the Kepler state is returned unchanged.
    // Audit 796 (DEFAULT; CREM_ONEBODY_START=1 restores the 795 state bit for bit).  The engine is a two-body Darwin system:
    // its conserved energy carries E_D = q1 q2/(2 c^2 r)[v1.v2 + (v1.n)(v2.n)], so the canonical (adiabatic, quantized)
    // angular momentum is L_mech (1 + nu k/(mu c^2 r)), nu = m1 m2/M^2, and the torus energy to order alpha^4 is
    // E_S(n, L) - nu mu c^2 alpha^4/(8 n^4) (orbit averages of -(1 - 3 nu) p^4/(8 mu^3 c^2) and the Darwin term).  The 795
    // one-body target missed the circular tori by -7/4 nu alpha^2/n^2 of the binding; here the target is E_T and the state
    // is built with the canonical L equal to the nominal one.
    if(std::getenv("CREM_KEPLER_START")==nullptr&&periapsis>0.0&&elements.specificEnergy<0.0) {
        const double cc=c*c, M=firstMass+secondMass;
        const double Lnom=elements.specificAngularMomentum*pairReducedMass;
        const double alpha=pairCoulombStrength/(hbar*c), Lh=Lnom/hbar;
        const double nEff=alpha*c/std::sqrt(-2.0*elements.specificEnergy);
        if(Lh>alpha&&std::isfinite(nEff)&&nEff>0.0) {
            const double den=nEff-Lh+std::sqrt(Lh*Lh-alpha*alpha);
            const bool twoBody=std::getenv("CREM_ONEBODY_START")==nullptr;
            const double nu=firstMass*secondMass/(M*M);
            const double ES=pairReducedMass*cc*(1.0/std::sqrt(1.0+alpha*alpha/(den*den))-1.0)
                -(twoBody?nu*pairReducedMass*cc*std::pow(alpha/nEff,4)/8.0:0.0);
            const auto build=[&](double r) {
                State x=s;
                const double p=(twoBody?Lnom/(1.0+nu*pairCoulombStrength/(pairReducedMass*cc*r)):Lnom)/r;
                x.firstPosition=radialDirection*(r*secondMass/M); x.secondPosition=radialDirection*(-r*firstMass/M);
                x.firstVelocity=tangentialDirection*(p/std::sqrt(firstMass*firstMass+p*p/cc));
                x.secondVelocity=tangentialDirection*(-p/std::sqrt(secondMass*secondMass+p*p/cc));
                return x; };
            const auto orbital=[&](const State& x) {
                return conservedParticleEnergy(x)-pairDipoleInteractionEnergy(x.firstPosition-x.secondPosition,
                    x.firstDipole,x.secondDipole)-x.dipoleConstraintEnergy; };
            double lo=0.5*periapsis, hi=std::min(Lnom*Lnom/(pairReducedMass*pairCoulombStrength),2.0*periapsis);
            double r1=periapsis;
            if(hi>lo&&orbital(build(hi))<ES&&orbital(build(lo))>ES) {
                for(int i=0;i<200;++i) { const double m=0.5*(lo+hi);
                    if(orbital(build(m))>ES) lo=m; else hi=m; }
                r1=0.5*(lo+hi);
            }
            const State x=build(r1);
            if(std::isfinite(orbital(x))) s=x;
        }
    }
    return s;
}

// Orbit-averaged secular integration.  Resolving each of the ~1e5-1e6
// individual orbits a classical inspiral needs (the direct approach this
// replaces) took upward of an hour per trajectory.  Instead, one
// representative orbit is fully resolved with the complete CREM engine --
// retardation, Darwin, dipole coupling, and radiation reaction under
// whichever --radiation-reaction model is active -- starting and ending near
// periapsis.  Its ACTUALLY MEASURED energy and angular-momentum loss (read
// directly from the engine's own exact radiatedEnergy / radiatedAngularMomentum
// flux bookkeeping, not a formula) gives the current dissipation rate.  A
// bounded number of further orbits, capped so the implied energy change per
// jump stays small, are then skipped analytically at that rate before the
// next orbit is resolved and the rate re-measured.  This is the standard
// osculating-element / orbit-averaging technique for multi-timescale
// radiative inspirals (the same approximation EMRI gravitational-wave models
// use), and it stays exactly as sensitive to --radiation-reaction as brute
// force would be: with the reaction force disabled, the very first measured
// orbit shows zero energy loss and the estimate correctly reports no
// collapse instead of iterating uselessly.
// BORN AT FORMATION (audit 619, the author's proposal; default,
// CREM_FORMATION_BASINS=1 restores rule Q's basins at formation).  A basin
// depends on which configurations make up the ensemble, not on its density
// matrix (496); at formation the label (J of the Ps triplet P, j and F of
// hydrogen / muonium) is drawn with the Born probability of the coherent state
// of the classical configuration, and the configuration is turned into the
// centre of the drawn label's basin, so that the on-the-fly rounding (462, 515,
// 520) keeps returning it.  Isotropic weights are those of the basins exactly
// (born619.txt); a single configuration differs (mean 0.27-0.42).
inline bool formationBasins() {
    static const bool on=std::getenv("CREM_FORMATION_BASINS")!=nullptr;
    return on;
}
inline double formationCg(double j1,double m1,double j2,double m2,double J,double M) {
    if(std::abs(m1+m2-M)>1e-9||J<std::abs(j1-j2)-1e-9||J>j1+j2+1e-9||std::abs(M)>J+1e-9) return 0.0;
    const auto f=[](double x){ return std::tgamma(std::round(x)+1.0); };
    const double pre=std::sqrt((2*J+1)*f(J+j1-j2)*f(J-j1+j2)*f(j1+j2-J)/f(j1+j2+J+1))
        *std::sqrt(f(J+M)*f(J-M)*f(j1-m1)*f(j1+m1)*f(j2-m2)*f(j2+m2));
    double sum=0.0;
    for(int k=0;k<200;++k) {
        const double a[6]={double(k),j1+j2-J-k,j1-m1-k,j2+m2-k,J-j2+m1+k,J-j1-m2+k};
        bool ok=true; for(double x: a) if(x<-1e-9) ok=false;
        if(!ok) { if(a[1]<-1e-9||a[2]<-1e-9||a[3]<-1e-9) break; continue; }
        double den=1.0; for(double x: a) den*=f(x);
        sum+=(k%2?-1.0:1.0)/den;
    }
    return pre*sum;
}
// Born probabilities of |j1, axis> (x) |j2, theta from the axis> on |J>, J = |j1 - j2| .. j1 + j2.
inline std::vector<double> formationBornWeights(double j1,double j2,double theta) {
    std::vector<double> p;
    const double c=std::cos(0.5*theta), sn=std::sin(0.5*theta);
    for(double J=std::abs(j1-j2);J<=j1+j2+1e-9;J+=1.0) {
        double w=0.0;
        for(double m2=-j2;m2<=j2+1e-9;m2+=1.0) {
            const double binom=std::tgamma(2*j2+1)/(std::tgamma(j2-m2+1)*std::tgamma(j2+m2+1));
            const double d2=binom*std::pow(c,2*(j2+m2))*std::pow(sn,2*(j2-m2));
            const double g=formationCg(j1,j1,j2,m2,J,j1+m2); w+=d2*g*g;
        }
        p.push_back(w);
    }
    return p;
}
inline int formationDraw(const std::vector<double>& p,double u) {
    double t=0.0; for(double x: p) t+=x;
    double acc=0.0;
    for(size_t i=0;i<p.size();++i) { acc+=p[i]/t; if(u<acc) return static_cast<int>(i); }
    return static_cast<int>(p.size())-1;
}
// BORN AT THE PHOTON (audit 631, the author's proposal; default,
// CREM_PHOTON_J_BASINS=1 restores rule Q's basin at L').  After an E1 photon of
// the spin-1 triplet between levels with l, l' >= 1 the new J' is drawn with
// the Born probability of the transition, (2J' + 1){l J 1; J' l' 1}^2, and the
// configuration is turned into the centre of the drawn label's basin -- the
// same mechanism as at formation (619).  The basin alone (610) misses the
// branches against Delta l (up to 0.028, 611, 625-626); for spin 1/2 the
// basins are the 6j exactly (610), so hydrogen keeps them.
inline bool photonJBasins() {
    static const bool on=std::getenv("CREM_PHOTON_J_BASINS")!=nullptr;
    return on;
}
// Wigner 6j {a b c; d e f} for integer arguments (Racah formula, log-factorials).
inline double photonSixj(int a,int b,int c,int d,int e,int f) {
    const auto tri=[](int x,int y,int z){ return std::abs(x-y)<=z&&z<=x+y; };
    if(!tri(a,b,c)||!tri(a,e,f)||!tri(d,b,f)||!tri(d,e,c)) return 0.0;
    const auto lf=[](int n){ return std::lgamma(static_cast<double>(n)+1.0); };
    const auto delta=[&](int x,int y,int z){ return 0.5*(lf(x+y-z)+lf(x-y+z)+lf(-x+y+z)-lf(x+y+z+1)); };
    const double pre=delta(a,b,c)+delta(a,e,f)+delta(d,b,f)+delta(d,e,c);
    const int lo=std::max({a+b+c,a+e+f,d+b+f,d+e+c}), hi=std::min({a+b+d+e,b+c+e+f,c+a+f+d});
    double sum=0.0;
    for(int t=lo;t<=hi;++t)
        sum+=(t%2?-1.0:1.0)*std::exp(pre+lf(t+1)-lf(t-a-b-c)-lf(t-a-e-f)-lf(t-d-b-f)
            -lf(t-d-e-c)-lf(a+b+d+e-t)-lf(b+c+e+f-t)-lf(c+a+f+d-t));
    return sum;
}
// Unnormalized shares of J' = |l' - 1| .. l' + 1 (index J' - |l' - 1|) for l, J -> l'.
inline std::vector<double> photonJWeights(int l,int J,int lp) {
    std::vector<double> w;
    for(int Jp=std::abs(lp-1);Jp<=lp+1;++Jp) {
        const double x=photonSixj(l,J,1,Jp,lp,1);
        w.push_back((2.0*Jp+1.0)*x*x);
    }
    return w;
}
// BORN F' AT A p -> s PHOTON OF A HYDROGEN-LIKE PAIR (audit 740; default,
// CREM_NO_PHOTON_F_DRAW=1 or CREM_CLASSICAL_S_TRIPLET=1 removes it).  After an
// E1 photon from l = 1 to an s state (spins quantized, no field) the 1s label
// F' is drawn with the Born probability of the transition,
// (2F' + 1)(2j + 1){1/2 F' 1/2; F j 1}^2, (j, F) of the p state from rule Q as
// in pStateHyperfineEnergy; the light particle's spin is turned to the centre
// of the drawn basin, |s^_l + s^_h| = F' + 1/2 (cos = -7/8 / +1/8), so the
// rounding of spinCouplingEnergy keeps returning F' (the contact conserves
// s_l . s_h in an s state).  The same mechanism as J' of the Ps triplet (631);
// a threshold on the classical angle cannot give these weights (739).
inline bool photonFDraw() {
    static const bool on=std::getenv("CREM_NO_PHOTON_F_DRAW")==nullptr
        &&std::getenv("CREM_CLASSICAL_S_TRIPLET")==nullptr;
    return on;
}
// Weights of F' = 0, 1 for a p state (2j, F); spin 1/2 nucleus, j' = 1/2.
inline std::array<double,2> photonFWeights(int twoJ,int F) {
    if(twoJ==1) return F==0?std::array<double,2>{0.0,1.0}:std::array<double,2>{1.0/3.0,2.0/3.0};
    return F==1?std::array<double,2>{2.0/3.0,1.0/3.0}:std::array<double,2>{0.0,1.0};
}
// Rule-Q label J of the triplet from |(l + 1/2) L^ + (3/2) S^| = (J + 1/2).
inline int tripletJLabel(int l,const Vec3& Lh,const Vec3& Sh) {
    const Vec3 Jv=Lh*(l+0.5)+Sh*1.5;
    return std::clamp(static_cast<int>(std::lround(Jv.norm()-0.5)),std::abs(l-1),l+1);
}
// Turn vv about k^ = a^ x v^ by the angle that brings angle(a^, v^) to target.
inline Vec3 formationTurn(const Vec3& v,const Vec3& a,double target,const Vec3& vv) {
    const Vec3 vh=v*(1.0/v.norm());
    Vec3 k=cross(a,vh); double sk=k.norm();
    if(!(sk>1e-12)) { k=cross(a,orbitPlaneDirection(a,{})); sk=k.norm(); }
    k=k*(1.0/sk);
    const double now=std::acos(std::clamp(dot(a,vh),-1.0,1.0)), ang=target-now;
    const double cs=std::cos(ang), sn=std::sin(ang);
    return vv*cs+cross(k,vv)*sn+k*(dot(k,vv)*(1.0-cs));
}
inline CremCollapseEstimate estimateCremCollapse(std::uint64_t seed,
                                           int selectedPhenomenon,
                                           double wallClockBudgetSeconds,
                                           ChargeRadiationReactionModel
                                               activeReactionModel) {
    CremCollapseEstimate result;
    // Singlet spin transport for p-Ps with quantized spins (audit 355).
    gSingletSpinTransport=selectedPhenomenon==1&&gSpinQuantization
        &&std::getenv("CREM_NO_SINGLET_TRANSPORT")==nullptr;
    // Audit 426: with prepared spins the antiparallel pair is the singlet.
    gSingletChannelEligible=gSpinQuantization;
    const double reducedMass=firstMass*secondMass
        /(firstMass+secondMass);
    const double attractionParameter=pairCoulombStrength/reducedMass;

    // Sample the same random bound initial condition simulate() would use.
    // The near-zero observation window means nothing actually integrates;
    // frames.front() is the pristine sampled state (pushed before the loop).
    SimulationOptions seedOptions;
    seedOptions.frameCount=2;
    seedOptions.observationTime=1.0e-24;
    const SimulationResult seedRun=simulate(seed,selectedPhenomenon,seedOptions);
    if(seedRun.frames.empty()||!(seedRun.initial.relativeEnergy<0.0))
        return result;

    // Seeded through the same floors, so a trajectory sampled below either
    // one starts ON the ground state rather than inside it.  Without this the
    // sampling band, which is centred on a_Ps, drops roughly half the
    // population below the floor at t=0 and they terminate immediately: the
    // measured Kaplan-Meier median came out 0 ps for exactly that reason.
    OsculatingElements elements{
        clampAboveGroundState(
            seedRun.initial.relativeEnergy/reducedMass),
        clampAboveGroundStateAngularMomentum(
            seedRun.initial.orbitalAngularMomentum/reducedMass)};
    Vec3 firstDipole=seedRun.frames.front().firstDipole;
    Vec3 secondDipole=seedRun.frames.front().secondDipole;
    // BORN CHANNEL FOR UNCORRELATED SPINS (audit 421; import, named:
    // CREM_NO_BORN_SPIN_CHANNEL=1 removes it).  Two classical spin vectors
    // cannot tell a singlet from an uncorrelated antiparallel pair, |ud> =
    // (|S> + |T0>)/sqrt 2, and the contact rate gives each pair ONE rate,
    // w Gamma_p, where QM gives a two-component decay with P(singlet) =
    // (1 - s1.s2)/4 = w/2 -- so with free spins the model lost the long-lived
    // ortho fraction (audit 420: random spins ~0.9 ns instead of 107 ns with
    // 75 % long-lived, the measured 1 : 3).  With import 7 the channel is
    // prepared and nothing here runs.  With free spins the channel is chosen
    // once, at formation, by the Born probability: a singlet is then the
    // antiparallel pair (w = 1, singlet transport), a triplet the parallel
    // pair along the bisector of the two spins (w = 0).  One uniform from its
    // own stream, so no other draw moves.
    // CREM_EMISSION_LEDGER (audit 475): the prepared moments, before any
    // channel draw, so a run's spin state can be followed from the start.
    if(std::getenv("CREM_EMISSION_LEDGER"))
        std::fprintf(stderr,"CREM_LEDGER_START m1 %.12e %.12e %.12e m2 %.12e %.12e %.12e\n",
            firstDipole.x,firstDipole.y,firstDipole.z,
            secondDipole.x,secondDipole.y,secondDipole.z);
    static const bool bornSpinChannel=
        std::getenv("CREM_NO_BORN_SPIN_CHANNEL")==nullptr;
    // Audit 648: the formation labels below are drawn at the L the wave lock
    // carries the start to (its rung, l <= n - 1), not at the start's own L
    // (formationLockedAngular; CREM_FORMATION_PRE_LOCK=1 restores 647).
    const double formationOrbital=elements.specificEnergy<0.0
        ?hbar*formationLockedAngular(reducedMass*elements.specificAngularMomentum/hbar,
            std::sqrt(pairBindingEnergy(activePair)/(-elements.specificEnergy*reducedMass)))
        :reducedMass*elements.specificAngularMomentum;
    // Audit 649: the field branches (619a, 547, 559) also see the orbit of that
    // rung -- a, e from n_rung and L_rung -- not the start's own orbit.
    double formationSpecificEnergy=elements.specificEnergy;
    if(elements.specificEnergy<0.0) {
        const double levelStart=std::sqrt(pairBindingEnergy(activePair)
            /(-elements.specificEnergy*reducedMass));
        const double levelRung=formationLockedLevel(levelStart);
        if(levelRung>0.0) formationSpecificEnergy=elements.specificEnergy
            *(levelStart/levelRung)*(levelStart/levelRung);
    }
    const double formationSemi=formationSpecificEnergy<0.0
        ?-attractionParameter/(2.0*formationSpecificEnergy):0.0;
    const double formationEcc=std::min(0.999999,std::sqrt(std::max(0.0,1.0
        +2.0*formationSpecificEnergy*(formationOrbital/reducedMass)
            *(formationOrbital/reducedMass)/(attractionParameter*attractionParameter))));
    bool bornTripletInField=false;
    bool bornTriplet1SInField=false;   // audit 619
    gPsFieldEigen=PsFieldEigenState{};
    gPairFormationEigen=PairFormationEigenState{};   // audit 683
    if(bornSpinChannel&&!gSpinQuantization
       &&firstDipole.norm()>0.0&&secondDipole.norm()>0.0) {
        const double firstSign=firstCharge<0.0?-1.0:1.0;
        const double secondSign=secondCharge<0.0?-1.0:1.0;
        const Vec3 s1=firstDipole*(firstSign/firstDipole.norm());
        const Vec3 s2=secondDipole*(secondSign/secondDipole.norm());
        const double singletProbability=0.25*(1.0-dot(s1,s2));
        std::uint64_t bornStream=splitMix64(seed^0xb0124c4a77e1ULL);
        const double u=drawUniformUnit(bornStream);
        const double firstMoment=firstDipole.norm(), secondMoment=secondDipole.norm();
        if(u<singletProbability) {
            secondDipole=s1*(-secondSign*secondMoment);
            gSingletSpinTransport=std::getenv("CREM_NO_SINGLET_TRANSPORT")==nullptr;
        } else {
            Vec3 axis=s1+s2;
            axis=axis.norm()>1.0e-12?axis*(1.0/axis.norm()):s1;
            firstDipole=axis*(firstSign*firstMoment);
            secondDipole=axis*(secondSign*secondMoment);
            gSingletSpinTransport=false;
        }
        // Audit 426: after the Born draw antiparallel means singlet.
        gSingletChannelEligible=true;
        // Audit 541 (CREM_NO_PS_FIELD_RULES=1 disables): a triplet formed in an
        // external field takes its projection on B from rule Q's basin,
        // m = round(3/2 cos(S^, B^)) -- m = 0 with the axis turned into the plane
        // _|_ B (the T0 start), m = +-1 along +-B; isotropic spins give 1/3 each.
        // At |L| >= hbar the conserved axis is J, not S (audit 544, below).
        static const bool fieldRules=std::getenv("CREM_NO_PS_FIELD_RULES")==nullptr;
        bornTripletInField=fieldRules&&!(u<singletProbability)
            &&gExternalMagneticField.norm()>0.0&&particleAntiparticlePair();
        if(bornTripletInField&&formationOrbital<hbar*(1.0-1.0e-9)&&!formationBasins()) {
            bornTriplet1SInField=true;   // audit 619: Born on the 1S field eigenstates below
        } else if(bornTripletInField&&formationOrbital<hbar*(1.0-1.0e-9)) {
            const Vec3 bHat=gExternalMagneticField*(1.0/gExternalMagneticField.norm());
            const Vec3 axisNow=firstDipole*(firstSign/firstMoment);
            const double cosine=std::clamp(dot(axisNow,bHat),-1.0,1.0);
            const int m=static_cast<int>(std::lround(1.5*cosine));
            Vec3 axis;
            if(m==0) {
                axis=axisNow-bHat*cosine;
                axis=axis.norm()>1.0e-12?axis*(1.0/axis.norm())
                    :orbitPlaneDirection(bHat,{});
            } else axis=bHat*static_cast<double>(m);
            firstDipole=axis*(firstSign*firstMoment);
            secondDipole=axis*(secondSign*secondMoment);
            if(std::getenv("CREM_DEBUG_BORN"))
                std::fprintf(stderr,"BORN field basin m=%d (cos %.4f)\n",m,cosine);
        }
        result.bornSingletProbability=singletProbability;
        result.bornSingletChosen=u<singletProbability;
        if(std::getenv("CREM_DEBUG_BORN"))
            std::fprintf(stderr,"BORN P_S=%.6f u=%.6f -> %s\n",singletProbability,u,
                         u<singletProbability?"singlet":"triplet");
    }
    // Carried the same way firstDipole/secondDipole are: the checkpoint's
    // own accumulated ZPF phase, advanced by advanceSpinOrbitHalf below
    // instead of being resampled at 0 on every node the way it used to be
    // (see orbitAveragedBmtAngularVelocities's own comment on why the node
    // sampler needs the real value).  Frame (what seedRun exposes) carries
    // no phase to seed this from, so it starts at 0 -- matching every fresh
    // State's own default and the seed run's own necessarily short elapsed
    // time -- and accumulates correctly for the checkpoints after it.
    // Inert whenever --zpf is off: amplitudeCoefficient is then 0 and
    // sample()/gradientForce() both return early regardless of phase.
    double zeroPointPhase=0.0;
    // Orbital plane orientation.  OsculatingElements carries only magnitudes,
    // while the eccentric BMT average, the reconstructed measurement orbit
    // and individual photon kicks all need a common physical plane.
    //
    // FIXED: used to be seedRun.frames.front().noetherAngularMomentum,
    // normalized, on the claim (in this very comment) that "the dipole/spin
    // contribution to it is already documented elsewhere as ~1e-5 of the
    // orbital term".  That claim was never actually checked here and was
    // wrong: it confused two different ~1e-5-ish numbers (the DIPOLE-DIPOLE
    // INTERACTION ENERGY's ratio to the Coulomb energy, which genuinely is
    // that small -- see stochasticElectricDipole's own comment -- against
    // the SPIN CONTRIBUTION TO ANGULAR MOMENTUM, which is not).  The spin
    // angular momentum per particle is mu/gyromagneticRatio ~ hbar/2 -- the
    // SAME order as the orbital L this state starts at (L=hbar, the Bohr/SED
    // value -- see physical_constants.hpp), not five orders smaller.  Found
    // investigating why para and ortho positronium (same seed, same orbital
    // sampling, differing only in dipole alignment) gave measurably
    // different photon emission directions from the very first photon:
    // instrumented angularMomentumDirection directly and found it was a
    // COMPLETELY different vector between the two channels (not a small
    // tilt), present before any photon had fired, because
    // noetherAngularMomentum includes the mu_e/gamma_e+mu_p/gamma_p spin
    // term, and para/ortho sample genuinely different (not just
    // sign-flipped) dipole vectors under the rejection condition that
    // defines them.  Every stochastic-model trajectory, not only the
    // para/ortho comparison, was sampling photon direction relative to a
    // spin-contaminated axis instead of the true orbital plane normal.
    //
    // Fixed by computing the orbital angular momentum direction directly,
    // the way the comment this replaces said it was avoiding: cross(r0,r1)
    // from the two frames seedOptions above already requests (frameCount=2,
    // observationTime=1e-24s, i.e. two position samples a near-instant
    // apart on the true trajectory).  For r1=r0+v*dt at small dt,
    // cross(r0,r1)=cross(r0,r0)+dt*cross(r0,v)=dt*cross(r0,v) exactly to
    // leading order -- proportional to the true orbital angular momentum
    // direction, with no spin contamination at all, and no dependence on
    // any particular sampling convention (unlike hard-coding the z-axis,
    // which happens to be right for how this file's own bound-state sampler
    // places the initial separation along x with velocity confined to the
    // xy-plane, but would silently break for any other caller). Checked
    // directly (this exact seed): normalizes to (0, 2e-13, 1) -- the z-axis
    // recovered to floating-point noise, not the O(1) difference the spin
    // contamination was producing.
    const Vec3 firstRelativePosition=
        seedRun.frames.front().first-seedRun.frames.front().second;
    const Vec3 secondRelativePosition=
        seedRun.frames.back().first-seedRun.frames.back().second;
    Vec3 angularMomentumDirection=
        cross(firstRelativePosition,secondRelativePosition);
    angularMomentumDirection=angularMomentumDirection.squaredNorm()>0.0
        ?angularMomentumDirection*(1.0/angularMomentumDirection.norm())
        :Vec3{0.0,0.0,1.0};

    // The apsidal line is independent information for e>0.  Recover the
    // Runge-Lenz direction from the two very closely spaced seed frames.  A
    // circular orbit has no unique periapsis, so retain its initial radial
    // direction as a harmless gauge choice.  Project once more onto the
    // recovered plane to remove finite-difference round-off.
    Vec3 periapsisDirection=firstRelativePosition;
    const double seedFrameDt=seedRun.frames.size()>1
        ?seedRun.frames.back().time-seedRun.frames.front().time:0.0;
    if(seedFrameDt>0.0&&firstRelativePosition.norm()>0.0) {
        const Vec3 relativeVelocityEstimate=
            (secondRelativePosition-firstRelativePosition)/seedFrameDt;
        const Vec3 specificAngularMomentumVector=
            cross(firstRelativePosition,relativeVelocityEstimate);
        const Vec3 eccentricityVector=
            cross(relativeVelocityEstimate,specificAngularMomentumVector)
                /attractionParameter
            -firstRelativePosition/firstRelativePosition.norm();
        if(isFinite(eccentricityVector)
           &&eccentricityVector.norm()>1.0e-8)
            periapsisDirection=eccentricityVector;
    }
    periapsisDirection=orbitPlaneDirection(
        angularMomentumDirection,periapsisDirection);
    if(!(periapsisDirection.norm()>0.0)) return result;
    // Audit 619 (a): a triplet formed in the s band in a field -- Born weights of
    // |s^ s^> on the 1S field eigenstates (H = (Delta E/4) sigma1.sigma2 + Zeeman)
    // and the classical image of the drawn state (539, 559), as at the photon of 547.
    if(bornTriplet1SInField&&elements.specificEnergy<0.0) {
        const double orbital=formationOrbital;   // audit 649: the rung's orbit
        const double semi=formationSemi, ecc=formationEcc;
        const double m1=firstDipole.norm(), m2=secondDipole.norm();
        const double sgn1=firstCharge<0.0?-1.0:1.0, sgn2=secondCharge<0.0?-1.0:1.0;
        const Vec3 bHat=gExternalMagneticField*(1.0/gExternalMagneticField.norm());
        const double triplet=spinCouplingEnergy(semi,ecc,angularMomentumDirection,
            periapsisDirection,bHat*(sgn1*m1),bHat*(sgn2*m2),orbital);
        const double singletE=spinCouplingEnergy(semi,ecc,angularMomentumDirection,
            periapsisDirection,bHat*(sgn1*m1),bHat*(-sgn2*m2),orbital);
        const double Bm=gExternalMagneticField.norm();
        PsFieldEigenState saved=gPsFieldEigen, st;
        psFieldFrame(gExternalMagneticField,st.e1,st.e2,st.b);
        st.a1=-sgn1*m1*Bm; st.a2=-sgn2*m2*Bm;
        const Vec3 sh=firstDipole*(sgn1/m1);
        const Vec3 inF{dot(sh,st.e1),dot(sh,st.e2),dot(sh,st.b)};
        std::complex<double> ch[2]; psCoherentHalf(inF,ch);
        std::complex<double> psi4[4];
        for(int a=0;a<2;++a) for(int b=0;b<2;++b) psi4[2*a+b]=ch[a]*ch[b];
        for(int a=0;a<4;++a) for(int c=0;c<4;++c) st.rho[a][c]=std::real(psi4[a]*std::conj(psi4[c]));
        gPsFieldEigen=st;
        std::uint64_t bornStream=splitMix64(seed^0x619b0e1fULL);
        const double u=drawUniformUnit(bornStream), psi=2.0*pi*drawUniformUnit(bornStream);
        const PsFieldEigenImage im=psFieldEigenAtPhoton(triplet-singletE,u,psi);
        gPsFieldEigen=saved;
        firstDipole=im.n1*(sgn1*m1); secondDipole=im.n2*(sgn2*m2);
        if(im.singlet&&!psSingletFieldImage()) {
            secondDipole=im.n1*(-sgn2*m2);
            gSingletSpinTransport=std::getenv("CREM_NO_SINGLET_TRANSPORT")==nullptr;
        }
        if(std::getenv("CREM_DEBUG_BORN"))
            std::fprintf(stderr,"BORN 1S field eigen m=%d P_S=%.6f singlet=%d\n",im.m,im.singletWeight,int(im.singlet));
    }
    // RULE Q BASIN ON THE CONSERVED AXIS AT l >= 1 (audit 544; with the field
    // rules, CREM_NO_PS_FIELD_RULES=1 disables).  At l >= 1 the level energy
    // conserves J = L + S, not S, and the triplet's spin axis turns about J;
    // the basin of 541 on S^ halves the field mixing of 3P_0, 3P_2 (S^ || J) but
    // not of 3P_1 (S^ on a cone about J), audit 543.  The triplet's J^ takes its
    // projection on B from rule Q's basin, m = round(3/2 cos(J^, B^)) -- m = 0
    // with J^ turned into the plane _|_ B, m = +-1 along +-B -- by turning the
    // whole configuration (orbit normal, periapsis, spins) along the shortest
    // arc; at l = 0 J is S and this is 541's basin above.
    // Import 23 (audit 547): at l = 1 in a field the Born projection on the 2P
    // field eigenstates replaces this basin (ps_field_eigen.hpp).
    {
        const double orbital=formationOrbital;
        const int lNow=static_cast<int>(std::lround(orbital/hbar-0.5));
        static const bool fieldRules=std::getenv("CREM_NO_PS_FIELD_RULES")==nullptr;
        if(psFieldEigenEnabled()&&fieldRules&&gSingletChannelEligible
           &&particleAntiparticlePair()&&gExternalMagneticField.norm()>0.0
           &&lNow==1&&elements.specificEnergy<0.0
           &&firstDipole.norm()>0.0&&secondDipole.norm()>0.0) {
            const double semi=formationSemi;   // audit 649
            double E[3];
            positroniumTripletLevels(semi,1,firstDipole.norm(),secondDipole.norm(),E);
            const double Bm=gExternalMagneticField.norm();
            const double sgn1=firstCharge<0.0?-1.0:1.0, sgn2=secondCharge<0.0?-1.0:1.0;
            const Vec3 spinHat=firstDipole*(sgn1/firstDipole.norm());
            std::uint64_t eigenStream=splitMix64(seed^0x547e19e0f1e1dULL);
            const double u=drawUniformUnit(eigenStream);
            psFieldEigenAtFormation(E,-sgn1*firstDipole.norm()*Bm,
                -sgn2*secondDipole.norm()*Bm,gExternalMagneticField,
                angularMomentumDirection,spinHat,
                spinsAntiparallel(firstDipole,secondDipole),u,eigenStream);
            bornTripletInField=false;   // no 544 basin
            if(std::getenv("CREM_DEBUG_BORN"))
                std::fprintf(stderr,"BORN field eigen (2P) k=%d p=%.4f s_k=%.6f\n",
                    gPsFieldEigen.k,gPsFieldEigen.probability,
                    gPsFieldEigen.singletWeight);
            // ENERGY AT FORMATION (audit 653; opt-in CREM_FORMATION_ENERGY=spins|orbit).
            // The label k carries E_2P(k); the classical spins kept their own
            // energy C (652).  spins: each spin turned along its great circle
            // towards the image of k (sgn <sigma_iz>_k B^; Tr_L |k><k| has no
            // transverse spin), common parameter t, first root of C(t) = E_2P(k);
            // no root -> unchanged.  orbit: the orbit takes -(C - E_2P(k)).
            {
                static const char* mode=std::getenv("CREM_FORMATION_ENERGY");
                if(mode&&(std::strcmp(mode,"spins")==0||std::strcmp(mode,"orbit")==0)) {
                    const Vec3 bHat=gExternalMagneticField*(1.0/Bm);
                    const double m1=firstDipole.norm(), m2=secondDipole.norm();
                    const double target=levelEnergyBeyondBohr(semi,formationEcc,
                        angularMomentumDirection,periapsisDirection,
                        bHat*(sgn1*m1),bHat*(-sgn2*m2),formationOrbital)+gPsFieldEigen.energy;
                    const auto C=[&](const Vec3& d1,const Vec3& d2) {
                        return levelEnergyBeyondBohr(semi,formationEcc,angularMomentumDirection,
                            periapsisDirection,d1,d2,formationOrbital)
                            -dot(d1+d2,gExternalMagneticField);
                    };
                    const double q0=C(firstDipole,secondDipole)-target;
                    if(std::strcmp(mode,"orbit")==0) {
                        elements.specificEnergy-=q0/reducedMass;
                        if(std::getenv("CREM_DEBUG_BORN"))
                            std::fprintf(stderr,"BORN formation energy orbit shift %.12e\n",-q0);
                    } else {
                        const auto& r=gPsFieldEigen.rho;
                        const double z1=r[0][0]+r[1][1]-r[2][2]-r[3][3];
                        const double z2=r[0][0]-r[1][1]+r[2][2]-r[3][3];
                        const Vec3 s1=firstDipole*(sgn1/m1), s2=secondDipole*(sgn2/m2);
                        const auto arc=[&](const Vec3& a,double z,double tt) {
                            if(std::abs(z)<1.0e-9) return a;
                            const Vec3 b=bHat*(z>0.0?1.0:-1.0);
                            const double om=std::acos(std::clamp(dot(a,b),-1.0,1.0));
                            if(om<1.0e-12) return b;
                            Vec3 v=(a*std::sin((1.0-tt)*om)+b*std::sin(tt*om))*(1.0/std::sin(om));
                            if(!(v.norm()>0.0)||!std::isfinite(v.norm())) {
                                Vec3 perp=cross(a,bHat); if(!(perp.norm()>1.0e-12)) perp=orbitPlaneDirection(a,{});
                                perp=perp*(1.0/perp.norm());
                                v=a*std::cos(tt*om)+cross(perp,a)*std::sin(tt*om);
                            }
                            return v*(1.0/v.norm());
                        };
                        const auto f=[&](double tt) {
                            return C(arc(s1,z1,tt)*(sgn1*m1),arc(s2,z2,tt)*(sgn2*m2))-target;
                        };
                        const double tol=1.0e-35;   // J, 6e-11 ueV
                        double lo=0.0, flo=q0, root=-1.0;
                        if(std::abs(flo)<=tol) root=0.0;
                        for(int i=1;i<=64&&root<0.0;++i) {
                            const double hi=i/64.0, fhi=f(hi);
                            if(std::abs(fhi)<=tol) { root=hi; break; }
                            if((flo<0.0)!=(fhi<0.0)) {
                                double a=lo, fa=flo, b=hi;
                                for(int it=0;it<200&&b-a>1.0e-12;++it) {
                                    const double mid=0.5*(a+b), fm=f(mid);
                                    if((fa<0.0)==(fm<0.0)) { a=mid; fa=fm; } else b=mid;
                                }
                                root=0.5*(a+b); break;
                            }
                            lo=hi; flo=fhi;
                        }
                        if(root>=0.0) {
                            firstDipole=arc(s1,z1,root)*(sgn1*m1);
                            secondDipole=arc(s2,z2,root)*(sgn2*m2);
                        }
                        if(std::getenv("CREM_DEBUG_BORN"))
                            std::fprintf(stderr,"BORN formation energy spins %s t %.12e Q0 %.12e z1 %.6f z2 %.6f\n",
                                root>=0.0?"hit":"miss",root,q0,z1,z2);
                    }
                }
            }
            // Audit 652 (diagnostic): the classical spins keep their
            // configuration; their energy (Zeeman included) against E_2P(k).
            if(std::getenv("CREM_DEBUG_BORN")) {
                const Vec3 bHat=gExternalMagneticField*(1.0/Bm);
                const double m1=firstDipole.norm(), m2=secondDipole.norm();
                const double zero2P=levelEnergyBeyondBohr(semi,formationEcc,
                    angularMomentumDirection,periapsisDirection,
                    bHat*(sgn1*m1),bHat*(-sgn2*m2),formationOrbital);
                const double U=levelEnergyBeyondBohr(semi,formationEcc,
                    angularMomentumDirection,periapsisDirection,
                    firstDipole,secondDipole,formationOrbital);
                const double Z=-dot(firstDipole+secondDipole,gExternalMagneticField);
                std::fprintf(stderr,"BORN Q form U %.12e Z %.12e E2P %.12e Q %.12e\n",
                    U,Z,zero2P+gPsFieldEigen.energy,U+Z-(zero2P+gPsFieldEigen.energy));
            }
            // STATE ENERGY (audit 654): R = E_2P(k) - C at formation.
            {
                const Vec3 bHat=gExternalMagneticField*(1.0/Bm);
                const double m1=firstDipole.norm(), m2=secondDipole.norm();
                const double E2P=levelEnergyBeyondBohr(semi,formationEcc,
                    angularMomentumDirection,periapsisDirection,
                    bHat*(sgn1*m1),bHat*(-sgn2*m2),formationOrbital)+gPsFieldEigen.energy;
                const double U=levelEnergyBeyondBohr(semi,formationEcc,
                    angularMomentumDirection,periapsisDirection,
                    firstDipole,secondDipole,formationOrbital);
                const double Z=-dot(firstDipole+secondDipole,gExternalMagneticField);
                // Audit 655: the label's level energy U_k = E_2P(k) - <Z>_k.
                const auto& r=gPsFieldEigen.rho;
                const double Zk=gPsFieldEigen.a1*(r[0][0]+r[1][1]-r[2][2]-r[3][3])
                    +gPsFieldEigen.a2*(r[0][0]-r[1][1]+r[2][2]-r[3][3]);
                gPsFieldEigen.levelEnergy=E2P-Zk;
                gPsFieldEigen.levelEnergySet=true;
                gPsFieldEigen.stateEnergy=E2P-((psEigenLevelEnergy()?E2P-Zk:U)+Z);
                gPsFieldEigen.zeemanRef=Z;
                gPsFieldEigen.stateEnergySet=true;
                if(std::getenv("CREM_EMISSION_LEDGER")) {
                    const double Es=elements.specificEnergy;
                    const double Ls=elements.specificAngularMomentum;
                    const double ecc=std::min(0.999999,std::sqrt(std::max(0.0,1.0
                        +2.0*Es*Ls*Ls/(attractionParameter*attractionParameter))));
                    const double Uact=Es<0.0?levelEnergyBeyondBohr(attractionParameter/(2.0*std::abs(Es)),
                        ecc,angularMomentumDirection,periapsisDirection,
                        firstDipole,secondDipole,Ls*reducedMass):0.0;
                    std::fprintf(stderr,"CREM_STATE_ENERGY form R %.12e Z %.12e Eorb %.15e U %.12e W %.12e pending %.12e"
                        " Uk %.12e Zk %.12e\n",
                        gPsFieldEigen.stateEnergy,Z,Es*reducedMass,Uact,
                        result.waveLockWorkJoules,result.spinEnergyPendingJoules,
                        E2P-Zk,Zk);
                }
            }
        }
    }
    // Audit 791 (print only): CREM_PAIR_TORQUE_ANYL=1 -- the 699 increments on orbits the 683 label skips
    // (l != 1): frame and spin signs only, flag torqueOnly; no 2P basis, no 695 / 698 / 701 traces.
    // Audit 812 (699 measurement only): CREM_PAIR_TORQUE_PS=1 lets Ps in (any l, equal masses); unset = the conditions above.
    const bool psTorque=pairTorquePs()&&particleAntiparticlePair();
    if(pairTorqueAnyL()&&pairTorqueOrbits()>0&&pairQm1sTraceStride()>0.0
       &&(pairFormationEigen()||pairQm1sPrint())&&pairFieldEigenEnabled()&&(psTorque||!particleAntiparticlePair())
       &&gExternalMagneticField.norm()>0.0&&formationSpecificEnergy<0.0
       &&(psTorque||static_cast<int>(std::lround(formationOrbital/hbar-0.5))!=1)
       &&firstDipole.norm()>0.0&&secondDipole.norm()>0.0
       &&(psTorque||std::abs(firstMass-secondMass)>1.0e-9*firstMass)) {
        PairFormationEigenState& st=gPairFormationEigen;
        psFieldFrame(gExternalMagneticField,st.e1,st.e2,st.b);
        st.s1=(firstCharge<0.0?-1.0:1.0)/firstDipole.norm(); st.s2=(secondCharge<0.0?-1.0:1.0)/secondDipole.norm();
        st.torqueOnly=true; st.torqueDone=false;
    }
    // Audit 683: the 2P field label of a pair that is not particle-antiparticle
    // at formation (opt-in), with the numbers of 661 on the formation rung.
    if((pairFormationEigen()||pairQm1sPrint())&&pairFieldEigenEnabled()&&!particleAntiparticlePair()
       &&gExternalMagneticField.norm()>0.0&&formationSpecificEnergy<0.0
       &&static_cast<int>(std::lround(formationOrbital/hbar-0.5))==1
       &&firstDipole.norm()>0.0&&secondDipole.norm()>0.0
       &&std::abs(firstMass-secondMass)>1.0e-9*firstMass) {
        const double binding=pairBindingEnergy(activePair);
        const double nRung=std::round(std::sqrt(binding/(-formationSpecificEnergy*reducedMass)));
        const bool firstLight=firstMass<secondMass;
        const double sgn1=firstCharge<0.0?-1.0:1.0, sgn2=secondCharge<0.0?-1.0:1.0;
        const double m1=firstDipole.norm(), m2=secondDipole.norm();
        const double Bm=gExternalMagneticField.norm();
        Vec3 e1,e2,b;
        psFieldFrame(gExternalMagneticField,e1,e2,b);
        const double eSpecific2=-binding/(nRung*nRung*reducedMass);
        const double semi2=attractionParameter/(2.0*std::abs(eSpecific2));
        const double L2=1.5*hbar;
        const double sL=firstLight?sgn1:sgn2, mL=firstLight?m1:m2, mH=firstLight?m2:m1;
        const auto level=[&](double spinSign) {
            const Vec3 light=b*(spinSign*sL*mL), heavy=b*mH;
            return firstLight
                ?sommerfeldLevelFineStructureEnergy(semi2,b,light,heavy,L2)
                :sommerfeldLevelFineStructureEnergy(semi2,b,heavy,light,L2);
        };
        const double E[2]={level(-1.0),level(1.0)};
        const double qLight=firstLight?firstCharge:secondCharge,
            qHeavy=firstLight?secondCharge:firstCharge;
        const double massLight=firstLight?firstMass:secondMass;
        const double gLight=std::abs(firstLight?firstGFactor:secondGFactor);
        const double A[2]={
            hyperfineConstantPerIJ(semi2,1,0.5,qLight,qHeavy,massLight,gLight,mH),
            hyperfineConstantPerIJ(semi2,1,1.5,qLight,qHeavy,massLight,gLight,mH)};
        const double a1=-sgn1*m1*Bm, a2=-sgn2*m2*Bm;
        const double aL=hbar*dot(secularLarmorAngularVelocity(),b);
        std::array<double,12> w; std::array<double,144> V;
        psJacobiEigen<12>(pairTwoPHamiltonian(E,A,aL,a1,a2,firstLight),w,V);
        const auto inFrame=[&](const Vec3& v){ return Vec3{dot(v,e1),dot(v,e2),dot(v,b)}; };
        std::complex<double> lc[3], c1[2], c2[2];
        psCoherentL1(inFrame(angularMomentumDirection),lc);
        psCoherentHalf(inFrame(firstDipole*(sgn1/m1)),c1);
        psCoherentHalf(inFrame(secondDipole*(sgn2/m2)),c2);
        PairFormationEigenState& st=gPairFormationEigen;
        for(int i=0;i<3;++i) for(int p=0;p<2;++p) for(int q=0;q<2;++q)
            st.psi[4*i+2*p+q]=gSingletSpinTransport   // as 662: the prepared singlet
                ?lc[i]*((p==0&&q==1)?std::sqrt(0.5):(p==1&&q==0)?-std::sqrt(0.5):0.0)
                :lc[i]*c1[p]*c2[q];
        st.psiSet=true;
        if(pairQm1sTraceStride()>0.0) {   // audit 695 (print only)
            st.V=V; st.e1=e1; st.e2=e2; st.b=b; st.s1=sgn1/m1; st.s2=sgn2/m2; st.traceNext=0.0; st.traceClock=0.0; st.traceSet=true; st.mechDone=false; st.torqueDone=false; st.clockDone=false;
            if(pairTorqueOrbits()>0) {   // audit 699 (print only): H_2P and its linear parts
                const double zero2[2]={0.0,0.0};
                const std::array<double,144> parts[4]={pairTwoPHamiltonian(E,A,aL,a1,a2,firstLight),
                    pairTwoPHamiltonian(E,zero2,0.0,0.0,0.0,firstLight),pairTwoPHamiltonian(zero2,A,0.0,0.0,0.0,firstLight),
                    pairTwoPHamiltonian(zero2,zero2,aL,a1,a2,firstLight)};
                const char* names[4]={"all","fs","hfs","z"};
                for(int part=0;part<4;++part) {
                    std::fprintf(stderr,"PAIR QM1S699 H %s",names[part]);
                    for(int i=0;i<144;++i) std::fprintf(stderr," %.12e",parts[part][i]);
                    std::fprintf(stderr,"\n");
                }
            }
            std::fprintf(stderr,"PAIR QM1S695 form w");
            for(int k=0;k<12;++k) std::fprintf(stderr," %.9e",w[k]);
            std::fprintf(stderr," p");
            for(int k=0;k<12;++k) {
                std::complex<double> o=0.0;
                for(int j=0;j<12;++j) o+=V[j*12+k]*st.psi[j];
                std::fprintf(stderr," %.9f",std::norm(o));
            }
            std::fprintf(stderr,"\n");
        }
        if(pairFormationEigen()) {
            double prob[12], total=0.0;
            for(int k=0;k<12;++k) {
                std::complex<double> o=0.0;
                for(int j=0;j<12;++j) o+=V[j*12+k]*st.psi[j];
                prob[k]=std::norm(o); total+=prob[k];
            }
            std::uint64_t stream=splitMix64(seed^0x683f0e1aULL);
            const double u=drawUniformUnit(stream);
            int k=11; double acc=0.0;
            for(int i=0;i<12;++i) { acc+=prob[i]/total; if(u<acc) { k=i; break; } }
            for(int j=0;j<12;++j) st.v[j]=V[j*12+k];
            st.k=k; st.probability=prob[k]/total; st.active=true;
            if(std::getenv("CREM_DEBUG_BORN"))
                std::fprintf(stderr,"PAIR formation eigen k=%d p=%.6f n %.0f w_k %.12e\n",
                    k,st.probability,nRung,w[k]);
        }
    }
    // Audit 559: a singlet with a channel (Born or prepared) formed in the s band
    // in a field starts as S' -- the second fixed point of the energy of 539 --
    // and follows the rates of 541 instead of the averaged singlet transport.
    if(psSingletFieldImage()&&gSingletSpinTransport&&gSingletChannelEligible
       &&particleAntiparticlePair()&&gExternalMagneticField.norm()>0.0
       &&elements.specificEnergy<0.0
       &&formationOrbital<hbar*(1.0-1.0e-9)
       &&spinsAntiparallel(firstDipole,secondDipole)) {
        const double orbital=formationOrbital;   // audit 649: the rung's orbit
        const double semi=formationSemi, ecc=formationEcc;
        const double m1=firstDipole.norm(), m2=secondDipole.norm();
        const double sgn1=firstCharge<0.0?-1.0:1.0, sgn2=secondCharge<0.0?-1.0:1.0;
        const Vec3 bHat=gExternalMagneticField*(1.0/gExternalMagneticField.norm());
        const double triplet=spinCouplingEnergy(semi,ecc,angularMomentumDirection,
            periapsisDirection,bHat*(sgn1*m1),bHat*(sgn2*m2),orbital);
        const double singletE=spinCouplingEnergy(semi,ecc,angularMomentumDirection,
            periapsisDirection,bHat*(sgn1*m1),bHat*(-sgn2*m2),orbital);
        const double Bm=gExternalMagneticField.norm();
        std::uint64_t imageStream=splitMix64(seed^0x559e5e1f1ULL);
        const double psi=2.0*pi*drawUniformUnit(imageStream);
        const PsFieldEigenImage im=psSingletImageInField(triplet-singletE,
            -sgn1*m1*Bm,-sgn2*m2*Bm,gExternalMagneticField,psi);
        if(im.m==0&&im.singletWeight>=0.5) {
            firstDipole=im.n1*(sgn1*m1);
            secondDipole=im.n2*(sgn2*m2);
            gSingletSpinTransport=false;
            if(std::getenv("CREM_DEBUG_BORN"))
                std::fprintf(stderr,"BORN field singlet -> S' image P_S=%.6f\n",
                    im.singletWeight);
        }
    }
    if(bornTripletInField) {
        const double orbital=formationOrbital;
        const double firstMoment=firstDipole.norm();
        if(orbital>=hbar*(1.0-1.0e-9)&&firstMoment>0.0) {
            const Vec3 bHat=gExternalMagneticField*(1.0/gExternalMagneticField.norm());
            const Vec3 spinHat=firstDipole*((firstCharge<0.0?-1.0:1.0)/firstMoment);
            Vec3 total=angularMomentumDirection*orbital+spinHat*hbar;
            const Vec3 totalHat=total*(1.0/total.norm());
            const double cosine=std::clamp(dot(totalHat,bHat),-1.0,1.0);
            const int m=static_cast<int>(std::lround(1.5*cosine));
            Vec3 target;
            if(m==0) {
                target=totalHat-bHat*cosine;
                target=target.norm()>1.0e-12?target*(1.0/target.norm())
                    :orbitPlaneDirection(bHat,{});
            } else target=bHat*static_cast<double>(m);
            const Vec3 axis=cross(totalHat,target);
            const double sine=axis.norm(), cosArc=dot(totalHat,target);
            if(sine>1.0e-12) {
                const Vec3 k=axis*(1.0/sine);
                const auto turn=[&](const Vec3& v) {
                    return v*cosArc+cross(k,v)*sine+k*(dot(k,v)*(1.0-cosArc));
                };
                angularMomentumDirection=turn(angularMomentumDirection);
                periapsisDirection=orbitPlaneDirection(angularMomentumDirection,
                    turn(periapsisDirection));
                firstDipole=turn(firstDipole);
                secondDipole=turn(secondDipole);
            }
            if(std::getenv("CREM_DEBUG_BORN"))
                std::fprintf(stderr,"BORN field basin (J) m=%d (cos %.4f)\n",m,cosine);
        }
    }

    // Audit 619 (b), (c): Born draw of J (Ps triplet P) and of j, F (hydrogen,
    // muonium) at formation without a field; the configuration is turned into the
    // centre of the drawn label's basin (rule Q lengths).
    if(!formationBasins()&&!(gExternalMagneticField.norm()>0.0)&&elements.specificEnergy<0.0
       &&formationOrbital>=hbar*(1.0-1.0e-9)
       &&firstDipole.norm()>0.0&&secondDipole.norm()>0.0) {
        const double orbital=formationOrbital;
        const int l=std::max(1,static_cast<int>(std::lround(orbital/hbar-0.5)));
        const double LQ=l+0.5;
        const Vec3 Lh=angularMomentumDirection;
        const double sgn1=firstCharge<0.0?-1.0:1.0, sgn2=secondCharge<0.0?-1.0:1.0;
        std::uint64_t bornStream=splitMix64(seed^0x619f0a71ULL);
        if(particleAntiparticlePair()&&gSingletChannelEligible
           &&!spinsAntiparallel(firstDipole,secondDipole)) {
            const Vec3 Sh=firstDipole*(sgn1/firstDipole.norm());
            const double th=std::acos(std::clamp(dot(Lh,Sh),-1.0,1.0));
            const std::vector<double> p=formationBornWeights(l,1.0,th);
            const int J=std::abs(l-1)+formationDraw(p,drawUniformUnit(bornStream));
            const double target=std::acos(std::clamp(((J+0.5)*(J+0.5)-LQ*LQ-2.25)/(2.0*LQ*1.5),-1.0,1.0));
            const Vec3 d1=formationTurn(Sh,Lh,target,firstDipole), d2=formationTurn(Sh,Lh,target,secondDipole);
            firstDipole=d1; secondDipole=d2;
            if(std::getenv("CREM_DEBUG_BORN")) std::fprintf(stderr,"BORN formation J=%d (l=%d)\n",J,l);
        } else if(!particleAntiparticlePair()) {
            const bool firstLight=firstMass<secondMass;
            Vec3& light=firstLight?firstDipole:secondDipole; Vec3& heavy=firstLight?secondDipole:firstDipole;
            const double sl=(firstLight?sgn1:sgn2), shv=(firstLight?sgn2:sgn1);
            const Vec3 sHat=light*(sl/light.norm());
            const double th=std::acos(std::clamp(dot(Lh,sHat),-1.0,1.0));
            const int jIndex=formationDraw(formationBornWeights(l,0.5,th),drawUniformUnit(bornStream));
            const int k=l+jIndex; const double j=k-0.5;
            const double target=std::acos(std::clamp((double(k)*k-LQ*LQ-1.0)/(2.0*LQ),-1.0,1.0));
            light=formationTurn(sHat,Lh,target,light);
            const Vec3 sNew=light*(sl/light.norm()); const Vec3 Jv=Lh*LQ+sNew; const Vec3 Jh=Jv*(1.0/Jv.norm());
            const Vec3 iHat=heavy*(shv/heavy.norm());
            const double th2=std::acos(std::clamp(dot(Jh,iHat),-1.0,1.0));
            const int fIndex=formationDraw(formationBornWeights(j,0.5,th2),drawUniformUnit(bornStream));
            const double F=std::abs(j-0.5)+fIndex;
            const double target2=std::acos(std::clamp(((F+0.5)*(F+0.5)-double(k)*k-1.0)/(2.0*k),-1.0,1.0));
            heavy=formationTurn(iHat,Jh,target2,heavy);
            if(std::getenv("CREM_DEBUG_BORN")) std::fprintf(stderr,"BORN formation j=%.1f F=%.1f (l=%d)\n",j,F,l);
        }
    }

    // Osculating elements of the prepared orbit and the closed-form classical
    // prediction they imply.  The run is stopped when the PERIAPSIS reaches
    // finalApproachMultiple*comptonBarrierRadius, so the reference must be
    // evaluated between the same two orbits, not down to a = 0.
    result.initialSemiMajorAxis=
        -attractionParameter/(2.0*elements.specificEnergy);
    result.initialEccentricity=std::sqrt(std::max(0.0,1.0
        +2.0*elements.specificEnergy*elements.specificAngularMomentum
            *elements.specificAngularMomentum
            /(attractionParameter*attractionParameter)));
    // Classical dipole-dipole interaction energy of the prepared pair, as a
    // frequency, for comparison with the measured hyperfine splitting.
    {
        const Vec3 separation=seedRun.frames.front().first
                             -seedRun.frames.front().second;
        const double distance=separation.norm();
        if(distance>0.0) {
            const Vec3 direction=separation/distance;
            const double coupling=(mu0/(4.0*pi))
                *(dot(firstDipole,secondDipole)
                  -3.0*dot(firstDipole,direction)
                      *dot(secondDipole,direction))
                /(distance*distance*distance);
            result.dipoleCouplingHz=coupling/(2.0*pi*hbar);
        }
    }
    double larmorRatioSum=0.0;
    int larmorRatioCount=0;
    // Cached restart-artefact ratio and the osculating energy it was taken at.
    // Measured trade-off on one full trajectory (seed 42), against the
    // un-thinned collapse time of 131.685 ps:
    //
    //     threshold   wall clock   collapse time   error
    //       0.02        16.27 s      131.685 ps    0.000%   (refreshes every
    //       0.05        13.32 s      130.602 ps    0.822%    checkpoint, so it
    //       0.10        11.26 s      127.694 ps    3.031%    reproduces the
    //                                                        un-thinned answer
    //                                                        exactly)
    //
    // 0.05 is the working point: the error stays well inside the 3% per-jump
    // tolerance the frozen rate already accepts, so the background stays a
    // subordinate approximation.  0.10 was tried first on the assumption that
    // it would too; it does not -- there the background error EQUALS the
    // frozen-rate tolerance and would become co-dominant.  Raising it buys
    // speed at a bias that grows faster than linearly.
    constexpr double backgroundRefreshFraction=0.05;
    bool haveBackgroundRatio=false;
    double backgroundEnergyRatio=0.0;
    double backgroundAngularRatio=0.0;
    double energyAtLastBackground=0.0;
    // Shape of the radiated angular pattern from the most recent measurement
    // run, normalized to unit monopole and left in the ORBITAL frame it was
    // accumulated in (pairOrbitalFrame, audit 260).  Carried here rather than
    // read at the emission site because this estimator is secular: there is
    // no State where the photon is drawn, only osculating elements, and the
    // emission happens many orbits after the flux that shaped it.
    AngularPatternMoments carriedPattern;
    bool haveCarriedPattern=false;
    // The reaction model is a parameter, read from the global once by the
    // overload below: runCremCollapseExperiment runs many of these
    // concurrently, and the collapse-transit run needs a different model
    // from the same thread, so the global must not be re-read or mutated.

    // Poisson-process bookkeeping for stochasticElectricDipole, unused (and
    // costing nothing) for every other model.  Unlike the analogous state in
    // runMechanicalTrajectory (reset fresh per call, correct there because a
    // stochastic MECHANICAL trajectory never spans more than one call), this
    // one must persist across the WHOLE checkpoint loop below: each checkpoint
    // measures only one orbit before analytically SKIPPING up to
    // maxOrbitsSkippedAtOnce more, and it is that skipped span the hazard
    // needs to see (see this reaction model's own comment in
    // electrodynamics.hpp for the measurement that this exposure gap is real).
    // Seeded from this trajectory's own seed, distinctly from anything else
    // splitMix64(seed) is used for elsewhere in this file.
    std::uint64_t stochasticSkipStream=
        splitMix64(seed^0x506f6973736f6e5fULL);
    double stochasticSkipHazard=0.0;
    double stochasticSkipThreshold=drawEmissionThreshold(stochasticSkipStream);
    // CHECKPOINT CLOCK (audit 97).  A checkpoint used to add its whole skip to
    // both clocks even when a photon fired partway through it, so every orbit
    // after the photon was counted at the OLD orbit's period and the photon's
    // consequences started only at the next checkpoint.  The reported
    // lifetime was therefore late by up to one checkpoint -- 18.675 ps at n=1
    // -- and moved with maximumJumpParameter (199.45 or 216.75, 207.74,
    // 203.38 ps at s_max 0.30, 0.15, 0.075, audit 96).
    // STAMP: audit 96's configuration, PRE-DEFAULT-MOVE -- level 2 was the
    // default then, floor on, deterministic emission.  The seed and budget
    // are not recorded in audit 96 and are not reconstructible, so these
    // four numbers are historical evidence that the bug MOVED the lifetime
    // and are not comparable with any of today's; nothing here rests on
    // their values.
    //
    // The hazard is linear in the number of orbits and the stochastic orbit
    // does not change between photons, so the orbit on which the running
    // hazard reaches the threshold can be predicted from the exact per-orbit
    // hazard of the previous checkpoint, and the checkpoint ENDS there.
    // Every clock, the revolution count and both spin-orbit half-steps derive
    // from orbitsToSkip, so they stay consistent with no further change; the
    // lab clock already splits each checkpoint at its photons for the gamma
    // factor, and with the checkpoint ending at the photon that split is now
    // the whole story.  The first checkpoint of a trajectory and the first
    // after every photon run one orbit, because the orbit is new and its rate
    // is not known yet.  CREM_CHECKPOINT_CLOCK=whole restores the old clock.
    const bool checkpointEndsAtPhoton=[]{
        const char* text=std::getenv("CREM_CHECKPOINT_CLOCK");
        return !(text&&std::strcmp(text,"whole")==0);
    }();
    double hazardPerOrbitPrevious=0.0;
    bool hazardRatePrimed=false;
    // CREM_HOLD_AFTER_CLOSURE=<seconds> (audit 351, measurement only): when
    // the emission channel closes, do not stop -- keep the pair on its orbit
    // with the photon hazard at zero (no emission) for this long, so the
    // conservative spin-orbit transport (L cap, spin energy exchange, tensor
    // part) can be watched moving |L| at the final state.  Prints CREM_HOLD
    // per checkpoint.
    static const double holdAfterClosure=std::getenv("CREM_HOLD_AFTER_CLOSURE")
        ?std::atof(std::getenv("CREM_HOLD_AFTER_CLOSURE")):0.0;
    double holdClosureTime=-1.0;
    bool holdingAfterClosure=false;
    // Spin-coupling energy exchange (audit 334): last orbit-averaged U.
    static const bool spinEnergyExchange=
        std::getenv("CREM_NO_SPIN_ENERGY_EXCHANGE")==nullptr;
    double previousDipoleEnergy=0.0;
    bool dipoleEnergyPrimed=false;
    // Audit 657: sum of dU_eng - dF_tr over the transport since the last photon,
    // and of dF_tr (diagnostic).
    double transportLevelCorrection=0.0, transportLevelDrift=0.0;
    // Audit 659: sum of the generator's Zeeman part dZ over the same half-steps.
    double transportZeemanChange=0.0;
    // Annihilation rate bookkeeping (audit 342).  sigma v = 4 pi r_e^2 c is
    // the low-energy singlet annihilation rate coefficient -- a QED IMPORT,
    // which with |psi_1s(0)|^2 gives 124.5 ps; eps_OP the triplet's 3 gamma
    // suppression (import).  The model supplies <n> and w.
    // audit 681: the pair's own radius, 0 for a pair that does not annihilate
    // audit 1050: the geometric rule pi (r_1 + r_2)^2 c, same bits
    const double annihilationRateCoefficient=
        geometricAnnihilationRateCoefficient();
    double annihilationSurvival=1.0, annihilationMeanAccumulated=0.0;
    double annihilationRateHeld=-1.0, annihilationTimeHeld=0.0;
    const auto integrateAnnihilationTo=[&](double time) {
        if(annihilationRateHeld>=0.0&&time>annihilationTimeHeld) {
            const double span=time-annihilationTimeHeld;
            result.annihilationHazardSegments.push_back(
                {annihilationTimeHeld,time,annihilationRateHeld});
            if(annihilationRateHeld>0.0) {
                const double decay=std::exp(-annihilationRateHeld*span);
                annihilationMeanAccumulated+=annihilationSurvival
                    *(1.0-decay)/annihilationRateHeld;
                annihilationSurvival*=decay;
            } else {
                annihilationMeanAccumulated+=annihilationSurvival*span;
            }
        }
        annihilationTimeHeld=time;
    };
    // CONTACT DENSITY (audit 361; CREM_ORBIT_CONTACT_DENSITY=1 restores the
    // orbit-averaged Plummer density of audit 342).  The orbit average
    // barely reaches the origin at n = 1 (6e-4 |psi_1s(0)|^2 at L = hbar/2;
    // lifetimes 1e4 x too long, audits 343-347).  The Quigga-Rosner identity
    // for s-states, |psi(0)|^2 = (mu/2 pi hbar^2) <dV/dr>, with the classical
    // <k/r^2> = k hbar/(n^3 a^2 L) gives n = hbar/(2 pi a^3 n^3 L) -- exactly
    // |psi_1s(0)|^2 at n = 1, L = hbar/2 (audits 350, 353-358) -- and states
    // with l >= 1 (L >= hbar on the Langer lattice) have no contact.
    static const bool orbitContactDensity=
        std::getenv("CREM_ORBIT_CONTACT_DENSITY")!=nullptr;
    const auto contactDensityNow=[&]() {
        if(!(elements.specificEnergy<0.0)) return 0.0;
        const double semi=attractionParameter
            /(2.0*std::abs(elements.specificEnergy));
        // audit 587: the same function as the virtual annihilation (#16)
        // and the HFS -- one contact density for the whole annihilation block
        if(!orbitContactDensity)
            return quiggaRosnerContactDensity(semi,
                elements.specificAngularMomentum*reducedMass);
        const double eccentricitySquared=std::max(0.0,1.0
            +2.0*elements.specificEnergy*elements.specificAngularMomentum
                *elements.specificAngularMomentum
                /(attractionParameter*attractionParameter));
        return orbitAveragedContactDensity(semi,
            std::min(std::sqrt(eccentricitySquared),0.999999));
    };
    const auto currentAnnihilationRate=[&]() {
        if(!(elements.specificEnergy<0.0)) return 0.0;
        const double density=contactDensityNow();
        const double weight=contactTwoPhotonWeight(firstDipole,secondDipole);
        // audit 575: the singlet and triplet rates carried to order alpha^2
        // audit 1387: the triplet with the e+ e- channel of import 28 (mu+ mu-)
        return annihilationRateCoefficient*paraRateQedFactor()*density
            *(weight+(1.0-weight)*tripletRateRatio());
    };
    // Recoil bookkeeping, same lifetime/gating as the hazard state above.
    // CREM's bound initial conditions are always prepared at EXACTLY zero
    // total momentum (crem_trajectory.hpp splits the sampled relative
    // velocity by mass ratio: firstMass*v1+secondMass*v2=0 identically),
    // and every continuous reaction-force model keeps it that way -- a
    // classical self-force is, by construction, Newton's-third-law
    // consistent with its own radiated field. A photon carrying real
    // momentum away and NOT being balanced by an equal and opposite recoil
    // on the pair is exactly the gap the note in crem_trajectory.hpp's
    // applyStochasticDipolePhoton documents (and that comment's own
    // "negligible" claim, measured directly, was wrong for most of this
    // model's depth range).  centreOfMassVelocity starts at the true
    // zero and only ever moves because a photon kicked it.
    const double totalMass=firstMass+secondMass;
    // Seeded from the pair's ACTUAL centre-of-mass velocity rather than
    // hardwired to zero.  For every default run that is still exactly zero,
    // because the bound initial conditions are prepared at zero total
    // momentum -- the sentence above still describes them.  What it no longer
    // does is silently discard a drift the caller asked for
    // (CREM_COM_DRIFT), which is what made that switch unmeasurable.
    //
    // Note what this does and does not change, because the distinction is the
    // whole point.  A common drift is a BOOST, and the pair's internal
    // evolution is boost-invariant, so the proper-time collapse
    // (simulatedTimeTotal, and calibrationSeconds with it) must NOT move and
    // does not: the secular quadrature keeps working in the pair's own frame,
    // which is correct and is deliberately left alone.  The drift's one
    // physical consequence is on the LAB clock, and that is exactly what
    // labFrameTimeTotal already integrates through gammaFromBeta -- it was
    // simply never given a nonzero beta to integrate at the start.  The
    // photon Doppler/aberration block downstream picks the same beta up for
    // free.
    // Inverted relativistically from the pair's total (Noether) momentum by
    // the same helper the trajectory sector uses, so a 0.3 c drift reads back
    // as 0.3 c rather than p/M.
    const Vec3 seededCentreOfMassVelocity=velocityFromMomentum(
        seedRun.frames.front().noetherMomentum,totalMass);
    Vec3 centreOfMassVelocity=isFinite(seededCentreOfMassVelocity)
        ?seededCentreOfMassVelocity:Vec3{0.0,0.0,0.0};

    const auto wallClockStart=std::chrono::steady_clock::now();
    const auto wallClockSpent=[&]() {
        return std::chrono::duration<double>(
            std::chrono::steady_clock::now()-wallClockStart).count();
    };
    // gamma(beta), reused everywhere below that converts an S'-frame
    // duration into what a fixed lab clock reads for the same stretch of
    // proper time.  Same 1e-9 floor as the LabFramePhoton block below: pure
    // noise from a subnormal 1-beta^2 is worse than just calling it 1.
    const auto gammaFromBeta=[](double beta) {
        return beta>1.0e-9
            ?1.0/std::sqrt(std::max(1.0e-300,1.0-beta*beta))
            :1.0;
    };
    // Size of one analytic jump, as the dimensionless s = (3/2) n du0/u0 of
    // the resummed solution below.  s must stay strictly under 1, where the
    // closed form reaches complete collapse.
    //
    // Convergence on one full trajectory (seed 42), collapse time in ps.
    // The table below is CURRENT: it is the default configuration today
    // (--level 1, no ground-state floor, deterministic stochastic emission),
    // remeasured after the six envelope-shape sites were gated on
    // isStochastic (see checkpointProperTime's own comment for why).
    //
    //     s_max    collapse time   before that fix
    //     0.30       199.428          147.824
    //     0.20       198.970          163.715
    //     0.10       198.944          180.782
    //     0.045      199.747          191.427
    //
    // Flat to 0.4% over a 6.7x range, so 0.30 is taken.  The right-hand
    // column is what the same scan gave while those sites applied a sinking
    // envelope to a model whose orbit does not sink between photons: not
    // converged at all, monotonic, and still climbing at the finest step.
    //
    // The table this replaced read 124.169 / 124.957 / 125.585 / 124.986 /
    // 124.328 ps for s_max 0.012 through 0.30 and claimed +/-0.6% over a 25x
    // range.  Those numbers reproduce at no configuration this file has
    // today -- neither 199 ps at --level 1 nor 6206 ps at --level 2 with the
    // floor -- so they predate the present defaults and were carried
    // forward unremeasured.  That is exactly how a stale convergence claim
    // hides a real step dependence, which is why this one carries its
    // configuration in the sentence above.  The
    // frozen-rate hold this replaces returned 130.6-131.7 ps, i.e. 5-6% HIGH,
    // and it was never convergence-tested: at the SAME step size (s = 0.045)
    // the two schemes differ by 4.5%, which is interpolation shape, not step
    // size.  The sign is the expected one -- a zeroth-order hold freezes a
    // loss rate that actually grows as the orbit tightens, so it under-counts
    // the loss and over-states the collapse time.  This change therefore buys
    // accuracy as well as speed.
    constexpr double maximumJumpParameter=0.30;
    constexpr int maxOrbitsSkippedAtOnce=200000;
    constexpr int maxCheckpoints=4000; // ~150 are needed at 3%/jump to cover
        // a factor 100 in |E|; this is a generous safety margin, not a
        // normal stopping point.
    double simulatedTimeTotal=0.0;
    // Lab-frame counterpart of simulatedTimeTotal (README point N):
    // accumulated with the SAME per-checkpoint increments, each weighted by
    // gamma(beta) for whichever constant-beta segment it covers -- see the
    // single increment point below (the stochastic photon while-loop can
    // fire several kicks within one checkpoint, splitting its elapsed proper
    // time at each one's own sAtPhoton) for the actual integration. Equal to
    // simulatedTimeTotal whenever centreOfMassVelocity never leaves zero
    // (every continuous/non-stochastic model), diverging only once photon
    // recoil has actually accumulated a nonzero pair velocity.
    double labFrameTimeTotal=0.0;
    // Momentum the non-reciprocal retarded dipole sector hands the pair,
    // accumulated over the whole trajectory (audit section 110).  Every
    // checkpoint reconstructs its measurement state at zero total momentum,
    // so this is read from the measured orbit and carried here rather than
    // being fed back into the elements.
    Vec3 dipoleDriftMomentum;
    double radiatedEnergyTotal=0.0;
    // Revolutions completed so far.  Every orbit the loop accounts for is
    // counted here exactly once: the resolved measurement orbit is the first
    // of the orbitsToSkip that each checkpoint advances over.
    double revolutionsTotal=0.0;
    // Period of the orbit the pair actually starts on, recorded at the first
    // checkpoint before any secular decay has been applied.
    result.initialPeriodSeconds=osculatingPeriod(
        elements.specificEnergy,attractionParameter);

    int orbitsToSkipPrevious=0;   // diagnostyka CREM_APSIDAL
    // Audit 858: CREM_DEBUG_TRANSIT_ORBIT=1 prints one ORBIT858 line per
    // checkpoint of the continuous (transit) run: a, e, L against the
    // orbit-averaged dipole equations of audit 857.  Print only.
    static const bool debug858=std::getenv("CREM_DEBUG_TRANSIT_ORBIT")!=nullptr;
    const bool print858=debug858&&activeReactionModel
        ==ChargeRadiationReactionModel::individualLandauLifshitz;
    const double angularMomentumAtPreparation858=elements.specificAngularMomentum;
    for(int checkpoint=0;checkpoint<maxCheckpoints;++checkpoint) {
        const OsculatingElements elementsAtStart858=elements;
        // Refreshed every checkpoint so that whichever branch returns below
        // reports the period of the orbit reached at that point.
        // regularizedPeriod(), not the naive formula: below separationFloor()
        // the naive value systematically under- or overestimates the true
        // period (see regularizedPeriod's own comment), and this is a
        // user-facing report, not just internal bookkeeping.
        result.finalPeriodSeconds=regularizedPeriod(
            elements,attractionParameter,separationFloor());
        result.revolutions=revolutionsTotal;
        if(larmorRatioCount>0) {
            result.larmorPowerRatio=larmorRatioSum
                /static_cast<double>(larmorRatioCount);
        }
        // Closed-form prediction for the stretch actually covered so far, so
        // the reference is always evaluated between the same two orbits as
        // the measurement it will be compared with.
        result.analyticCollapseSeconds=classicalInspiralSeconds(
            result.initialSemiMajorAxis,
            -attractionParameter/(2.0*elements.specificEnergy),
            result.initialEccentricity);
        if(const char* debug=std::getenv("CREM_DEBUG");debug) {
            std::cerr<<"checkpoint "<<checkpoint<<" t="<<simulatedTimeTotal*1e12
                     <<"ps lab="<<labFrameTimeTotal*1e12<<"ps |v_cm|="
                     <<centreOfMassVelocity.norm()<<" E="<<elements.specificEnergy<<" L="
                     <<elements.specificAngularMomentum<<" wall="
                     <<wallClockSpent()<<"s"<<std::endl;
        }
        // CREM_ACTION_TRACE: the two Bohr-Sommerfeld actions of the
        // osculating orbit at every checkpoint (audit 131).  For the Kepler
        // problem J_phi = 2 pi L and J_r = 2 pi (K sqrt(mu/2|E|) - L), so
        // (J_r + J_phi)/h is the same n_E the photon ladder prints; the split
        // is what says whether a photon removes a quantum from one action
        // without removing it from the total.  Nothing here feeds back.
        if(std::getenv("CREM_ACTION_TRACE")) {
            const double binding=-elements.specificEnergy*reducedMass;
            const double groundBinding=
                -groundStateSpecificEnergy()*reducedMass;
            const double total=binding>0.0
                ?std::sqrt(groundBinding/binding):0.0;
            const double azimuthal=
                elements.specificAngularMomentum*reducedMass/hbar;
            std::fprintf(stderr,
                "ACTION checkpoint=%d t=%.9e a_over_apair=%.9f"
                " n=%.9f Jphi_over_h=%.9f Jr_over_h=%.9f e=%.9f"
                " eps=%.17e L=%.17e"
                " mu1=%.9e,%.9e,%.9e mu2=%.9e,%.9e,%.9e"
                " nhat=%.9e,%.9e,%.9e\n",
                checkpoint,simulatedTimeTotal,
                binding>0.0?groundBinding/binding:0.0,total,azimuthal,
                total-azimuthal,
                total>0.0?std::sqrt(std::max(0.0,
                    1.0-azimuthal*azimuthal/(total*total))):0.0,
                elements.specificEnergy,elements.specificAngularMomentum,
                firstDipole.x,firstDipole.y,firstDipole.z,
                secondDipole.x,secondDipole.y,secondDipole.z,
                angularMomentumDirection.x,angularMomentumDirection.y,
                angularMomentumDirection.z);
        }
        if(std::getenv("CREM_DEBUG_PRECISE")) {
            std::cerr<<std::setprecision(17)
                     <<"  PRECISE checkpoint "<<checkpoint<<": E="
                     <<elements.specificEnergy<<" L="
                     <<elements.specificAngularMomentum
                     <<std::setprecision(6)<<std::endl;
        }
        if(wallClockSpent()>wallClockBudgetSeconds) {
            result.calibrationOutcome=SimulationOutcome::ObservationLimit;
            result.calibrationSeconds=simulatedTimeTotal;
            result.calibrationSecondsLab=labFrameTimeTotal;
            return result;
        }
        // Dipole-aware, not the bare Kepler inversion: at the terminal radius
        // the omitted dipole term is 44.7% of Coulomb and larger than the
        // binding it is compared against, and this value is what the Compton
        // barrier test below reads.  See dipoleAwarePeriapsis for the
        // derivation and for why the element itself stays Keplerian.
        const double periapsis=dipoleAwarePeriapsis(
            elements,attractionParameter,firstDipole,secondDipole,
            angularMomentumDirection,reducedMass);
        if(!(periapsis>0.0)||!std::isfinite(periapsis)) {
            if(std::getenv("CREM_DEBUG"))
                std::cerr<<"  DIAG failure=periapsis periapsis="<<periapsis
                         <<" specificEnergy="<<elements.specificEnergy
                         <<" specificAngularMomentum="
                         <<elements.specificAngularMomentum<<std::endl;
            result.calibrationOutcome=SimulationOutcome::NumericalFailure;
            return result;
        }

        if(std::getenv("CREM_APSIDAL")) {
            const double apsidal=apsidalAngleOverPi(
                elements,attractionParameter,firstDipole,secondDipole,
                angularMomentumDirection,reducedMass);
            const double aNow=-attractionParameter
                /(2.0*elements.specificEnergy);
            double fullPeriod=0.0,fullEcc=0.0;
            const bool ok=fullPotentialOrbit(
                elements,attractionParameter,firstDipole,secondDipole,
                angularMomentumDirection,reducedMass,fullPeriod,fullEcc);
            const double keplerEcc=std::sqrt(std::max(0.0,1.0
                +2.0*elements.specificEnergy*elements.specificAngularMomentum
                    *elements.specificAngularMomentum
                    /(attractionParameter*attractionParameter)));
            const double keplerPeriod=osculatingPeriod(
                elements.specificEnergy,attractionParameter);
            // One assembled string, one insertion: trajectories run
            // concurrently and a chain of << interleaves mid-line.
            std::ostringstream apsidalLine;
            apsidalLine<<"APSIDAL cp="<<checkpoint
                     <<" a="<<aNow<<" periapsis="<<periapsis
                     <<" ratio="<<std::setprecision(9)<<apsidal
                     <<" eK="<<keplerEcc<<" eF="<<(ok?fullEcc:-1.0)
                     <<" TK="<<keplerPeriod<<" TF="<<(ok?fullPeriod:-1.0)
                     <<" skip="<<orbitsToSkipPrevious;
            // Rozstrzygniecie luznej nitki: czy brak pasma radialnego bierze
            // sie z tego, ze margines energii nad orbita kolowa (proporcjonalny
            // do e^2) jest mniejszy niz sama perturbacja dipolowa.
            {
                const double Lspec=elements.specificAngularMomentum;
                const double margin=0.5*attractionParameter*attractionParameter
                    *keplerEcc*keplerEcc/(Lspec*Lspec);      // K^2 e^2 / 2L^2
                const double rCirc=Lspec*Lspec/attractionParameter;
                const double udd=std::abs(azimuthAveragedDipoleEnergy(
                    rCirc,firstDipole,secondDipole,angularMomentumDirection))
                    /reducedMass;
                // Surowy dyskryminant PRZED klamra max(0,.) -- jesli jest
                // ujemny, para (E,L) nie opisuje zadnej orbity keplerowskiej,
                // bo L przekracza wartosc kolowa dla tego E.
                const double rawDisc=1.0
                    +2.0*elements.specificEnergy*Lspec*Lspec
                        /(attractionParameter*attractionParameter);
                apsidalLine<<" margin="<<margin*reducedMass
                           <<" udd="<<udd*reducedMass
                           <<" ratio2="<<(udd>0.0?margin/udd:-1.0)
                           <<" disc="<<rawDisc;
            }
            {
                const double bs=pairBindingEnergy(activePair);
                const double oe=reducedMass*std::abs(elements.specificEnergy);
                const double lvl=(oe>0.0&&bs>0.0)?std::sqrt(bs/oe):-1.0;
                const double hw=hbar*(2.0*pi/regularizedPeriod(
                    elements,attractionParameter,separationFloor()));
                const double dE=(lvl>1.0&&lvl<2.0)
                    ?bs*(1.0-1.0/(lvl*lvl)):-1.0;
                apsidalLine<<" nlev="<<lvl<<" hw_eV="<<hw/elementaryCharge
                           <<" dE_eV="<<(dE>0?dE/elementaryCharge:-1.0);
            }
            apsidalLine<<std::setprecision(6);
            std::cerr<<apsidalLine.str()<<std::endl;
        }
        const State measurementState=osculatingPeriapsisState(
            elements,attractionParameter,firstDipole,secondDipole,
            angularMomentumDirection,periapsisDirection,zeroPointPhase);
        // Audit 698 (print only): the first checkpoint's state after formation on the
        // mechanical path (step by step, BMT in the partner's and the external field,
        // no reaction, no photon) for CREM_PAIR_MECH_TRACE seconds, projected as the
        // 695 trace: |L^>|s1^>|s2^> with L^ from mu r x v, formation 2P basis.
        if(gPairFormationEigen.traceSet&&!gPairFormationEigen.mechDone&&pairMechTraceWindow()>0.0) {
            PairFormationEigenState& st=gPairFormationEigen;
            st.mechDone=true;
            const double stride=pairQm1sTraceStride();
            double next=measurementState.time;
            long long steps=0;
            const auto wall0=std::chrono::steady_clock::now();
            SimulationOptions traceOptions;
            traceOptions.collectFrames=false;
            traceOptions.observationTime=pairMechTraceWindow();
            traceOptions.radiatedEnergyBookkeeping=false;
            traceOptions.stepReady=[&](const State& x) {
                ++steps;
                if(x.time<next) return;
                next=x.time+stride;
                const Vec3 Lv=cross(x.firstPosition-x.secondPosition,x.firstVelocity-x.secondVelocity)*reducedMass;
                const double ln=Lv.norm();
                if(!(ln>0.0)) return;
                const auto inFrame=[&](const Vec3& v){ return Vec3{dot(v,st.e1),dot(v,st.e2),dot(v,st.b)}; };
                std::complex<double> lc[3], c1[2], c2[2], psi[12];
                psCoherentL1(inFrame(Lv*(1.0/ln)),lc);
                psCoherentHalf(inFrame(x.firstDipole*(st.s1*firstDipole.norm()/x.firstDipole.norm())),c1);
                psCoherentHalf(inFrame(x.secondDipole*(st.s2*secondDipole.norm()/x.secondDipole.norm())),c2);
                for(int i=0;i<3;++i) for(int p=0;p<2;++p) for(int q=0;q<2;++q) psi[4*i+2*p+q]=lc[i]*c1[p]*c2[q];
                std::fprintf(stderr,"PAIR QM1S698 t %.9e L %.9f m1 %.9f m2 %.9f p",x.time-measurementState.time,ln/hbar,
                    x.firstDipole.norm()/firstDipole.norm(),x.secondDipole.norm()/secondDipole.norm());
                for(int k=0;k<12;++k) {
                    std::complex<double> o=0.0;
                    for(int j=0;j<12;++j) o+=st.V[j*12+k]*psi[j];
                    std::fprintf(stderr," %.9f",std::norm(o));
                }
                std::fprintf(stderr,"\n");
            };
            const MechanicalTrajectoryResult traced=runMechanicalTrajectory(
                measurementState,pairMechTraceWindow(),std::min(nuclearCutoff,0.5*collapseStopRadius()),traceOptions,
                ChargeRadiationReactionModel::disabled);
            std::fprintf(stderr,"PAIR QM1S698 end elapsed %.9e outcome %d steps %lld wall %.3f\n",traced.elapsedTime,
                static_cast<int>(traced.outcome),steps,
                std::chrono::duration<double>(std::chrono::steady_clock::now()-wall0).count());
        }
        // regularizedPeriod(), not the naive formula: this sizes the ONE
        // orbit the measurement below actually integrates, and the naive
        // period stops matching a true orbit of the clamped force law
        // exactly where osculatingPeriapsisState's own teleport target does
        // (see regularizedPeriod's comment for the measured symptom this
        // fixes).
        const double period=regularizedPeriod(
            elements,attractionParameter,separationFloor());
        // Audit 701 (print only): the clock's action per radial period on the mechanical path
        // (no reaction) from the first checkpoint's state after formation, against the level n
        // and L/hbar the wave lock reads: J = sum_i p_i.dx_i with p_i = gamma m v_i + q_i A_Darwin
        // (the Darwin part is 2 L_Darwin dt), the swept angle, the canonical L and the energy.
        // Audit 702: also for a particle-antiparticle pair (Ps), at its first checkpoint, without
        // the 683 trace; the start line carries L^, both spins and the periapsis, the period lines
        // the mean dipole-dipole and charge-dipole energies.
        if((gPairFormationEigen.traceSet||particleAntiparticlePair())&&!gPairFormationEigen.clockDone
           &&pairClockPeriods()>0) {
            gPairFormationEigen.clockDone=true;
            const Vec3 axis=angularMomentumDirection;
            const Vec3 u1=periapsisDirection-axis*dot(periapsisDirection,axis);
            const Vec3 ex=u1*(1.0/u1.norm()), ey=cross(axis,ex);
            const Vec3 s1u=firstDipole*((firstCharge<0.0?-1.0:1.0)/firstDipole.norm());
            const Vec3 s2u=secondDipole*((secondCharge<0.0?-1.0:1.0)/secondDipole.norm());
            std::fprintf(stderr,"PAIR CLOCK701 start nlock %.12f Xlock %.12f binding %.12e"
                " L %.12f %.12f %.12f s1 %.12f %.12f %.12f s2 %.12f %.12f %.12f peri %.12f %.12f %.12f\n",
                std::sqrt(pairBindingEnergy(activePair)/(-elements.specificEnergy*reducedMass)),
                elements.specificAngularMomentum*reducedMass/hbar,pairBindingEnergy(activePair),
                axis.x,axis.y,axis.z,s1u.x,s1u.y,s1u.z,s2u.x,s2u.y,s2u.z,ex.x,ex.y,ex.z);
            // Audit 706: CREM_PAIR_CLOCK_INSTANT=1 runs the clock on the instantaneous sum (the stochastic
            // model's mechanical path, photons off by CREM_MECHANICAL_HAZARD_SCALE=0), its energy with the
            // charge-dipole weight 0, and integrates its velocity-linear Lagrangians L_qmu and L_T.
            static const bool clockInstant=std::getenv("CREM_PAIR_CLOCK_INSTANT")!=nullptr;
            // Audit 707: the same integrals on the retarded sum in its 569 form (L_T), CREM_LAB_SPIN_MOMENTA=1.
            static const bool clockLabSpin=std::getenv("CREM_LAB_SPIN_MOMENTA")!=nullptr;
            // Audit 709: CREM_PAIR_CLOCK_SCALE=eps starts the clock from the measurement state scaled about
            // the centre of mass (positions x (1 + eps), velocities x 1/(1 + eps): L kept, E moved) and adds
            // the canonical angular momenta of the velocity-linear terms (Lq, LTh) to the period lines.
            static const char* clockScaleText=std::getenv("CREM_PAIR_CLOCK_SCALE");
            static const bool clockScaleSet=clockScaleText!=nullptr;
            // Audit 710: CREM_PAIR_CLOCK_VSCALE=eps scales the velocities about the centre of mass by (1 + eps)
            // with the positions kept (L and E moved); combines with CREM_PAIR_CLOCK_SCALE.
            static const char* clockVScaleText=std::getenv("CREM_PAIR_CLOCK_VSCALE");
            static const bool clockFamily=clockScaleSet||clockVScaleText!=nullptr;
            // Audit 786 (print only): CREM_PAIR_CLOCK_SPLIT=1 adds per-particle spatial phases J1 = int p1.v1 dt, J2, proper-time lags
            // Tau_i = int m_i c^2 (1 - 1/gamma_i) dt and PV = (p1 + p2).V_cm T (start of the period) to the period lines;
            // CREM_PAIR_CLOCK_BOOST=<beta>,plane|axis adds beta c along the periapsis axis (plane) or along L (axis) to both velocities at the clock start.
            static const bool clockSplit=std::getenv("CREM_PAIR_CLOCK_SPLIT")!=nullptr;
            static const char* clockBoostText=std::getenv("CREM_PAIR_CLOCK_BOOST");
            struct Sample { double t,g,E,phi,radial,Udd,Uqd,gh,gT,Lh,LT,gq,gTh,e1,e0,lq,lTh,j1,j2,t1,t2; Vec3 Lc,rv,vrel,d1,d2,P,V; };
            // Audit 716: CREM_PAIR_CLOCK_LRL=1 adds a line per period with the periapsis direction, L^ (r x v_rel) and both spin directions.
            static const bool clockLrl=std::getenv("CREM_PAIR_CLOCK_LRL")!=nullptr;
            const auto sample=[&](const State& x,double phiPrev,bool havePrev) {
                const Vec3 r=x.firstPosition-x.secondPosition; const double rn=r.norm();
                const Vec3 n=r*(1.0/rn);
                const double pre=coulomb*firstCharge*secondCharge/(2.0*c*c*rn);
                const Vec3 A1=(x.secondVelocity+n*dot(x.secondVelocity,n))*pre;   // q1 A at 1
                const Vec3 A2=(x.firstVelocity+n*dot(x.firstVelocity,n))*pre;    // q2 A at 2
                const Vec3 p1=x.firstVelocity*(gamma(x.firstVelocity)*firstMass)+A1;
                const Vec3 p2=x.secondVelocity*(gamma(x.secondVelocity)*secondMass)+A2;
                Sample q;
                q.t=x.time; q.g=dot(p1,x.firstVelocity)+dot(p2,x.secondVelocity);
                q.j1=dot(p1,x.firstVelocity); q.j2=dot(p2,x.secondVelocity);   // audit 786
                q.t1=firstMass*c*c*(1.0-1.0/gamma(x.firstVelocity)); q.t2=secondMass*c*c*(1.0-1.0/gamma(x.secondVelocity));
                q.P=p1+p2;
                q.E=conservativeParticleEnergy(x,clockInstant?0.0:1.0);
                // Audit 708: both weights of the charge-dipole term, for their range over a period.
                q.e1=levelWeightTrace()?conservativeParticleEnergy(x,1.0):0.0;
                q.e0=levelWeightTrace()?conservativeParticleEnergy(x,0.0):0.0;
                q.Udd=pairDipoleInteractionEnergy(r,x.firstDipole,x.secondDipole);   // audit 702
                q.Uqd=chargeDipoleInteractionEnergy(x);
                // Audit 705: the spin momenta of the retarded sum (570) at lowest order -- hidden m x E/c^2 and
                // Thomas q E x S/(m c^2), E the partner's Coulomb field, S = m/gamma_g.
                const Vec3 E1=r*(coulomb*secondCharge/(rn*rn*rn)), E2=r*(-coulomb*firstCharge/(rn*rn*rn));
                const Vec3 h1=cross(x.firstDipole,E1)*(1.0/(c*c)), h2=cross(x.secondDipole,E2)*(1.0/(c*c));
                const Vec3 T1=cross(E1,x.firstDipole*(1.0/firstGyromagneticRatioOf()))*(firstCharge/(firstMass*c*c));
                const Vec3 T2=cross(E2,x.secondDipole*(1.0/secondGyromagneticRatioOf()))*(secondCharge/(secondMass*c*c));
                q.gh=dot(h1,x.firstVelocity)+dot(h2,x.secondVelocity);
                q.gT=dot(T1,x.firstVelocity)+dot(T2,x.secondVelocity);
                q.Lh=dot(cross(x.firstPosition,h1)+cross(x.secondPosition,h2),axis);
                q.LT=dot(cross(x.firstPosition,T1)+cross(x.secondPosition,T2),axis);
                // Audit 706: L_qmu = q_c (v_c - v_mu).A_mu(r_c - r_mu), A_mu = (mu0/4 pi) mu x d/d^3, both pairs; L_T = v_p,cm.A_T,
                // A_T = (k q_o q_p/(2 m_p c^2)) (d x S_p)/d^3, d = r_p - r_o (as thomasBackReactionForces, Coulomb profile).
                const double mu0f=mu0/(4.0*pi), r3=rn*rn*rn;
                const Vec3 A2at1=cross(x.secondDipole,r)*(mu0f/r3);           // moment 2 at charge 1, d = r1 - r2
                const Vec3 A1at2=cross(x.firstDipole,r*-1.0)*(mu0f/r3);       // moment 1 at charge 2
                q.gq=firstCharge*dot(x.firstVelocity-x.secondVelocity,A2at1)
                    +secondCharge*dot(x.secondVelocity-x.firstVelocity,A1at2);
                const double w1=gamma(x.firstVelocity)*firstMass, w2=gamma(x.secondVelocity)*secondMass;
                const Vec3 vcm=(x.firstVelocity*w1+x.secondVelocity*w2)*(1.0/(w1+w2));
                q.V=vcm;   // audit 786
                const Vec3 S1=x.firstDipole*(1.0/firstGyromagneticRatioOf()), S2=x.secondDipole*(1.0/secondGyromagneticRatioOf());
                const Vec3 AT1=cross(r,S1)*(coulomb*secondCharge*firstCharge/(2.0*firstMass*c*c*r3));
                const Vec3 AT2=cross(r*-1.0,S2)*(coulomb*firstCharge*secondCharge/(2.0*secondMass*c*c*r3));
                q.gTh=dot(x.firstVelocity-vcm,AT1)+dot(x.secondVelocity-vcm,AT2);
                // Audit 709: canonical L of L_qmu (charge +q A_mu, moment carrier -q A_mu) and of L_T (p: A_T w_o/W, o: -A_T w_o/W).
                q.lq=dot(cross(r,A2at1*firstCharge)+cross(r*-1.0,A1at2*secondCharge),axis);
                q.lTh=dot(cross(r,AT1*(w2/(w1+w2)))+cross(r*-1.0,AT2*(w1/(w1+w2))),axis);
                double phi=std::atan2(dot(r,ey),dot(r,ex));
                if(havePrev) { while(phi-phiPrev>pi) phi-=2.0*pi; while(phi-phiPrev<-pi) phi+=2.0*pi; }
                q.phi=phi; q.radial=dot(r,x.firstVelocity-x.secondVelocity);
                q.Lc=cross(x.firstPosition,p1)+cross(x.secondPosition,p2);
                q.rv=r; q.vrel=x.firstVelocity-x.secondVelocity; q.d1=x.firstDipole; q.d2=x.secondDipole;   // audit 716
                return q;
            };
            bool havePrev=false, started=false; Sample prev{};
            double e1lo=1e300, e1hi=-1e300, e0lo=1e300, e0hi=-1e300;   // audit 708
            int k=0; double J=0.0, intE=0.0, Lint=0.0, Eint=0.0, tStart=0.0, phiStart=0.0, Dint=0.0, Qint=0.0, Jh=0.0, JT=0.0, LhI=0.0, LTI=0.0, Jq=0.0, JTh=0.0;
            double LqI=0.0, LThI=0.0;   // audit 709
            double J1=0.0, J2=0.0, Tau1=0.0, Tau2=0.0, PVstart=0.0;   // audit 786
            SimulationOptions clockOptions;
            clockOptions.collectFrames=false;
            clockOptions.observationTime=(pairClockPeriods()+1.5)*period;
            clockOptions.radiatedEnergyBookkeeping=false;
            clockOptions.stepReady=[&](const State& x) {
                const Sample q=sample(x,prev.phi,havePrev);
                if(havePrev) {
                    const double dt=q.t-prev.t;
                    const bool crossing=prev.radial<0.0&&q.radial>=0.0;
                    const double f=crossing?prev.radial/(prev.radial-q.radial):1.0;   // periapsis at prev + f dt
                    const auto lerp=[&](double a,double b,double w){ return a+(b-a)*w; };
                    const double La=dot(prev.Lc,axis), Lb=dot(q.Lc,axis);
                    if(started) {   // the part up to the periapsis (all of the step without one)
                        const double w=f, gm=lerp(prev.g,q.g,w), Em=lerp(prev.E,q.E,w), Lm=lerp(La,Lb,w);
                        J+=0.5*(prev.g+gm)*w*dt; intE+=0.5*(prev.E+Em)*w*dt;
                        Lint+=0.5*(La+Lm)*w*dt; Eint+=0.5*(prev.E+Em)*w*dt;
                        Dint+=0.5*(prev.Udd+lerp(prev.Udd,q.Udd,w))*w*dt; Qint+=0.5*(prev.Uqd+lerp(prev.Uqd,q.Uqd,w))*w*dt;
                        Jh+=0.5*(prev.gh+lerp(prev.gh,q.gh,w))*w*dt; JT+=0.5*(prev.gT+lerp(prev.gT,q.gT,w))*w*dt;
                        LhI+=0.5*(prev.Lh+lerp(prev.Lh,q.Lh,w))*w*dt; LTI+=0.5*(prev.LT+lerp(prev.LT,q.LT,w))*w*dt;
                        Jq+=0.5*(prev.gq+lerp(prev.gq,q.gq,w))*w*dt; JTh+=0.5*(prev.gTh+lerp(prev.gTh,q.gTh,w))*w*dt;
                        LqI+=0.5*(prev.lq+lerp(prev.lq,q.lq,w))*w*dt; LThI+=0.5*(prev.lTh+lerp(prev.lTh,q.lTh,w))*w*dt;
                        J1+=0.5*(prev.j1+lerp(prev.j1,q.j1,w))*w*dt; J2+=0.5*(prev.j2+lerp(prev.j2,q.j2,w))*w*dt;   // audit 786
                        Tau1+=0.5*(prev.t1+lerp(prev.t1,q.t1,w))*w*dt; Tau2+=0.5*(prev.t2+lerp(prev.t2,q.t2,w))*w*dt;
                    }
                    if(crossing) {
                        const double tp=prev.t+f*dt, phip=lerp(prev.phi,q.phi,f);
                        if(started) {
                            const double T=tp-tStart;
                            std::fprintf(stderr,"PAIR CLOCK701 k %d T %.15e J %.15e dphi %.15e Lcan %.15e E %.15e intE %.15e"
                                " Udd %.15e Uqd %.15e Jh %.15e JT %.15e Lh %.15e LT %.15e",k,T,J,phip-phiStart,Lint/T,Eint/T,intE,
                                Dint/T,Qint/T,Jh,JT,LhI/T,LTI/T);
                            if(clockInstant||clockLabSpin||clockFamily) std::fprintf(stderr," Jq %.15e JTh %.15e",Jq,JTh);   // audits 706, 707
                            if(clockFamily) std::fprintf(stderr," Lq %.15e LTh %.15e",LqI/T,LThI/T);   // audit 709
                            if(levelWeightTrace()) std::fprintf(stderr," rng1 %.9e rng0 %.9e",e1hi-e1lo,e0hi-e0lo);   // audit 708
                            if(clockSplit) std::fprintf(stderr," J1 %.15e J2 %.15e Tau1 %.15e Tau2 %.15e PV %.15e",J1,J2,Tau1,Tau2,PVstart*T);   // audit 786
                            std::fprintf(stderr,"\n");
                            if(clockLrl) {   // audit 716
                                const auto lv=[&](const Vec3& a,const Vec3& b){ return a+(b-a)*f; };
                                const Vec3 rp=lv(prev.rv,q.rv), Lk=cross(rp,lv(prev.vrel,q.vrel));
                                const Vec3 ph=rp*(1.0/rp.norm()), Lu=Lk*(1.0/Lk.norm());
                                const Vec3 d1=lv(prev.d1,q.d1), d2=lv(prev.d2,q.d2);
                                const Vec3 a1=d1*((firstCharge<0.0?-1.0:1.0)/d1.norm()), a2=d2*((secondCharge<0.0?-1.0:1.0)/d2.norm());
                                std::fprintf(stderr,"PAIR LRL716 k %d peri %.15e %.15e %.15e L %.15e %.15e %.15e s1 %.15e %.15e %.15e s2 %.15e %.15e %.15e\n",
                                    k,ph.x,ph.y,ph.z,Lu.x,Lu.y,Lu.z,a1.x,a1.y,a1.z,a2.x,a2.y,a2.z);
                            }
                            ++k;
                        }
                        started=k<pairClockPeriods();
                        J=intE=Lint=Eint=Dint=Qint=Jh=JT=LhI=LTI=Jq=JTh=LqI=LThI=0.0; tStart=tp; phiStart=phip;
                        J1=J2=Tau1=Tau2=0.0; { const auto lv=[&](const Vec3& a,const Vec3& b){ return a+(b-a)*f; }; PVstart=dot(lv(prev.P,q.P),lv(prev.V,q.V)); }   // audit 786
                        e1lo=e0lo=1e300; e1hi=e0hi=-1e300;
                        if(started) {   // the rest of the step after the periapsis
                            const double w=1.0-f, gm=lerp(prev.g,q.g,f), Em=lerp(prev.E,q.E,f), Lm=lerp(La,Lb,f);
                            J+=0.5*(gm+q.g)*w*dt; intE+=0.5*(Em+q.E)*w*dt;
                            Lint+=0.5*(Lm+Lb)*w*dt; Eint+=0.5*(Em+q.E)*w*dt;
                            Dint+=0.5*(lerp(prev.Udd,q.Udd,f)+q.Udd)*w*dt; Qint+=0.5*(lerp(prev.Uqd,q.Uqd,f)+q.Uqd)*w*dt;
                            Jh+=0.5*(lerp(prev.gh,q.gh,f)+q.gh)*w*dt; JT+=0.5*(lerp(prev.gT,q.gT,f)+q.gT)*w*dt;
                            LhI+=0.5*(lerp(prev.Lh,q.Lh,f)+q.Lh)*w*dt; LTI+=0.5*(lerp(prev.LT,q.LT,f)+q.LT)*w*dt;
                            Jq+=0.5*(lerp(prev.gq,q.gq,f)+q.gq)*w*dt; JTh+=0.5*(lerp(prev.gTh,q.gTh,f)+q.gTh)*w*dt;
                            LqI+=0.5*(lerp(prev.lq,q.lq,f)+q.lq)*w*dt; LThI+=0.5*(lerp(prev.lTh,q.lTh,f)+q.lTh)*w*dt;
                            J1+=0.5*(lerp(prev.j1,q.j1,f)+q.j1)*w*dt; J2+=0.5*(lerp(prev.j2,q.j2,f)+q.j2)*w*dt;   // audit 786
                            Tau1+=0.5*(lerp(prev.t1,q.t1,f)+q.t1)*w*dt; Tau2+=0.5*(lerp(prev.t2,q.t2,f)+q.t2)*w*dt;
                        }
                    }
                }
                if(started) { e1lo=std::min(e1lo,q.e1); e1hi=std::max(e1hi,q.e1); e0lo=std::min(e0lo,q.e0); e0hi=std::max(e0hi,q.e0); }
                prev=q; havePrev=true;
            };
            State clockStart=measurementState;
            const double clockEps=clockScaleSet?std::atof(clockScaleText):0.0;
            const double clockEpsV=clockVScaleText?std::atof(clockVScaleText):0.0;
            if(clockEps!=0.0||clockEpsV!=0.0) {   // audits 709, 710 (both 0: the state untouched, bit for bit)
                const double eps=clockEps, velocityFactor=(1.0+clockEpsV)/(1.0+eps);
                const double w1=gamma(clockStart.firstVelocity)*firstMass, w2=gamma(clockStart.secondVelocity)*secondMass;
                const Vec3 R=(clockStart.firstPosition*w1+clockStart.secondPosition*w2)*(1.0/(w1+w2));
                const Vec3 V=(clockStart.firstVelocity*w1+clockStart.secondVelocity*w2)*(1.0/(w1+w2));
                clockStart.firstPosition=R+(clockStart.firstPosition-R)*(1.0+eps);
                clockStart.secondPosition=R+(clockStart.secondPosition-R)*(1.0+eps);
                clockStart.firstVelocity=V+(clockStart.firstVelocity-V)*velocityFactor;
                clockStart.secondVelocity=V+(clockStart.secondVelocity-V)*velocityFactor;
                synchronizeCovariantDipoles(clockStart);
            }
            if(clockBoostText) {   // audit 786: Galilean boost of the clock start (no boost: the state untouched)
                const double beta=std::atof(clockBoostText); const char* comma=std::strchr(clockBoostText,',');
                const Vec3 dir=(comma&&std::strcmp(comma+1,"axis")==0)?axis:ex;
                const Vec3 V=dir*(beta*c);
                clockStart.firstVelocity=clockStart.firstVelocity+V; clockStart.secondVelocity=clockStart.secondVelocity+V;
                synchronizeCovariantDipoles(clockStart);
                std::fprintf(stderr,"PAIR CLOCK786 boost beta %.6e dir %.12f %.12f %.12f\n",beta,dir.x,dir.y,dir.z);
            }
            const MechanicalTrajectoryResult clockRun=runMechanicalTrajectory(
                clockStart,clockOptions.observationTime,std::min(nuclearCutoff,0.5*collapseStopRadius()),
                clockOptions,clockInstant?ChargeRadiationReactionModel::stochasticElectricDipole
                    :ChargeRadiationReactionModel::disabled);
            std::fprintf(stderr,"PAIR CLOCK701 end periods %d elapsed %.9e outcome %d\n",k,clockRun.elapsedTime,
                static_cast<int>(clockRun.outcome));
        }
        // Audit 699 (print only): the start increments of L^, s1^, s2^ over N orbits from the
        // first checkpoint's state after formation -- secular transport and mechanical path,
        // each with the external field and with it zeroed for the call (restored exactly).
        if((gPairFormationEigen.traceSet||gPairFormationEigen.torqueOnly)&&!gPairFormationEigen.torqueDone&&pairTorqueOrbits()>0) {
            PairFormationEigenState& st=gPairFormationEigen;
            st.torqueDone=true;
            const double dt=period*(pairTorqueOrbits()-pairTorqueEndOffset());   // audit 798: CREM_PAIR_TORQUE_APO
            const double semi=-attractionParameter/(2.0*elements.specificEnergy);
            const double n1=firstDipole.norm(), n2=secondDipole.norm();
            const auto inFrame=[&](const Vec3& v){ return Vec3{dot(v,st.e1),dot(v,st.e2),dot(v,st.b)}; };
            const auto unit=[](const Vec3& v){ return v*(1.0/v.norm()); };
            const auto vec=[&](const char* tag,const Vec3& v) {
                const Vec3 f=inFrame(v); std::fprintf(stderr," %s %.15e %.15e %.15e",tag,f.x,f.y,f.z); };
            const Vec3 L0=angularMomentumDirection*(elements.specificAngularMomentum*reducedMass);
            const Vec3 s10=unit(firstDipole)*(st.s1*n1), s20=unit(secondDipole)*(st.s2*n2);
            const auto report=[&](const char* tag,double elapsed,const Vec3& L1,const Vec3& d1,const Vec3& d2) {
                std::fprintf(stderr,"PAIR QM1S699 %s dt %.9e",tag,elapsed);
                vec("L0",unit(L0)); vec("s10",s10); vec("s20",s20);
                vec("L1",unit(L1)); vec("s11",unit(d1)*(st.s1*n1)); vec("s21",unit(d2)*(st.s2*n2));
                std::fprintf(stderr," Ln0 %.12f Ln1 %.12f\n",L0.norm()/hbar,L1.norm()/hbar);
            };
            // Audit 794 (699 measurement only, CREM_PAIR_TORQUE_RELSTART): measurementState is the Kepler periapsis state
            // (v_p = L/(mu r_p), non-relativistic) while the motion is relativistic, so its conserved energy sits ~3/8 m v_p^4/c^2
            // above the torus.  The copy keeps directions, spins and phase; relativistic L = r p (|p1| = |p2| = p, momentum zero)
            // equals the nominal L and the conserved energy equals the Sommerfeld energy of (n, L); r from bisection on the inner branch.
            State torqueStart=measurementState;
            if(pairTorqueRelStart()) {
                const Vec3 rel0=measurementState.firstPosition-measurementState.secondPosition;
                const double r0=rel0.norm();
                const Vec3 rhat=rel0*(1.0/r0);
                const Vec3 vrel0=measurementState.firstVelocity-measurementState.secondVelocity;
                const Vec3 that=vrel0*(1.0/vrel0.norm());
                const double Lnom=elements.specificAngularMomentum*reducedMass;
                const double M=firstMass+secondMass, cc=c*c;
                const auto build=[&](double r) {
                    State s=measurementState;
                    const double p=Lnom/r;
                    s.firstPosition=rhat*(r*secondMass/M); s.secondPosition=rhat*(-r*firstMass/M);
                    s.firstVelocity=that*(p/std::sqrt(firstMass*firstMass+p*p/cc));
                    s.secondVelocity=that*(-p/std::sqrt(secondMass*secondMass+p*p/cc));
                    synchronizeCovariantDipoles(s);
                    return s; };
                const double alpha=pairCoulombStrength/(hbar*c);
                const double Lh=Lnom/hbar;
                const double nEff=alpha*c/std::sqrt(-2.0*elements.specificEnergy);
                const double den=nEff-Lh+std::sqrt(Lh*Lh-alpha*alpha);
                const double ES=reducedMass*cc*(1.0/std::sqrt(1.0+alpha*alpha/(den*den))-1.0);
                double lo=0.5*r0, hi=std::min(Lnom*Lnom/(reducedMass*pairCoulombStrength),2.0*r0);
                const bool bracket=conservedParticleEnergy(build(hi))<ES&&conservedParticleEnergy(build(lo))>ES;
                double r1=hi;
                if(bracket) {
                    for(int i=0;i<200;++i) { const double m=0.5*(lo+hi);
                        if(conservedParticleEnergy(build(m))>ES) lo=m; else hi=m; }
                    r1=0.5*(lo+hi);
                }
                torqueStart=build(r1);
                std::fprintf(stderr,"PAIR TORQUE794 relstart r0 %.12e r1 %.12e E0 %.15e E1 %.15e ES %.15e Enom %.15e n %.12f Ln %.12f bracket %d\n",
                    r0,r1,conservedParticleEnergy(measurementState),conservedParticleEnergy(torqueStart),ES,
                    reducedMass*elements.specificEnergy,nEff,Lh,bracket?1:0);
            }
            if(pairTorqueHeavyFlip()) {   // audit 809 (measurement only): reverse the heavier particle's spin
                if(firstMass>=secondMass) { torqueStart.firstDipole=torqueStart.firstDipole*(-1.0);
                    torqueStart.firstProperDipole=torqueStart.firstProperDipole*(-1.0); }
                else { torqueStart.secondDipole=torqueStart.secondDipole*(-1.0);
                    torqueStart.secondProperDipole=torqueStart.secondProperDipole*(-1.0); }
                synchronizeCovariantDipoles(torqueStart);
            }
            // Audit 838 (measurement only, CREM_PAIR_TORQUE_START_APO=1): start at the apocentre of the same Kepler orbit
            // (p = h^2 mu / k, e = p / r_p - 1, r_a = p / (1 - e), along -r^, relative speed h / r_a along -v^), centre of mass
            // at rest, spins unchanged.  Before the 835 shift.
            if(const char* apoText=std::getenv("CREM_PAIR_TORQUE_START_APO"); apoText&&std::atoi(apoText)!=0) {
                const Vec3 rel=torqueStart.firstPosition-torqueStart.secondPosition;
                const Vec3 vrel=torqueStart.firstVelocity-torqueStart.secondVelocity;
                const double rp=rel.norm(), h=cross(rel,vrel).norm(), M=firstMass+secondMass;
                const double p=h*h*reducedMass/pairCoulombStrength, e=p/rp-1.0, ra=p/(1.0-e), va=h/ra;
                const Vec3 rhat=rel*(1.0/rp), vhat=vrel*(1.0/vrel.norm());
                torqueStart.firstPosition=rhat*(-ra*secondMass/M); torqueStart.secondPosition=rhat*(ra*firstMass/M);
                torqueStart.firstVelocity=vhat*(-va*secondMass/M); torqueStart.secondVelocity=vhat*(va*firstMass/M);
                synchronizeCovariantDipoles(torqueStart);
                std::fprintf(stderr,"PAIR START838 apo rp %.12e ra %.12e e %.12f vp %.12e va %.12e\n",rp,ra,e,vrel.norm(),va);
            }
            // Audit 835 (measurement only, CREM_THOMAS_TULCZYJEW_START=lambda): the L_T start mapped to the Tulczyjew
            // centroid, x += lambda (S x v)/(2 m c^2), v += lambda (S x a)/(2 m c^2), a the Coulomb acceleration.
            // Audit 863: lambda = 1 by default with the O spin form (spinFormODefault); the variable overrides it.
            const char* startEnv863=std::getenv("CREM_THOMAS_TULCZYJEW_START");
            if(const char* startText=startEnv863?startEnv863:(spinFormODefault()?"1":nullptr)) {
                const double lambda=std::atof(startText);
                if(lambda!=0.0) {
                    // 835 correction: the measurement state carries only the lab dipole; the proper dipole is filled here
                    // (first runs read a zero proper dipole -> S = 0, a null shift).
                    synchronizeCovariantDipoles(torqueStart);
                    const Vec3 d=torqueStart.firstPosition-torqueStart.secondPosition;
                    const double dn=d.norm();
                    const Vec3 a1=d*(coulomb*firstCharge*secondCharge/(firstMass*dn*dn*dn));
                    const Vec3 a2=d*(-coulomb*firstCharge*secondCharge/(secondMass*dn*dn*dn));
                    // Audit 837 (measurement only, CREM_THOMAS_TULCZYJEW_START_MASK): letters x / v select the position / velocity
                    // part, 1 / 2 the particle; unset = "xv12" (the 835 shift).
                    const char* maskText=std::getenv("CREM_THOMAS_TULCZYJEW_START_MASK");
                    const std::string mask=maskText?maskText:"xv12";
                    const bool useX=mask.find('x')!=std::string::npos, useV=mask.find('v')!=std::string::npos;
                    // Audit 864 (measurement only, CREM_THOMAS_TULCZYJEW_START_ORDER=2; unset or 1 = the 835 shift): the shift
                    // exact in v/c, dx = f (S x v)/(m c^2), f = gamma/(gamma+1), and its time derivative
                    // dv = [f (S x a) + fdot (S x v) + f (Sdot x v)]/(m c^2), fdot = gamma^3 (v.a)/(c^2 (gamma+1)^2),
                    // a = relativisticAcceleration of q (E + v x B) in the partner charge's field (Coulomb E, B = v_o x E/c^2),
                    // Sdot = (q/m) S x B_eff (Thomas-BMT).  S^2 terms (spin forces, partner dipole field) left out.  All from
                    // the state before the shift.
                    const char* orderText864=std::getenv("CREM_THOMAS_TULCZYJEW_START_ORDER");
                    const bool order864=orderText864&&std::atoi(orderText864)==2;
                    const State pre864=torqueStart;
                    const auto shift=[&](Vec3& x,Vec3& v,const Vec3& properDipole,double g,double m,const Vec3& a,char who) {
                        if(!(std::abs(g)>0.0)) return;
                        if(mask.find(who)==std::string::npos) return;
                        const Vec3 S=properDipole*(1.0/g);
                        Vec3 dx=useX?cross(S,v)*(lambda/(2.0*m*c*c)):Vec3{}, dv=useV?cross(S,a)*(lambda/(2.0*m*c*c)):Vec3{};
                        if(order864) {
                            const bool one=who=='1';
                            const Vec3 x0=one?pre864.firstPosition:pre864.secondPosition, v0=one?pre864.firstVelocity:pre864.secondVelocity;
                            const Vec3 xo=one?pre864.secondPosition:pre864.firstPosition, vo=one?pre864.secondVelocity:pre864.firstVelocity;
                            const double q=one?firstCharge:secondCharge, qo=one?secondCharge:firstCharge;
                            const double gf=one?firstGFactor:secondGFactor;
                            const Vec3 S0=(one?pre864.firstProperDipole:pre864.secondProperDipole)*(1.0/g);
                            const Vec3 rr=x0-xo; const double rn=rr.norm();
                            ElectromagneticField fld; fld.electric=rr*(coulomb*qo/(rn*rn*rn)); fld.magnetic=cross(vo,fld.electric)*(1.0/(c*c));
                            const Vec3 acc=relativisticAcceleration(v0,lorentzForce(q,v0,fld),m);
                            const double gm=gamma(v0), f=gm/(gm+1.0), fdot=gm*gm*gm*dot(v0,acc)/(c*c*(gm+1.0)*(gm+1.0));
                            const Vec3 Sdot=cross(S0,thomasBmtEffectiveField(v0,fld,gf))*(q/m);
                            const Vec3 dx1=dx, dv1=dv;
                            dx=useX?cross(S0,v0)*(lambda*f/(m*c*c)):Vec3{};
                            dv=useV?(cross(S0,acc)*f+cross(S0,v0)*fdot+cross(Sdot,v0)*f)*(lambda/(m*c*c)):Vec3{};
                            std::fprintf(stderr,"PAIR START864 order 2 who %c gamma-1 %.6e relx %.9e relv %.9e (gamma-1)/(gamma+1) %.9e fdotTerm %.6e precTerm %.6e |dx| %.9e |dv| %.9e\n",
                                who,gm-1.0,dx1.norm()>0.0?dx.norm()/dx1.norm()-1.0:0.0,dv1.norm()>0.0?dv.norm()/dv1.norm()-1.0:0.0,
                                (gm-1.0)/(gm+1.0),(cross(S0,v0)*fdot).norm()/std::max(1e-300,(cross(S0,acc)*f).norm()),
                                (cross(Sdot,v0)*f).norm()/std::max(1e-300,(cross(S0,acc)*f).norm()),dx.norm(),dv.norm());
                        }
                        x=x+dx; v=v+dv;
                        std::fprintf(stderr,"PAIR START835 lambda %.6g dx %.6e %.6e %.6e dv %.6e %.6e %.6e\n",lambda,dx.x,dx.y,dx.z,dv.x,dv.y,dv.z);
                    };
                    shift(torqueStart.firstPosition,torqueStart.firstVelocity,torqueStart.firstProperDipole,
                          firstGyromagneticRatioOf(),firstMass,a1,'1');
                    shift(torqueStart.secondPosition,torqueStart.secondVelocity,torqueStart.secondProperDipole,
                          secondGyromagneticRatioOf(),secondMass,a2,'2');
                    synchronizeCovariantDipoles(torqueStart);
                }
            }
            const Vec3 field=gExternalMagneticField;
            if(secularNodesDiagnostic()) {   // audit 801 (print only)
                gExternalMagneticField=Vec3{};
                for(int rel=0;rel<3;++rel) {   // audit 802: S (Sommerfeld orbit) after K and R
                    gSecularNodeVariant=rel;
                    const OrbitAveragedBmtAngularVelocities a=orbitAveragedBmtAngularVelocities(semi,L0,firstDipole,secondDipole,
                        reducedMass,zeroPointPhase,periapsisDirection);
                    gSecularNodeVariant=0;
                    std::fprintf(stderr,"PAIR SEC801 %s valid %d",rel==2?"S":(rel?"R":"K"),a.valid?1:0);
                    vec("first",a.first); vec("second",a.second);
                    std::fprintf(stderr," nodes %d\n",a.phaseNodes);
                }
                gExternalMagneticField=field;
            }
            for(int zeroed=0;zeroed<2;++zeroed) {
                if(zeroed) gExternalMagneticField=Vec3{};
                const SecularSpinOrbitAdvance sec=advanceCoupledSecularSpinOrbit(
                    SecularSpinOrbitState{L0,firstDipole,secondDipole,zeroPointPhase,periapsisDirection},
                    semi,reducedMass,dt);
                if(sec.completed) report(zeroed?"secB0":"sec",dt,sec.state.orbitalAngularMomentum,
                    sec.state.firstDipole,sec.state.secondDipole);
                SimulationOptions torqueOptions;
                torqueOptions.collectFrames=false;
                torqueOptions.observationTime=dt;
                torqueOptions.radiatedEnergyBookkeeping=false;
                // Audit 799 (print only, CREM_PAIR_TORQUE_PASS): periapsis count and the spin at every apoapsis.
                const char* passTag=zeroed?"mechB0":"mech";
                // Audit 804: hysteresis -- a crossing counts only when the sign of r.v differs from the last ACCEPTED crossing and at least
                // 0.1 period has passed since it; a sign flip back sooner (e.g. on the last step of a window ending at a circular orbit's
                // periapsis, audit 803) is ignored.
                double prevRv=0.0, prevT=0.0, lastCross=-1.0e300; bool havePrev=false, acceptedNegative=false; int nApo=0;
                std::vector<double> periTimes;
                Vec3 rHist[3]; double tHist[3]={0.0,0.0,0.0}; int nHist=0;   // audit 808: last three steps (CREM_PAIR_TORQUE_APSE)
                if(pairTorquePass()) torqueOptions.stepReady=[&](const State& x) {
                    const Vec3 r=x.firstPosition-x.secondPosition, v=x.firstVelocity-x.secondVelocity;
                    const double rv=dot(r,v), t=x.time-torqueStart.time;
                    if(pairTorqueApse()) { rHist[0]=rHist[1]; rHist[1]=rHist[2]; rHist[2]=r;
                        tHist[0]=tHist[1]; tHist[1]=tHist[2]; tHist[2]=t; ++nHist; }
                    if(!havePrev) acceptedNegative=rv<0.0;
                    if(havePrev&&(prevRv<0.0)!=(rv<0.0)&&(rv<0.0)!=acceptedNegative) {
                        const double tc=prevT+(t-prevT)*prevRv/(prevRv-rv);
                        if(tc-lastCross<0.1*period) { prevRv=rv; prevT=t; return; }
                        lastCross=tc; acceptedNegative=rv<0.0;
                        if(prevRv<0.0) periTimes.push_back(tc);
                        else {
                            ++nApo;
                            std::fprintf(stderr,"PAIR TORQUE799 %s apo %d t %.12e",passTag,nApo,tc);
                            vec("L",unit(cross(r,v))); vec("s2",unit(x.secondDipole)*(st.s2*n2));
                            std::fprintf(stderr,"\n");
                            if(pairTorqueApse()&&nHist>=3) {
                                std::fprintf(stderr,"PAIR APSE808 %s apo %d tc %.17e",passTag,nApo,tc);
                                for(int q=0;q<3;++q) std::fprintf(stderr," t%d %.17e r%d %.17e %.17e %.17e",q,tHist[q],q,
                                    rHist[q].x,rHist[q].y,rHist[q].z);
                                std::fprintf(stderr,"\n");
                            }
                        }
                    }
                    prevRv=rv; prevT=t; havePrev=true;
                };
                gBmtLightGOverride=pairTorqueBmtG();   // audit 808: 0 unless CREM_PAIR_TORQUE_BMT_G
                gMeasurementConservativeForce=pairTorqueConservative();   // audit 814: false unless CREM_PAIR_TORQUE_CONSERVATIVE
                gPairTorqueMeasurementActive=true;   // audit 846: CREM_RETARDED_SPIN_ZDC acts only inside this measurement
                if(gMeasurementConservativeForce) {
                    const State& z=torqueStart;
                    std::fprintf(stderr,"PAIR CONS814 %s start t %.17e m1 %.17e m2 %.17e K %.17e kq1q2 %.17e c %.17e dt %.17e period %.17e",
                        passTag,z.time,firstMass,secondMass,pairCoulombStrength,coulomb*pairChargeProduct,c,dt,period);
                    for(const Vec3* v: {&z.firstPosition,&z.secondPosition,&z.firstVelocity,&z.secondVelocity})
                        std::fprintf(stderr," %.17e %.17e %.17e",v->x,v->y,v->z);
                    std::fprintf(stderr,"\n");
                }
                const MechanicalTrajectoryResult mech=runMechanicalTrajectory(
                    torqueStart,dt,std::min(nuclearCutoff,0.5*collapseStopRadius()),torqueOptions,
                    ChargeRadiationReactionModel::disabled);
                gBmtLightGOverride=0.0;
                gMeasurementConservativeForce=false;
                gPairTorqueMeasurementActive=false;
                const State& x=mech.finalState;
                report(zeroed?"mechB0":"mech",mech.elapsedTime,
                    cross(x.firstPosition-x.secondPosition,x.firstVelocity-x.secondVelocity)*reducedMass,
                    x.firstDipole,x.secondDipole);
                if(pairTorquePass()) {
                    std::fprintf(stderr,"PAIR TORQUE799 %s sum period %.12e peri %zu",passTag,period,periTimes.size());
                    for(const double tp: periTimes) std::fprintf(stderr," %.12e",tp);
                    std::fprintf(stderr," apo %d\n",nApo);
                }
                gExternalMagneticField=field;
            }
            // Audit 792 (print only): the field-zeroed mechanical run again, in pieces of k periods.
            if(pairTorqueChunkOrbits()>0) {
                const int k=pairTorqueChunkOrbits(), pieces=pairTorqueOrbits()/k;
                gExternalMagneticField=Vec3{};
                SimulationOptions chunkOptions;
                chunkOptions.collectFrames=false;
                chunkOptions.radiatedEnergyBookkeeping=false;
                State x=torqueStart;
                double elapsed=0.0;
                for(int c=1;c<=pieces;++c) {
                    const MechanicalTrajectoryResult piece=runMechanicalTrajectory(
                        x,x.time+period*k,std::min(nuclearCutoff,0.5*collapseStopRadius()),chunkOptions,
                        ChargeRadiationReactionModel::disabled);   // absolute end time (s.time < observationTime)
                    x=piece.finalState; elapsed=x.time-torqueStart.time;
                    const Vec3 r=x.firstPosition-x.secondPosition, v=x.firstVelocity-x.secondVelocity;
                    const Vec3 h=cross(r,v);
                    const Vec3 A=cross(v,h)-r*(attractionParameter/r.norm());
                    std::fprintf(stderr,"PAIR TORQUE792 c %d t %.9e minsep %.9e Ln %.12f eps %.12e e %.12f",c,elapsed,
                        piece.minimumSeparation,h.norm()*reducedMass/hbar,0.5*v.squaredNorm()-attractionParameter/r.norm(),
                        A.norm()/attractionParameter);
                    vec("L",unit(h)); vec("s1",unit(x.firstDipole)*(st.s1*n1)); vec("s2",unit(x.secondDipole)*(st.s2*n2)); vec("A",unit(A));
                    if(pairTorqueEnergy()) std::fprintf(stderr," E %.15e Ec %.15e",conservedParticleEnergy(x),conservativeParticleEnergy(x));
                    std::fprintf(stderr,"\n");
                }
                gExternalMagneticField=field;
            }
        }
        // Stop the orbit-averaged phase when EITHER of two independent
        // physical validity limits is reached, whichever comes first.
        //
        // (a) periapsis <= comptonBarrierRadius: the point-particle model-
        // validity limit ("where classical point-particle electrodynamics
        // stops applying"), independent of orbit shape -- also the Collision
        // boundary experiments 3/4/5 already declare (898dc95, 340b67b), so
        // "collapsed" means the same separation everywhere in the model.
        //
        // (b) period/lightCrossingTime <= minimumPeriodToLightCrossingRatio:
        // the Darwin/retardation-approximation validity limit UNDERLYING the
        // energy signal itself (conservativeParticleEnergy inside
        // regularizedPeriod's own turning points, and orbitalRadiatedEnergy
        // via the far-zone flux quadrature) -- and, unlike (a), NOT a fixed
        // radius: it is set by how fast the orbit's own geometry changes
        // relative to the light-crossing time at periapsis, which depends on
        // L (specific angular momentum), not on r alone.  A fixed stopping
        // radius cannot capture this: measured directly (N=100 at a fixed
        // periapsis<=comptonBarrierRadius stopping rule, i.e. condition (a)
        // alone) every one of 23 genuine NumericalFailures had this ratio
        // between 37.8 and 71.6 at the point of failure, and roughly half of
        // them (periapsis 204-676 fm) were still well ABOVE
        // comptonBarrierRadius when that happened -- low-L (more radial)
        // orbits reach the ratio limit at a LARGER periapsis than high-L
        // ones, so condition (a) alone let them run straight into it.
        // minimumPeriodToLightCrossingRatio=150 keeps a factor ~2 safety
        // margin over the observed failure range's own upper end.
        const double periapsisSeparation=(measurementState.firstPosition
            -measurementState.secondPosition).norm();
        const double lightCrossingTime=periapsisSeparation/c;
        const double periodToLightCrossingRatio=(lightCrossingTime>0.0)
            ?period/lightCrossingTime:std::numeric_limits<double>::infinity();
        // CREM_RETARDATION_LIMIT: lower this numerical safety margin so the
        // cascade can be followed past where it normally stops.  It exists
        // for one measurement -- the first passage of L through contact,
        // which happens ONE photon after the default stop -- and anything
        // run below 150 is outside the declared domain: the retarded-field
        // reconstruction is not validated there, and the pair ends up inside
        // the Compton barrier, where classical point-particle
        // electrodynamics does not apply at all.  Results from it are probes
        // of the model's own bookkeeping, never physical claims.
        // CREM_ACTION_TRACE, second line (audit 132): the estimator's OWN
        // period/light-crossing ratio next to the circular Kepler estimate
        // 2 pi n / alpha that section 131f compared it with, plus the
        // dipole-aware periapsis the barrier test reads.  131f attributed
        // the gap between the two ratios to the regularized period and the
        // true periapsis without measuring it; this line is that
        // measurement.
        if(std::getenv("CREM_ACTION_TRACE")) {
            const double binding=-elements.specificEnergy*reducedMass;
            const double groundBinding=
                -groundStateSpecificEnergy()*reducedMass;
            const double level=binding>0.0
                ?std::sqrt(groundBinding/binding):0.0;
            const double fineStructure=pairCoulombStrength/(hbar*c);
            std::fprintf(stderr,
                "MARGIN checkpoint=%d n=%.9f ratio=%.6f kepler_ratio=%.6f"
                " over=%.6f periapsis_over_rstar=%.6f"
                " separation_over_rstar=%.6f period=%.9e\n",
                checkpoint,level,periodToLightCrossingRatio,
                2.0*pi*level/fineStructure,
                periodToLightCrossingRatio>0.0
                    ?(2.0*pi*level/fineStructure)/periodToLightCrossingRatio
                    :0.0,
                periapsis/comptonBarrierRadius,
                periapsisSeparation/comptonBarrierRadius,period);
        }
        const double minimumPeriodToLightCrossingRatio=
            std::getenv("CREM_RETARDATION_LIMIT")
            ?std::atof(std::getenv("CREM_RETARDATION_LIMIT")):150.0;
        // THIRD stopping condition, only under --ground-state-floor: the
        // pair has settled on n=1 and, with emission gated there, nothing
        // further can happen to it dynamically.  Annihilation is retied from
        // the Compton barrier to this point.
        //
        // The retie changes WHERE the pair annihilates, not the nature of
        // the event: this model has never had an annihilation RATE.  Both
        // with and without the floor the pair annihilates deterministically
        // on arrival, so nothing is being smuggled in by stopping somewhere
        // else.  What the model does NOT and cannot supply is the
        // annihilation lifetime itself -- a classical Kepler orbit with
        // L != 0 never reaches r = 0, and with the floor engaged the orbit
        // is frozen, so there is no contact channel left to derive one from.
        // The reported lifetime under this flag is therefore the CASCADE
        // time to the ground state, which the model does compute, and not
        // the annihilation lifetime, which it does not.
        const bool settledOnGroundState=gGroundStateEmissionFloor
            &&elements.specificEnergy
                <=groundStateSpecificEnergy()*(1.0-1.0e-9);
        // Before the stopping rule proper: a pair that is ALREADY settled
        // when nothing has elapsed yet was prepared below the floor, and has
        // no cascade to report.  Reported as an observation limit with its
        // own flag rather than as a 0 ps collapse -- see
        // preparedBelowGroundState for what the zeros did to the estimator.
        if(settledOnGroundState&&!(simulatedTimeTotal>0.0)) {
            result.calibrationOutcome=SimulationOutcome::ObservationLimit;
            result.calibrationSeconds=0.0;
            result.calibrationSecondsLab=0.0;
            result.preparedBelowGroundState=true;
            return result;
        }
        // First passage of L through each contact threshold, recorded before
        // the stopping rule so a trajectory that trips both in the same
        // checkpoint still reports the crossing.  Granularity is one
        // checkpoint, which near the end is ~0.008 ps against a ~200 ps
        // trajectory.
        {
            const double angularMomentumNow=
                elements.specificAngularMomentum*reducedMass;
            const auto recordPassage=[&](double contactRadius,double& field) {
                if(std::isfinite(field)) return;
                const double contactAngularMomentum=std::sqrt(std::max(0.0,
                    reducedMass*pairCoulombStrength*contactRadius));
                if(angularMomentumNow<=contactAngularMomentum)
                    field=labFrameTimeTotal;
            };
            recordPassage(comptonBarrierRadius,
                          result.contactPassageAtBarrierSeconds);
            recordPassage(classicalElectronRadius,
                          result.contactPassageAtElectronRadiusSeconds);
        }
        // FINAL EMISSION STATE (audit 308).  A photon carries hbar along its
        // direction, so after emission |L'| >= |L - hbar|, and the ceiling
        // admits it only if |L'| < L_circ(E) = n hbar (audit 296b).  Once
        // |L/hbar - 1| >= n no direction and no energy pass, i.e. the
        // stochastic channel can emit nothing more -- the model's own final
        // state, reached without importing any floor.
        //
        // The run used to continue here on the one-orbit credit alone
        // (CREDIT THE MEASURED ORBIT ITSELF, below), whose duration is set by
        // maximumJumpParameter and which needs ~21000 checkpoints against
        // maxCheckpoints = 4000 (audits 296-299, 304d).  That contradicts the
        // stochastic model's own premise that all radiation leaves as photons,
        // so the run now ends here, the way the ground-state floor ends it.
        // As with the floor, the reported lifetime is the CASCADE time to
        // this state and NOT an annihilation lifetime, which the model does
        // not supply.  CREM_CRAWL_AFTER_CLOSURE=1 restores the old behaviour.
        // A state that is already closed when nothing has elapsed yet is not
        // stopped here (it has no cascade to report); none of the shipped
        // preparations produces one.
        static const bool crawlAfterClosure=
            std::getenv("CREM_CRAWL_AFTER_CLOSURE")!=nullptr;
        static const bool closeBelowHbar=
            std::getenv("CREM_CLOSE_BELOW_HBAR")!=nullptr;
        const bool emissionChannelClosedRaw=[&]{
            if(crawlAfterClosure||!(simulatedTimeTotal>0.0)) return false;
            // The condition is derived for a photon that carries hbar
            // (selectEnergyAgainstSpin); under CREM_NO_SPIN_MAGNITUDE the
            // photon takes the classical k(e) magnitude instead, emission
            // stays possible and this is not its final state (audit 309).
            if(std::getenv("CREM_NO_SPIN_MAGNITUDE")) return false;
            if(activeReactionModel
               !=ChargeRadiationReactionModel::stochasticElectricDipole)
                return false;
            if(!(elements.specificEnergy<0.0)) return false;
            const double level=std::sqrt(groundStateSpecificEnergy()
                /elements.specificEnergy);
            const double angular=elements.specificAngularMomentum
                *reducedMass/hbar;
            // Audit 1411: with a static field the 2S state keeps the Stark
            // channel (rule S), so it is not final.
            if(gExternalElectricField.squaredNorm()>0.0
               &&starkQuenchRate(level,angular,firstDipole,secondDipole).rate>0.0)
                return false;
            // CREM_CLOSE_BELOW_HBAR (audit 346, test): Delta l = -1 from
            // |L| < hbar has no QM counterpart (E1 from l = 0 is Delta l = +1
            // only), and reflecting L to hbar - |L| is what builds the
            // contact-less circle of audit 345.  Under the switch such a
            // state is final; the photon draw below refuses it as well.
            if(actionPhotonRule()) {
                // Under the wave lock the state is judged at the rung the
                // lock carries it to (audit 424): n = 1.7 is not final, it
                // is on its way to n = 2.
                const double rung=waveLockRung(level);
                // No whole quantum left (n < 2 up to the tolerance): final.
                // Otherwise the smallest step (k = 1) lands on n' = n - 1,
                // which must hold L' (Delta l rule).
                if(actionStepQuanta(rung,1.0)<1.0) return true;
                // ... and L at its Langer rung (audit 453).
                const double angularRung=waveLockAngularRung(angular);
                const double angularAfter=
                    axialPhotonSpinSign(angularRung*hbar)<0.0
                        ?angularRung+1.0:std::abs(angularRung-1.0);
                return angularAfter>rung-1.0+1.0e-12;
            }
            if(closeBelowHbar&&angular<1.0) return true;
            // Under CREM_DL_PLUS_BELOW_HBAR a state below hbar emits with
            // L' = L + hbar, which needs a lower orbit holding L + hbar:
            // closed once L/hbar + 1 >= n (at n = 1 for every L < hbar).
            if(axialPhotonSpinSign(angular*hbar)<0.0)
                return angular+1.0>=level;
            return std::abs(angular-1.0)>=level;
        }();
        // Hold mode (audit 351): a closed state keeps evolving, emission off.
        if(emissionChannelClosedRaw&&holdAfterClosure>0.0
           &&holdClosureTime<0.0)
            holdClosureTime=simulatedTimeTotal;
        holdingAfterClosure=holdClosureTime>=0.0
            &&simulatedTimeTotal<holdClosureTime+holdAfterClosure;
        if(holdingAfterClosure&&elements.specificEnergy<0.0)
            std::printf("CREM_HOLD %.9e %.9e %.9e %.9e\n",
                simulatedTimeTotal-holdClosureTime,
                elements.specificAngularMomentum*reducedMass/hbar,
                std::sqrt(groundStateSpecificEnergy()
                    /elements.specificEnergy),
                contactTwoPhotonWeight(firstDipole,secondDipole));
        const bool emissionChannelClosed=emissionChannelClosedRaw
            &&!holdingAfterClosure;
        // CREM_STOP_BELOW_SURVIVAL=<S> (audit 381, measurement only, off by
        // default): end the trajectory once the integrated annihilation
        // survival is below S -- a decay has then almost surely happened, and
        // a long-lived state (3s: ~600 ns radiative in the model) need not be
        // integrated to its photon.  The final Gamma is that of the state the
        // pair is in, so a draw past the stop continues at the right rate.
        static const double stopBelowSurvival=
            std::getenv("CREM_STOP_BELOW_SURVIVAL")
            ?std::atof(std::getenv("CREM_STOP_BELOW_SURVIVAL")):0.0;
        const bool survivalStop=stopBelowSurvival>0.0
            &&annihilationRateHeld>=0.0
            &&annihilationSurvival<stopBelowSurvival;
        if(periapsis<=collapseStopRadius()   // audit 681
           ||periodToLightCrossingRatio<=minimumPeriodToLightCrossingRatio
           ||settledOnGroundState
           ||emissionChannelClosed
           ||survivalStop) {
            // CREM_ENERGY_SPLIT: how the radiated energy divides between the
            // photons and the continuous credit.  The stochastic branch has
            // TWO channels, which is easy to miss: besides the photon recoils,
            // the block above credits the measured orbit's own radiated energy
            // straight into the elements, and books it into radiatedEnergyTotal
            // beside them.  So the photon sum is NOT the whole radiated
            // energy, and this prints both.
            //
            // Measured, para on seed 42: photons carry 100.00% of it with the
            // ground-state floor and 99.982% without, so the continuous
            // channel is real but between 0.002% and 0.018% -- accounted for,
            // not leaking.  Control: --radiation-reaction individual reports
            // 0 photons and a 0.0000% photon share, which is what says the
            // instrument measures the split rather than assuming it.
            if(std::getenv("CREM_ENERGY_SPLIT"))
                std::printf("CREM_SPLIT %.9e %.9e %lld %.9e\n",
                            radiatedEnergyTotal,
                            result.quantizedEmittedEnergyJoules,
                            result.emittedPhotonCount,simulatedTimeTotal);
            result.lifetimeSeconds=simulatedTimeTotal;
            result.meanRadiatedPowerWatts=simulatedTimeTotal>0.0
                ?radiatedEnergyTotal/simulatedTimeTotal
                :std::numeric_limits<double>::quiet_NaN();
            result.lifetimeSecondsLab=labFrameTimeTotal;
            result.centreOfMassVelocityAtStop=centreOfMassVelocity;
            result.meanRadiatedPowerWattsLab=labFrameTimeTotal>0.0
                ?radiatedEnergyTotal/labFrameTimeTotal
                :std::numeric_limits<double>::quiet_NaN();
            result.calibrationOutcome=SimulationOutcome::ReachedCutoff;
            result.calibrationSeconds=simulatedTimeTotal;
            result.calibrationSecondsLab=labFrameTimeTotal;
            // Order matters and matches the condition above: the barrier is
            // tested first, so a trajectory that trips both is attributed to
            // it rather than to the numerical margin.
            result.stopCause=periapsis<=collapseStopRadius()
                ?CollapseStopCause::ComptonBarrier
                :(periodToLightCrossingRatio
                      <=minimumPeriodToLightCrossingRatio
                  ?CollapseStopCause::RetardationLimit
                  :(settledOnGroundState
                    ?CollapseStopCause::GroundStateFloor
                    :(emissionChannelClosed
                      ?CollapseStopCause::EmissionChannelClosed
                      :CollapseStopCause::SurvivalThreshold)));
            result.terminalPeriapsisOverBarrier=
                periapsis/collapseStopRadius();
            if(activeReactionModel
               ==ChargeRadiationReactionModel::stochasticElectricDipole
               &&annihilationRateHeld>=0.0) {
                integrateAnnihilationTo(simulatedTimeTotal);
                const double finalRate=currentAnnihilationRate();
                result.annihilationSurvivalAtStop=annihilationSurvival;
                result.annihilationRateAtStop=finalRate;
                result.annihilationTwoPhotonWeightAtStop=
                    contactTwoPhotonWeight(firstDipole,secondDipole);
                result.annihilationContactDensityAtStop=contactDensityNow();
                result.firstDipoleAtStop=firstDipole;
                result.secondDipoleAtStop=secondDipole;
                result.annihilationMeanLifetimeSeconds=
                    annihilationMeanAccumulated+(finalRate>0.0
                        ?annihilationSurvival/finalRate
                        :std::numeric_limits<double>::infinity());
            }
            result.terminalPeriodToLightCrossing=periodToLightCrossingRatio;
            // Annihilation from the state the trajectory actually reached,
            // rather than from a pair at rest.  What is left to share is the
            // invariant W = (m1+m2)c^2 + mu*epsilon, below the rest-mass sum
            // by the binding this orbit accumulated on its way down.
            result.terminalSemiMajorAxis=
                -attractionParameter/(2.0*elements.specificEnergy);
            result.terminalAngularMomentum=
                elements.specificAngularMomentum*reducedMass/hbar;
            {
                const double terminalA=
                    -attractionParameter/(2.0*elements.specificEnergy);
                result.terminalKeplerConsistency=
                    (terminalA>0.0&&attractionParameter>0.0)
                    ?elements.specificAngularMomentum
                        *elements.specificAngularMomentum
                        /(attractionParameter*terminalA)
                    :std::numeric_limits<double>::quiet_NaN();
            }
            result.terminalBindingEnergy=
                reducedMass*std::abs(elements.specificEnergy);
            // DIPOLE-DIPOLE, which the Kepler element does not carry.
            //
            // elements.specificEnergy is an OSCULATING KEPLER element, not a
            // general energy: eight places read it as a = -K/(2 eps),
            // e^2 = 1 + 2 eps l^2/K^2 and the period.  Folding a 1/r^3 term
            // into it would feed every one of those a quantity they were not
            // derived for, and the damage would peak exactly here, at the
            // terminal radius, where the dipole sector is 56% of Coulomb.
            // So it stays a Kepler element and the dipole energy is added
            // where it physically belongs instead: to the invariant the
            // final-state photons actually share.
            //
            // Nothing about the DYNAMICS is being corrected -- the
            // trajectory already feels this force (mutualForces carries
            // regularizedDipoleForce) and the mechanical ledger already
            // carries the energy (conservativeParticleEnergy adds
            // dipolePotential).  Only the secular bookkeeping's energy LABEL
            // omitted it.
            //
            // WHAT THIS DOES AND DOES NOT DO.  An earlier version of this
            // comment claimed the term makes W channel-dependent, since the
            // angular factor changes sign between aligned and anti-aligned
            // moments and that alignment is what separates para from ortho
            // here.  That is wrong, and the reason is worth keeping.
            //
            // What is averaged is the orientation of the RIGID pair relative
            // to L, at FIXED mutual angle cos = mu1^.mu2^.  That angle is
            // what separates the channels and is not averaged over; the
            // identity below was checked separately at cos = -0.9, -0.4, 0,
            // +0.4 and +0.9, so the vanishing happens INSIDE each class.
            //
            // DOES THE MUTUAL ANGLE HOLD?  For ortho yes, exactly.  For para
            // no, and the correction matters here because the averaging above
            // is stated at FIXED mutual angle.
            //
            // An earlier version of this comment claimed the angle survives
            // the dynamics for both, quoting cos runs of 0.885 -> 0.893,
            // 0.552 -> 0.552 and -0.765 -> -0.765 with "the largest excursion
            // seen being 0.15".  Re-measured with CREM_DEBUG_CHANNEL those
            // numbers do not reproduce: the same 0.552 seed now runs
            // 0.552 -> 0.373, and starting from an exactly aligned para pair
            // the angle reaches 0.42, 0.10 and even -0.12, an excursion of
            // 1.12.  Para crossed the 0.5 classification threshold in 5 of 11
            // trajectories.  Ortho, by contrast, holds cos = -1 to 1e-14 over
            // the whole inspiral.
            //
            // The mechanism, measured rather than argued (CREM_DEBUG_ALIGN,
            // CREM_DEBUG_FIELDSYM).  Transport gives
            //
            //     d(mu1.mu2)/dt = (omega1 - omega2) . (mu1 x mu2),
            //
            // so BOTH collinear states are fixed points and what separates
            // them is stability, i.e. whether omega1 - omega2 vanishes.  It
            // does for ortho and does not for para, because the two particles
            // do not see the same field:
            //
            //     para    |B1|=1.357  |B2|=2.200  ratio 0.617   p1.p2 = -1
            //     ortho   |B1|=2.200  |B2|=2.200  ratio 1       p1.p2 = +1
            //
            // The electric fields are equal in both; the whole asymmetry is
            // magnetic, and it TRACKS the motional electric dipole, whose
            // parity is forced: p = gamma (v x mu)/c^2 is odd in v and even
            // in mu, so with v2 = -v1 the ortho pair (mu2 = -mu1) has
            // p2 = +p1 and stays symmetric while the para pair (mu2 = +mu1)
            // has p2 = -p1 and does not.
            //
            // Tracking is not causing, and an earlier version of this comment
            // said "is broken by its own motional dipole", which audit 90a
            // measured and disproved.  p and the partner's dipole FIELD are
            // two properties of the same moment, so they move together
            // whatever drives the angle.  Removing the partner's dipole field
            // alone, with every moment left in place, drops |w1-w2| by three
            // orders at the Compton end and thirteen at a_pair and beyond
            // (2.7582e+11 to 2.9341e+02 at a_pair).  The singlet is broken by
            // the partner's magnetic dipole field -- which is exactly the
            // interaction Wigner-Eckart forbids from mixing singlet with
            // triplet, since two spin-1/2 have no S'=2 (audit 18a).  That is
            // what makes it a defect and not a missing correction.
            //
            // Consequently omega1 - omega2 is 60% of omega1 for para at
            // --level 1 and identically zero for ortho, the para figure
            // scaling as 1/n across levels 1/2/3 (0.602, 0.270, 0.174) the
            // way the partner-dipole-to-motional field ratio does -- so it
            // grows toward the terminal radius, which is where this term is
            // being used.  d(cos)/dt tracks |mu1 x mu2| linearly, as the
            // identity requires (-4.0e9 at 0.020, -8.0e9 at 0.040).
            //
            // DOES THIS INVALIDATE THE AZIMUTH AVERAGE BELOW?  No, and the
            // question is worth closing explicitly because the drift above
            // makes it look as though it should.
            //
            // The average holds the moments fixed while the SEPARATION sweeps
            // one azimuth.  It is evaluated instantaneously, from the
            // transported terminal moments -- para reaches it carrying
            // cos = 0.42, not the +1 it started with -- so what it needs is
            // not a mutual angle constant over the collapse, only a
            // precession slow against ONE ORBIT.  Measured at the terminal
            // radius, which is both where the term is used and the worst case
            // (the precession rate rises toward periapsis faster than the
            // orbital rate does), via CREM_DEBUG_AZIMUTH:
            //
            //     w_orb ~ 1e18 rad/s, w_prec ~ 2-3.5e15, ratio 1e-3 to 3e-3,
            //     i.e. the moments turn 0.007-0.020 rad per orbit.
            //
            // Two orders of margin.  Taking the 0.02 rad worst case as a
            // bound on the relative error of U_dip, and U_dip/W ~ 6e-8 with
            // U_dip ~ 1e-20 J against W ~ 1022 keV, the cost to the photon
            // energies is ~1e-9 relative -- six orders below the ~0.15% line
            // broadening this sector is credited with just above.  The drift
            // is real physics that the average correctly consumes, not an
            // error in it.
            //
            // WHY THEY DO NOT ALIGN, corrected.  An earlier version argued
            // that B_BMT is dominated by the motional v x E/c^2, which lies
            // along L, so precession conserves mu.L.  That holds only at
            // large separation: the partner's own dipole field is 0.25 of
            // the motional one at a_Ps, equals it at 6630 fm, and is 5.07x
            // it at the terminal radius -- so exactly where this term
            // matters, the precession is about the partner's field, not
            // about L.  The argument failed where it was needed.
            //
            // Nor is "there is no time" the answer: the dipole precession
            // period at a_Ps is 45.6 ps against a collapse of about 133 ps,
            // some three full turns.
            //
            // Nor is "there is nothing to lose energy to" the answer, which
            // is what an earlier pass at this comment said.  The channel
            // EXISTS: M1 enters the quantum beside E1 and E2 (see
            // quantizedPower in crem_trajectory.hpp), and integrated over
            // the collapse it carries 3.98 eV against 3777 eV of E1 -- a
            // share of 1.05e-3, small but not zero.
            //
            // What settles it is the INTEGRATED rotation.  The M1 reaction
            // torque, the same one the integrator applies as
            // mu += gamma*T*dt, turns the moment at 0.85 rad/s at a_Ps and
            // at 1.0e16 rad/s at the terminal radius -- 2.1e-12 and 1.2e-3
            // of the BMT precession rate respectively, so at the bottom it
            // is emphatically not weak, and the alignment time there,
            // 9.9e-17 s, is fourteen orders below the collapse.  But the
            // pair does not LIVE there.  And the accumulation is not even
            // secular: the torque points along mu x m'''_total, and
            // m'''_total turns with the orbit, so successive parts of a
            // period cancel and what survives is an OSCILLATION of amplitude
            // ~Omega_reaction/omega_orb, not a drift ~Omega_reaction*t.
            //
            // Measured directly, which is the only way to see that: a
            // stochastic run and a disabled run from the same seed differ
            // ONLY by this torque (until a photon fires the trajectories are
            // bit-identical), so |d(mu-hat)| between them isolates it.  At
            // a_Ps/200, over 1/2/4/8/16 orbits: 2.16, 2.14, 2.17, 1.84,
            // 2.72e-6 -- bounded, no linear trend across a sixteenfold span.
            // At a_Ps/50: 3.02e-9 at two orbits, 2.77e-9 at eight.
            //
            // So the omitted reorientation is ~Omega_reaction/omega_orb:
            // 4e-17 rad at a_Ps, 2e-6 at a_Ps/200, and at worst ~6e-5 rad
            // (0.003 degrees) at the terminal radius.  An earlier pass here
            // reported 2.33e-2 rad (1.33 degrees) from integrating
            // Omega_reaction dt over the inspiral; that integral sums the
            // MAGNITUDE of the instantaneous rate and so presumes the drift
            // the measurement above rules out.  It is withdrawn.
            //
            // (This supersedes the 1.14e-44 ratio recorded in the README's
            // Sonda 6, which evaluated the torque on an unfilled history and
            // is wrong by some thirty-two orders of magnitude.  It also
            // supersedes an earlier 0.30 degrees written here, which was one
            // unrepresentative orientation rather than an average.)
            //
            // THE GAP, taken apart, and since closed.  The quantized mode
            // used to gate two things at one flag: the reaction torque and
            // the dipoleConstraintEnergy drain.  Only the first was a real
            // omission, and electrodynamics.hpp now splits the two -- the
            // drain stays off (the photon carries that energy), the torque
            // runs.  What follows is the measurement that motivated it.
            //
            //   Energy.  There was a real defect here, since fixed in
            //   electrodynamics.hpp: both M1 sinks were gated for
            //   stochasticElectricDipole only, while the charge sector has
            //   always excluded disabled as well -- and disabled is the model
            //   this file integrates as the BACKGROUND.  The background
            //   therefore drained the same reservoir as the run it was
            //   subtracted from (4.0e-5 of the M1 energy survived), and in
            //   the quantized mode it carried a sink the real run never had,
            //   so between photons run and background were not bit-identical
            //   when they should have been.  Gating disabled too fixes both.
            //
            //   It moves no numbers, and the reason is worth stating: the
            //   reservoir never fed the collapse anyway.  measuredDelta's
            //   specificEnergy is computed but deliberately unread (see the
            //   "ANGULAR MOMENTUM only" comment below); the secular loss is
            //   deltaEnergyPerOrbit = -orbitalRadiatedEnergy/reducedMass, and
            //   orbitalRadiatedEnergy is the flux with M1 already subtracted
            //   out; and in the production path even that is bypassed, since
            //   lossPerOrbit takes expectedLossPerOrbit, the analytic E1
            //   Larmor power.  M1's one entry into the dynamics is the hazard
            //   inside the single measured orbit per checkpoint, against an
            //   analytic skip of up to 200000 E1-only orbits -- roughly 1e-8
            //   of the collapse once the 1.9e-3 M1 share is weighted by the
            //   ~5e-6 of the hazard that measured orbit carries.
            //
            //   Angular momentum.  M1's share of the radiated angular
            //   momentum flux runs 2.2e-15 at a_Ps to 9.3e-5 at the terminal
            //   radius -- negligible once weighted by dwell time.
            //
            //   Affordability.  Cumulative M1 never exceeds the dipole
            //   orientation energy available at the same radius; the ratio
            //   tops out at 3.9e-3 (3.70 eV against 950 eV of U_dd at the
            //   barrier).  Neither account is overdrawn.
            //
            // So the omission was the orientation back-reaction alone, worth
            // at most 0.003 degrees, and it is the one now restored: the
            // supplies linear recoil only and leaves the radiating moment
            // unturned, so nothing was being double counted by gating it --
            // the gate simply deleted it.  The rotation's own energetic cost
            // is the dipole-dipole term conservativeParticleEnergy already
            // carries, so restoring it does not double count either.
            //
            // It did not separate the channels: the
            // destructive M1 interference is exact only at cos = -1, and
            // averaged over orientations the M1 share of the quantized
            // stream is 1.875e-3 +- 3.7e-4 for para against 1.903e-3 +-
            // 2.3e-4 for ortho -- a difference consistent with zero.
            //
            // Measured directly over 144 components from 72 trajectories,
            // mu.L has SD 0.601 at the seed and 0.596 at termination against
            // 1/sqrt(3) = 0.577 for an isotropic distribution, with a median
            // excursion of 0.019 across the whole collapse.  The ungated
            // torque adds at most ~6e-5 to that -- three hundred times less,
            // so the isotropy verdict has three orders of margin.  (An
            // earlier pass put that addition at 2.33e-2 and withdrew the
            // claim of a comfortable margin on the strength of it; the
            // withdrawal rested on the discarded integral and is itself
            // withdrawn.)
            //
            // And had there been dissipation it would not have produced
            // repulsion in ortho anyway: the system would seek the MINIMUM
            // of the dipole energy, whose configuration is attractive in
            // both channels.
            //
            // (Which channel carries the ALIGNED moments is the opposite of
            // the naive guess, and README's own Sonda 4 says so: para is
            // forced to cos >= 0.5 and ortho to cos < 0.5, because opposite
            // charges invert the spin-moment correlation.  Ortho's condition
            // is one-sided -- everything but strongly aligned -- not
            // "anti-aligned".)
            //
            // After the azimuth average the factor depends only on mu1.mu2
            // and (mu1.L)(mu2.L).  For isotropically drawn moments at fixed
            // cos = mu1^.mu2^, <(mu1^.L)(mu2^.L)> = cos/3 -- verified over
            // 2e6 samples -- so
            //
            //     <factor> = -cos/2 + (3/2)(cos/3) = 0
            //
            // IDENTICALLY, for every cos, hence for either channel.  The
            // term therefore has zero expectation and cannot separate para
            // from ortho at all.  Measured over four seeds at fifteen
            // trajectories: para -0.061 +/- 0.219 keV, ortho +0.157 +/-
            // 0.147 keV, difference -0.217 +/- 0.263 keV, every one
            // consistent with zero and with mixed signs inside each channel.
            //
            // What the term does contribute is SCATTER, and a large one: at
            // the terminal radius the dipole sector is 56% of Coulomb, so
            // individual trajectories carry order +/-1.5 keV of it.  The
            // prediction it supports is a BROADENED line, not a shifted one
            // -- roughly 0.15% of 511 keV in width, against the 0.27% by
            // which the binding shifts the centre.
            // Evaluated through the azimuth average, NOT by building a
            // periapsis State: that helper resets the orbital plane to
            // canonical x-y and puts the separation along +x, which is fine
            // for a collapse-time estimate and wrong here, where the answer
            // depends on the direction of n relative to the moments.  See
            // azimuthAveragedDipoleEnergy for the measurement that shows the
            // convention can flip the sign.
            const double terminalPeriapsis=regularizedPeriapsis(
                elements,attractionParameter,separationFloor());
            result.terminalDipoleEnergy=azimuthAveragedDipoleEnergy(
                terminalPeriapsis,
                firstDipole,secondDipole,angularMomentumDirection);
            // ONE SPIN ENERGY (audit 379; photon mode with the QR contact,
            // CREM_PERIAPSIS_DIPOLE_ENERGY=1 restores the periapsis value).
            // The periapsis azimuth average above is a third prescription
            // beside U of the bookkeeping: at n = 1, L = hbar/2 it gives
            // -9.4e-3 / +1.9e-2 eV (p-Ps, by orientation) against
            // U = -1.21e-4 eV, and its tensor part is exactly what the
            // s-state isotropy rule (357) removes.  The invariant the
            // annihilation photons share now carries the same U as the
            // spin bookkeeping and the hyperfine level (audit 378).
            static const bool periapsisDipoleEnergy=
                std::getenv("CREM_PERIAPSIS_DIPOLE_ENERGY")!=nullptr;
            if(!periapsisDipoleEnergy&&qrContactSpinRule()
               &&activeReactionModel
                   ==ChargeRadiationReactionModel::stochasticElectricDipole
               &&elements.specificEnergy<0.0) {
                const double terminalEccentricity=std::sqrt(std::max(0.0,
                    1.0+2.0*elements.specificEnergy
                        *elements.specificAngularMomentum
                        *elements.specificAngularMomentum
                        /(attractionParameter*attractionParameter)));
                result.terminalDipoleEnergy=spinCouplingEnergy(
                    -attractionParameter/(2.0*elements.specificEnergy),
                    std::min(terminalEccentricity,0.999999),
                    angularMomentumDirection,periapsisDirection,
                    firstDipole,secondDipole,
                    elements.specificAngularMomentum*reducedMass);
            }
            // CREM_DEBUG_AZIMUTH: the average above holds the moments fixed
            // while the separation sweeps one azimuth, so what it needs is
            // not a mutual angle constant over the COLLAPSE -- it is
            // evaluated instantaneously, from the transported terminal
            // moments -- but a precession slow against ONE ORBIT.  The ratio
            // that decides it is omega_precession/omega_orbital at the radius
            // where the term is actually used, which is the terminal one, and
            // that is the worst case: the precession rate rises toward
            // periapsis faster than the orbital rate does.
            if(std::getenv("CREM_DEBUG_AZIMUTH")) {
                const double terminalOrbital=terminalPeriapsis>0.0
                    ?std::sqrt(pairCoulombStrength
                        /(reducedMass*terminalPeriapsis*terminalPeriapsis
                          *terminalPeriapsis))
                    :0.0;
                const OrbitAveragedBmtAngularVelocities terminalRates=
                    orbitAveragedBmtAngularVelocities(
                        -attractionParameter
                            /(2.0*elements.specificEnergy),
                        angularMomentumDirection
                            *(elements.specificAngularMomentum*reducedMass),
                        firstDipole,secondDipole,reducedMass,zeroPointPhase,
                        periapsisDirection);
                const double precession=terminalRates.valid
                    ?std::max(terminalRates.first.norm(),
                              terminalRates.second.norm())
                    :std::numeric_limits<double>::quiet_NaN();
                std::cerr<<"AZIMUTH r_p="<<terminalPeriapsis
                    <<" w_orb="<<terminalOrbital
                    <<" w_prec="<<precession
                    <<" ratio="<<precession/std::max(terminalOrbital,1.0e-300)
                    <<" turnPerOrbit_rad="
                    <<2.0*pi*precession/std::max(terminalOrbital,1.0e-300)
                    <<" cos="<<dot(firstDipole,secondDipole)
                        /std::max(firstDipole.norm()*secondDipole.norm(),
                                  1.0e-300)
                    <<" U_dip="<<result.terminalDipoleEnergy<<'\n';
            }
            result.annihilationInvariantEnergy=
                (firstMass+secondMass)*c*c-result.terminalBindingEnergy
                +result.terminalDipoleEnergy;
            // THE MULTIPLICITY IS DECIDED BY THE MOMENT CONFIGURATION, and
            // without quantizing anything.
            //
            // The selection rule itself is Landau-Yang: momentum
            // conservation makes a two-photon final state exactly back to
            // back, defining one axis, and each photon carries helicity +-1
            // along that same axis, so the pair can supply projection 0 or
            // +-2 but never +-1.  A J=1 state cannot go to two photons.
            //
            // Applying that by ROUNDING |J| to an integer was the previous
            // version and it smuggled in quantization: |J| comes out at 0.21,
            // 0.74, 0.92, 1.09 -- continuous classical values -- and deciding
            // that 0.74 IS a J=1 state is not conservation.
            //
            // What the model can say without that assumption is exactly the
            // same physics, because the two relevant magnitudes are strict
            // complements.  Opposite charges invert the spin-moment
            // relation, so cos(S1,S2) = -cos(mu1,mu2), and with |S1|=|S2| and
            // |mu1|=|mu2| fixed by BMT transport,
            //
            //     (|mu1+mu2|/2mu)^2 + (|S1+S2|/hbar)^2 = 1   exactly.
            //
            // So the coherent total moment IS the two-photon weight and the
            // net spin IS the three-photon weight, continuously, with the
            // quantum endpoints falling out rather than being imposed:
            // aligned moments give weight 1 and zero net spin, anti-aligned
            // give weight 0 and a full hbar.  Nothing is rounded.
            //
            // This is also not a new quantity.  The coherent M1 channel in
            // this file is already computed from m = mu1+mu2 and cancels
            // EXACTLY at cos = -1 -- the model's one existing mechanism with
            // the shape of the QED selection rule.  The weight below is that
            // same mechanism, read as a branching ratio.
            //
            // What this replaces: annihilationPhotonEnergiesFor used to be
            // called with (selectedPhenomenon==1), i.e. the multiplicity came
            // from the command line and the moments were prepared to match
            // it.  That made the photon count a label rather than a result,
            // and it disagreed with the model's own terminal configuration on
            // 42% of para trajectories, which drift off the aligned
            // configuration because it is the UNSTABLE fixed point of the
            // dipole-dipole dynamics (ortho's anti-aligned one is stable and
            // is preserved to 14 digits).
            //
            // CREM_CHANNEL_FROM_FLAG restores the old behaviour for
            // comparison.
            {
                const double firstRatio=firstGyromagneticRatioOf();
                const double secondRatio=secondGyromagneticRatioOf();
                const Vec3 spinSum=
                    (firstRatio!=0.0?firstDipole*(1.0/firstRatio):Vec3{})
                   +(secondRatio!=0.0?secondDipole*(1.0/secondRatio):Vec3{});
                result.annihilationTotalAngularMomentum=
                    (angularMomentumDirection
                        *(elements.specificAngularMomentum*reducedMass)
                     +spinSum).norm()/hbar;
                // WHICH MOMENTS THE WEIGHT IS READ FROM, and this is the
                // whole question of whether the channel is deterministic.
                //
                // The weight is |mu1+mu2|^2/(|mu1|+|mu2|)^2, normalized by
                // the largest total the two moments could form, so it is 1
                // for perfect alignment and 0 for perfect anti-alignment
                // without assuming either is reached.
                //
                // Read from the PREPARED moments, which is the default.
                // Under --spin-quantization that is exactly 1 or exactly 0,
                // because the imposed angle fixes cos = +-1, and the channel
                // is then DETERMINISTIC with no draw needed.  Audit 91
                // withdrew that imposition, so by default the prepared angle
                // is drawn freely: cos is uniform on [-1,1], the weight is
                // (1+cos)/2, and the multiplicity is a genuine Bernoulli
                // draw.  Measured over 4000 prepared states (audit 111):
                // P(2 gamma) = 0.506, and by the cos >= 0.5 label
                // P(2 gamma | p-Ps) = 0.878, P(2 gamma | o-Ps) = 0.383 --
                // the two divisions are NOT the same one any more.
                // The reason to read the prepared moments rather than the
                // terminal ones is unchanged: the drift away from collinear
                // is a known defect of this model, not physics.  Real positronium conserves S, so the state that
                // annihilates IS the state that was prepared; the classical
                // pair loses the singlet because two classical vectors
                // cannot represent an entangled one, and the anti-aligned
                // configuration is the stable fixed point while the aligned
                // one is unstable.  Propagating that artefact into the
                // photon multiplicity would put a model failure into an
                // observable and invite it to be read as a prediction.
                //
                // CREM_CHANNEL_AT_ANNIHILATION reads the TERMINAL moments
                // instead, which is where the defect is visible: para's
                // weight is then spread over 0.43..0.94 rather than sitting
                // at 1, and the channel has to be drawn because the
                // configuration is neither of the exact ones.  Use it to
                // measure how far the singlet has been destroyed; do not use
                // it as a prediction of the branching ratio.
                const bool atAnnihilation=
                    std::getenv("CREM_CHANNEL_AT_ANNIHILATION")!=nullptr;
                const Vec3 weightFirst=atAnnihilation
                    ?firstDipole:seedRun.frames.front().firstDipole;
                const Vec3 weightSecond=atAnnihilation
                    ?secondDipole:seedRun.frames.front().secondDipole;
                const double momentScale=
                    weightFirst.norm()+weightSecond.norm();
                const double weight=momentScale>0.0
                    ?(weightFirst+weightSecond).squaredNorm()
                        /(momentScale*momentScale)
                    :0.0;
                result.annihilationTwoPhotonWeight=weight;
                // A weight is a branching ratio, so where it is not already
                // 0 or 1 it is drawn rather than thresholded: a configuration
                // two thirds of the way to aligned emits two photons two
                // thirds of the time.  At the prepared configuration the draw
                // is degenerate and the channel is certain, which is what
                // makes the default deterministic.
                const bool twoPhotonAllowed=
                    std::getenv("CREM_CHANNEL_FROM_FLAG")
                    ?selectedPhenomenon==1
                    :drawUniformUnit(stochasticSkipStream)<weight;
                result.annihilationPhotonEnergies=
                    annihilationPhotonEnergiesFor(
                        result.annihilationInvariantEnergy,
                        twoPhotonAllowed,stochasticSkipStream);
            }
            // CREM_DEBUG_CHANNEL: how close this trajectory ran to the
            // para/ortho classification edge, and whether the moments it
            // ENDS with still sit on the side the photon multiplicity was
            // taken from.  The multiplicity above comes from
            // selectedPhenomenon, fixed before the inspiral; the mutual
            // angle is transported through it by the secular spin-orbit
            // solver, so the two can in principle disagree at the end.
            if(std::getenv("CREM_DEBUG_CHANNEL")) {
                const double seedCos=dot(seedRun.frames.front().firstDipole,
                    seedRun.frames.front().secondDipole)
                    /(firstMagneticMoment*secondMagneticMoment);
                const double endCos=dot(firstDipole,secondDipole)
                    /(firstMagneticMoment*secondMagneticMoment);
                const bool seedPara=seedCos>=0.5;
                const bool endPara=endCos>=0.5;
                // The TOTAL angular momentum the final state would have to
                // carry, which is what a selection rule acts on.  Opposite
                // charges invert the spin-moment relation, so the spins'
                // mutual cosine is minus the moments': |S1+S2| = hbar
                // sqrt((1-endCos)/2), exactly 0 for a preserved para state
                // and exactly hbar for a preserved ortho one.  Printed beside
                // the orbital L so "does the terminal configuration still
                // support the multiplicity that was emitted" can be read off
                // rather than assumed.
                const double netSpin=
                    std::sqrt(std::max(0.0,0.5*(1.0-endCos)));
                const double orbitalL=
                    elements.specificAngularMomentum*reducedMass/hbar;
                std::cerr<<"CHANNEL seedCos="<<seedCos<<" endCos="<<endCos
                    <<" drift="<<(endCos-seedCos)
                    <<" marginToEdge="<<std::abs(endCos-0.5)
                    <<" |S|="<<netSpin<<" L_orb="<<orbitalL
                    <<" |J|in["<<std::abs(netSpin-orbitalL)<<","
                    <<(netSpin+orbitalL)<<"]"
                    <<" emitted="<<(selectedPhenomenon==1?"2gamma":"3gamma")
                    <<" seedClass="<<(seedPara?"para":"ortho")
                    <<" endClass="<<(endPara?"para":"ortho")
                    <<(seedPara!=endPara?"  *** CROSSED ***":"")<<'\n';
            }
            if(std::getenv("CREM_DEBUG"))
                std::cerr<<std::setprecision(12)
                         <<"  FINAL (periapsis/light-crossing cutoff): t_S'="
                         <<simulatedTimeTotal*1e12<<"ps t_lab="
                         <<labFrameTimeTotal*1e12<<"ps ratio="
                         <<(simulatedTimeTotal>0.0
                             ?labFrameTimeTotal/simulatedTimeTotal:1.0)
                         <<" P_S'="<<result.meanRadiatedPowerWatts
                         <<"W P_lab="<<result.meanRadiatedPowerWattsLab
                         <<"W"<<std::setprecision(6)<<std::endl;
            return result;
        }
        SimulationOptions measureOptions;
        measureOptions.collectFrames=false;
        measureOptions.observationTime=period;
        measureOptions.terminalSeparation=collapseStopRadius();   // audit 681
        // The ENERGY side of the secular update reads
        // finalState.orbitalRadiatedEnergy now, not a
        // conservativeParticleEnergy() difference (see below), so the flux
        // quadrature this enables is no longer pure overhead for run -- it
        // is the measurement.  background still only needs the mechanical
        // (position, velocity) endpoint for its angular-momentum
        // subtraction, so its own copy below turns this back off.
        measureOptions.radiatedEnergyBookkeeping=true;
        // The budget is shared with the whole estimate: a single
        // measurement orbit can itself run into the stiff region near the
        // boundary, so it must be interruptible too.
        measureOptions.stopRequested=[&]() {
            return wallClockSpent()>wallClockBudgetSeconds;
        };
        // nuclearCutoff, not comptonBarrierRadius: measurementState's own
        // position is regularizedPeriapsis() (via osculatingPeriapsisState),
        // which is allowed to sit AT or below comptonBarrierRadius once the
        // orbit has circularized deep enough (see the r_min branch there) --
        // passing comptonBarrierRadius here as well would then make this
        // measurement start already past its own trajectoryCutoff, a
        // zero-step degenerate case (measured directly: startSep=189.5fm <
        // cutoff=193.3fm, elapsed=0ps, NumericalFailure).  nuclearCutoff is
        // the universal, pair-independent "genuine point-particle floor"
        // already used everywhere else in the codebase for exactly this
        // role (e.g. lienardWiechertField's "whichever floor is bigger
        // wins"), and it is always strictly below comptonBarrierRadius, so
        // this measurement now always starts with room to run regardless of
        // how deep regularizedPeriapsis has to go.  In the far-from-barrier
        // regime this changes nothing observable: the measured orbit's
        // deepest point stays far above either cutoff there, so which one
        // is configured is moot.
        // Audit 681: below the pair's stop radius too (mu+mu- 2.56 fm, p pbar
        // 0.29 fm are under nuclearCutoff); e+e- and hydrogen keep nuclearCutoff.
        const MechanicalTrajectoryResult run=runMechanicalTrajectory(
            measurementState,period,std::min(nuclearCutoff,0.5*collapseStopRadius()),measureOptions,
            activeReactionModel);
        // Total momentum the measured orbit ends with, minus the zero it was
        // prepared with: the drift of audit section 110.  Taken from the real
        // run, NOT background-subtracted, because the imbalance lives in the
        // retarded dipole sector, which the background carries too -- the
        // subtraction that isolates the radiative loss would cancel exactly
        // the effect being measured here.
        const Vec3 driftPerOrbit=isFinite(run.finalState)
            ?(momentum(run.finalState.firstVelocity,firstMass)
                +momentum(run.finalState.secondVelocity,secondMass))
             -(momentum(measurementState.firstVelocity,firstMass)
                +momentum(measurementState.secondVelocity,secondMass))
            :Vec3{};

        // Angular momentum and energy are both read from the measured
        // orbit's actual start/end state rather than from a formula: L is
        // exactly conserved by a central force regardless of its radial
        // profile, and conservativeParticleEnergy() is the same quantity
        // positronium_validation checks to 1e-12, so together they isolate
        // the genuine secular drift with no reaction-model-dependent
        // bookkeeping in the way.  (radiatedEnergy / radiatedAngularMomentum
        // were tried and rejected: they are system-total EM flux bookkeeping
        // that bundles in the M1 magnetic-dipole/spin-precession channel,
        // which does not recoil the orbit at all, and dominated the total by
        // orders of magnitude here.)
        //
        // Even so, restarting each measurement from a fresh, from-rest
        // "periapsis" State leaves a small settling artefact in the
        // reconstructed retarded-field history (causalInitialHistory has no
        // real orbit behind it to extrapolate from) that reads as a spurious
        // secular loss growing linearly with elapsed time -- present even
        // with --radiation-reaction disabled, where the mechanics guarantee
        // exact conservation.  A second, otherwise identical measurement run
        // with the reaction force explicitly forced off calibrates exactly
        // that artefact away by subtraction, leaving only the effect the
        // active --radiation-reaction model actually adds.  It does not
        // touch gRadiationReactionModel, so it stays safe across the worker
        // threads in runCremCollapseExperiment.
        //
        // The background is the second of the two full-orbit integrations
        // every checkpoint used to pay for, i.e. half the cost of the whole
        // estimate.  Measured across a complete trajectory it is a large but
        // SMOOTH fraction of the raw signal: background/raw runs 0.42..0.74
        // and drifts by a median 0.52% per checkpoint.  What is cached here is
        // therefore that RATIO rather than the absolute artefact, which grows
        // with the orbit and would go stale far faster.  The ratio does jump
        // by up to 12% where the orbit changes character, so the refresh is
        // driven by how far the osculating energy has moved since the cached
        // ratio was taken, not by a fixed checkpoint count: near the boundary,
        // where the jumps live, it re-measures more often on its own.
        const bool refreshBackground = !haveBackgroundRatio
            || !(std::abs(elements.specificEnergy-energyAtLastBackground)
                 <= backgroundRefreshFraction*std::abs(energyAtLastBackground));
        MechanicalTrajectoryResult background;
        if(refreshBackground) {
            // Same cutoff as run above, and for the same reason: it must
            // match run's so the pair of integrations stays comparable (the
            // background subtraction assumes both runs cover the same
            // stretch), and it must clear measurementState's own position.
            // Its own copy of measureOptions with radiatedEnergyBookkeeping
            // turned back off: background is only ever read for its
            // mechanical endpoint (angular momentum), never its
            // orbitalRadiatedEnergy, so the flux quadrature run buys the
            // measurement would be pure overhead here.
            SimulationOptions backgroundOptions=measureOptions;
            backgroundOptions.radiatedEnergyBookkeeping=false;
            background=runMechanicalTrajectory(
                measurementState,period,nuclearCutoff,backgroundOptions,
                ChargeRadiationReactionModel::disabled);
        }
        const auto measuredDelta=[&](const State& end) {
            const Vec3 relPos=end.firstPosition-end.secondPosition;
            const Vec3 relVel=end.firstVelocity-end.secondVelocity;
            return OsculatingElements{
                (conservativeParticleEnergy(end)
                    -conservativeParticleEnergy(measurementState))/reducedMass,
                cross(relPos,relVel).z-elements.specificAngularMomentum};
        };

        // Either the freshly measured artefact, or the cached ratio applied to
        // this checkpoint's own raw measurement.
        const auto backgroundFor=[&](const OsculatingElements& realDelta) {
            if(refreshBackground&&isFinite(background.finalState))
                return measuredDelta(background.finalState);
            if(haveBackgroundRatio)
                return OsculatingElements{
                    backgroundEnergyRatio*realDelta.specificEnergy,
                    backgroundAngularRatio*realDelta.specificAngularMomentum};
            return OsculatingElements{};
        };

        if(run.outcome==SimulationOutcome::ReachedCutoff) {
            result.lifetimeSeconds=simulatedTimeTotal+run.elapsedTime;
            // Already in real (not specific) Joules, and already exactly the
            // E1 energy this partial orbit radiated -- no background
            // subtraction needed (see the full explanation where this same
            // substitution is made below, for the ordinary ObservationLimit
            // path this ReachedCutoff path is the truncated-orbit sibling of).
            radiatedEnergyTotal+=run.finalState.orbitalRadiatedEnergy;
            result.meanRadiatedPowerWatts=result.lifetimeSeconds>0.0
                ?radiatedEnergyTotal/result.lifetimeSeconds
                :std::numeric_limits<double>::quiet_NaN();
            // This partial measurement orbit fires no photon (the recoil
            // while-loop lives in the skip/jump branch below, not here), so
            // centreOfMassVelocity -- and therefore beta/gamma -- is exactly
            // constant across the whole of run.elapsedTime.
            result.centreOfMassVelocityAtStop=centreOfMassVelocity;
            result.lifetimeSecondsLab=labFrameTimeTotal
                +gammaFromBeta(centreOfMassVelocity.norm()/c)
                    *labDriftGamma(dipoleDriftMomentum.norm()
                        /((firstMass+secondMass)*c))
                    *run.elapsedTime;
            result.meanRadiatedPowerWattsLab=result.lifetimeSecondsLab>0.0
                ?radiatedEnergyTotal/result.lifetimeSecondsLab
                :std::numeric_limits<double>::quiet_NaN();
            if(std::getenv("CREM_DEBUG"))
                std::cerr<<"  FINAL (mid-orbit cutoff): t_S'="
                         <<result.lifetimeSeconds*1e12<<"ps t_lab="
                         <<result.lifetimeSecondsLab*1e12<<"ps ratio="
                         <<(result.lifetimeSeconds>0.0
                             ?result.lifetimeSecondsLab
                                 /result.lifetimeSeconds:1.0)
                         <<" P_S'="<<result.meanRadiatedPowerWatts
                         <<"W P_lab="<<result.meanRadiatedPowerWattsLab
                         <<"W"<<std::endl;
            result.calibrationOutcome=SimulationOutcome::ReachedCutoff;
            result.calibrationSeconds=result.lifetimeSeconds;
            result.calibrationSecondsLab=result.lifetimeSecondsLab;
            // The measurement orbit ran into the boundary partway round, so
            // only the fraction of a revolution it actually covered counts.
            result.revolutions=revolutionsTotal
                +(period>0.0?run.elapsedTime/period:0.0);
            return result;
        }
        if(run.outcome!=SimulationOutcome::ObservationLimit
           ||!isFinite(run.finalState)
           ||(refreshBackground&&!isFinite(background.finalState))) {
            if(std::getenv("CREM_DEBUG"))
                std::cerr<<"  DIAG mechanical-measurement trip: run.outcome="
                         <<static_cast<int>(run.outcome)<<" finiteFinal="
                         <<isFinite(run.finalState)<<" specificEnergy="
                         <<elements.specificEnergy<<" specificAngularMomentum="
                         <<elements.specificAngularMomentum<<std::endl;
            result.calibrationOutcome=SimulationOutcome::NumericalFailure;
            result.calibrationSeconds=simulatedTimeTotal+run.elapsedTime;
            // No photon fires during this single measurement orbit (the
            // recoil while-loop lives in the skip/jump branch below), so
            // beta is exactly centreOfMassVelocity's current, constant value
            // across the whole of run.elapsedTime -- same reasoning as the
            // ReachedCutoff sibling of this exit, above.
            result.calibrationSecondsLab=labFrameTimeTotal
                +gammaFromBeta(centreOfMassVelocity.norm()/c)*run.elapsedTime;
            return result;
        }
        if(wallClockSpent()>wallClockBudgetSeconds) {
            result.calibrationOutcome=SimulationOutcome::ObservationLimit;
            result.calibrationSeconds=simulatedTimeTotal+run.elapsedTime;
            result.calibrationSecondsLab=labFrameTimeTotal
                +gammaFromBeta(centreOfMassVelocity.norm()/c)*run.elapsedTime;
            return result;
        }

        const double measuredElapsed=std::max(run.elapsedTime,1.0e-30);
        // ANGULAR MOMENTUM only, from here on: realDelta/backgroundDelta's
        // specificEnergy field is computed (conservativeParticleEnergy(), a
        // Darwin/near-field approximation) but deliberately not read for the
        // loss below any more -- see deltaEnergyPerOrbit's own comment.
        // backgroundEnergyRatio is still computed in the cache refresh
        // alongside backgroundAngularRatio (the two are cached together),
        // but nothing downstream reads it either now; it is vestigial,
        // left rather than split the cache apart, and costs nothing to carry.
        const OsculatingElements realDelta=measuredDelta(run.finalState);
        const OsculatingElements backgroundDelta=backgroundFor(realDelta);
        // Refresh the cache only from an actual measurement, and only when the
        // raw values are large enough for the quotient to mean anything.
        if(refreshBackground&&isFinite(background.finalState)) {
            if(realDelta.specificEnergy!=0.0
               &&realDelta.specificAngularMomentum!=0.0) {
                backgroundEnergyRatio=backgroundDelta.specificEnergy
                    /realDelta.specificEnergy;
                backgroundAngularRatio=backgroundDelta.specificAngularMomentum
                    /realDelta.specificAngularMomentum;
                haveBackgroundRatio=true;
                energyAtLastBackground=elements.specificEnergy;
            }
        }
        // orbitalRadiatedEnergy, not a conservativeParticleEnergy()
        // difference: conservativeParticleEnergy() is the Darwin (static
        // near-field) approximation, valid only while the orbital period
        // stays many light-crossing times long, and measured directly to
        // fail exactly that way -- on seed 4, as period/(separation/c) fell
        // from ~950 to ~40, the conservativeParticleEnergy-based dE/E grew
        // from 3.6e-6 (matching the documented ~1e-5 integrator noise floor)
        // to OVER 100% per "orbit" (checkpoint 24: 1.73), while
        // orbitalRadiatedEnergy over the SAME stretch stayed smooth and
        // monotonic throughout (0.042 -> 0.272), only faltering mildly at
        // the very end.  It is computed from the exact retarded far-zone
        // Poynting flux (electromagneticFieldFluxRates via
        // particleMultipoleRadiation), with the M1 (magnetic-dipole/spin)
        // channel already excluded (see orbitalRadiatedEnergy's own comment
        // in state.hpp) -- and unlike conservativeParticleEnergy(measure-
        // mentState), which is a near-zero DIFFERENCE of two large numbers,
        // orbitalRadiatedEnergy starts at exactly 0 for a fresh
        // measurementState and accumulates the genuine physical loss
        // directly, so no background subtraction is needed for it: the
        // "settling artefact" this whole background machinery exists to
        // remove is specific to conservativeParticleEnergy's own near-field
        // bootstrap, not to a directly-measured flux.  Sign matches the
        // existing convention (negative = orbit binding tighter).
        const double deltaEnergyPerOrbit=
            -run.finalState.orbitalRadiatedEnergy/reducedMass;
        // The SHAPE of that same flux, carried to the emission site.
        // Normalized by its own monopole so it is a pattern and not an
        // energy; the emission rebuilds the orbital frame from the
        // orientation it carries and rotates the drawn direction out of it.
        if(const double patternMonopole=run.finalState.radiatedPattern.a00;
           patternMonopole>0.0&&std::isfinite(patternMonopole)) {
            AngularPatternMoments shape;
            shape.a00=1.0;
            bool shapeIsFinite=true;
            for(int patternIndex=0;patternIndex<5;++patternIndex) {
                shape.a2[patternIndex]=
                    run.finalState.radiatedPattern.a2[patternIndex]
                    /patternMonopole;
                shapeIsFinite=shapeIsFinite
                    &&std::isfinite(shape.a2[patternIndex]);
            }
            if(shapeIsFinite) {
                carriedPattern=shape;
                haveCarriedPattern=true;
            }
        }
        const double deltaAngularMomentumPerOrbit=
            realDelta.specificAngularMomentum-backgroundDelta.specificAngularMomentum;
        // Read once, here, rather than at its previous location further
        // down: this guard needs it too, see below.
        const bool isStochastic=activeReactionModel
            ==ChargeRadiationReactionModel::stochasticElectricDipole;
        // A secular inspiral cannot shed a large fraction of its own binding
        // energy in ONE orbit; if it could, orbit averaging would not apply in
        // the first place.  Without this guard a single bad measurement is
        // folded straight into the osculating elements and destroys them.
        // Observed with --radiation-reaction coherent: the reaction force is
        // built from a third derivative of the dipole moment divided by
        // 2*h^3, and when the retarded-history spacing degenerates the stencil
        // returns garbage -- dE/E jumped 22 orders of magnitude in a single
        // checkpoint (2.7e-5 -> 1.4e17) while the reaction-free background
        // stayed at 1.9e-5.  The specific energy then sat at -1.2e30, every
        // later measurement read exactly zero, and the run was reported as
        // "not decaying", which named a downstream symptom rather than the
        // numerical failure that had actually occurred.
        //
        // The magnitude half of this guard is gated OFF for isStochastic,
        // checked rather than assumed: traced one actual trip (seed 107,
        // trajectory index 8 of a seed-99 batch) and found deltaEnergyPerOrbit
        // itself was NOT garbage -- a spin kick (electrodynamics.hpp's own
        // comment on stochasticElectricDipole) had pushed the orbit to
        // e^2~0.945, and the following single measured orbit genuinely
        // radiated 56% of the binding energy in one periapsis passage, a
        // real, finite number from the flux integral
        // (electromagneticFieldFluxRates via particleMultipoleRadiation),
        // not the fragile third-derivative stencil the failure this guard
        // was built for came from -- stochasticElectricDipole never even
        // evaluates that stencil (particleMultipoleRadiation applies no
        // continuous reaction force for it).  More directly: for
        // isStochastic, deltaEnergyPerOrbit is used for NOTHING but this
        // guard and the Larmor-ratio diagnostic just below (itself
        // separately finite-guarded) -- expectedLossPerOrbit, the
        // Larmor-orbit-averaged rate at the CURRENT osculating elements,
        // sizes orbitsToSkip instead (see its own comment: this measured
        // value is "noise-dominated and unusable for sizing the skip" in
        // the USUAL near-circular regime, and simply irrelevant, not just
        // noisy, in this one) -- so a large-but-finite value here cannot
        // propagate into an extrapolated skip the way the guard's own
        // justification describes.  isfinite is still checked for every
        // model: that half catches genuine corruption regardless of cause.
        constexpr double maxRelativeLossPerOrbit=0.5;
        if(!std::isfinite(deltaEnergyPerOrbit)
           ||(!isStochastic&&std::abs(deltaEnergyPerOrbit)
               >maxRelativeLossPerOrbit*std::abs(elements.specificEnergy))) {
            if(std::getenv("CREM_DEBUG"))
                std::cerr<<"  DIAG maxRelativeLossPerOrbit trip: deltaEnergyPerOrbit="
                         <<deltaEnergyPerOrbit<<" specificEnergy="
                         <<elements.specificEnergy<<" ratio="
                         <<deltaEnergyPerOrbit/elements.specificEnergy
                         <<" specificAngularMomentum="
                         <<elements.specificAngularMomentum<<std::endl;
            result.calibrationOutcome=SimulationOutcome::NumericalFailure;
            result.calibrationSeconds=simulatedTimeTotal+measuredElapsed;
            result.calibrationSecondsLab=labFrameTimeTotal
                +gammaFromBeta(centreOfMassVelocity.norm()/c)*measuredElapsed;
            return result;
        }
        if(const char* debug=std::getenv("CREM_DEBUG");debug) {
            std::cerr<<"  measured dE/E="
                     <<deltaEnergyPerOrbit/elements.specificEnergy
                     <<" (orbitalRadiatedEnergy="
                     <<run.finalState.orbitalRadiatedEnergy
                     <<"J) dL/L="<<deltaAngularMomentumPerOrbit
                        /elements.specificAngularMomentum<<std::endl;
        }
        // CREDIT THE MEASURED ORBIT ITSELF, for isStochastic only.  This one
        // orbit was genuinely, mechanically integrated, and genuinely
        // radiated deltaEnergyPerOrbit via the real retarded-field flux
        // (orbitalRadiatedEnergy) -- that is Maxwell's equations acting on
        // the true trajectory, true regardless of which reaction model is
        // switched on.  For the deterministic branch this measurement seeds
        // the whole envelope extrapolation below (energyGrowth, hence
        // updatedEnergyMagnitude, is built directly from lossPerOrbit=
        // |deltaEnergyPerOrbit|), so it is already accounted for there.  For
        // isStochastic it was not: elements.specificEnergy there is touched
        // ONLY inside the photon while-loop below, and that loop's hazard
        // integral is explicitly scoped to the orbitsToSkip orbits AFTER
        // this one (see "n_skip" in its own derivation) -- it never covered
        // this orbit's own, already-measured loss, which was simply
        // discarded.  Measured directly, not assumed to be negligible: on a
        // shallow trajectory (seed 42, 37 checkpoints) the total discarded
        // loss came to ~2e-5 of the energy actually credited via photons
        // over the whole run -- but on one that spent time at high
        // eccentricity (seed 107, the trajectory investigated for the
        // guard fix above) it reached 38.5%, a real violation of energy
        // conservation, not a rounding error, and one this guard fix makes
        // easier to reach (a trajectory that would previously have failed
        // outright can now run on and accumulate it).  Applied here, once
        // per checkpoint, additively with (not instead of) the photon
        // credits below: deltaEnergyPerOrbit already carries this loss's
        // sign by convention (see its own comment), so += is correct, not
        // -=, and matches the ReachedCutoff branch's use of the same
        // orbitalRadiatedEnergy field elsewhere in this function.
        //
        // SUPERSEDED BY DEFAULT (audit 328).  Crediting this orbit's loss
        // CONTINUOUSLY split the radiation into P/(skip+1) classical drain
        // and P*skip/(skip+1) photons, and the split moved with s_max
        // through the skip length.  On an eccentric orbit (e = 0.97, skip
        // ~36, rare large photons) the drain alone lowered n_E to the
        // closure threshold before any photon fired, at a time exactly
        // proportional to s_max (audit 327c: 1.22 / 0.62 / 0.31 ps at
        // 0.30 / 0.15 / 0.075).  The measured orbit's loss now goes into the
        // photon HAZARD instead (hazardOrbits below), so all radiation
        // leaves as photons, as this model declares.
        // CREM_CONTINUOUS_ORBIT_CREDIT=1 restores the continuous credit.
        static const bool photonOnlyOrbitCredit=
            std::getenv("CREM_CONTINUOUS_ORBIT_CREDIT")==nullptr;
        if(isStochastic&&!photonOnlyOrbitCredit) {
            // ANGULAR MOMENTUM MUST GO WITH IT.  This credit used to move the
            // energy alone, and doing that repeatedly drives (E,L) off the
            // physical sheet: lowering |E| at fixed L circularizes the orbit,
            // and past the circular limit the Kepler discriminant
            // 1 + 2 eps l^2/K^2 turns NEGATIVE -- L larger than the circular
            // value for that energy, which describes no orbit at all.  The
            // max(0,.) in eccentricitySquared then reported those as e = 0,
            // so nothing downstream noticed.  Measured before this fix: the
            // raw discriminant was <= 0 at 62% of checkpoints, median -7.0e-3
            // and down to -7.0e-2 -- percent-level, not round-off.
            //
            // The photon path never had this problem, and its own comment
            // says so ("(E,L) after this photon are consistent with each
            // other by construction"); the deterministic bulk path pairs its
            // energy jump with L *= energyGrowth^angularExponent.  Only this
            // additive credit, added later to stop the measured orbit's loss
            // being discarded, went in without its angular-momentum partner.
            //
            // Same law as the bulk path, so no new physics is introduced:
            // k(e) = -(1-e^2)/(2+e^2) as the exponent on the energy ratio.
            const double angularBefore=elements.specificAngularMomentum;
            const double energyBefore=std::abs(elements.specificEnergy);
            elements.specificEnergy=clampAboveGroundState(
                elements.specificEnergy+deltaEnergyPerOrbit);
            const double energyAfter=std::abs(elements.specificEnergy);
            // The angular momentum comes from the MEASURED far-zone flux, the
            // same quadrature that supplies deltaEnergyPerOrbit, rather than
            // from a Kepler law.  Both elements then follow from the
            // electrodynamics of the orbit that was actually integrated.
            //
            // Not from realDelta - backgroundDelta, which is the other
            // candidate and is zero by construction here: the stochastic model
            // carries no continuous reaction force, so the measured orbit and
            // its background are mechanically almost identical and their
            // difference reads 2.5e-12 of L against a physical 1e-4 -- eight
            // orders short.  The flux does not care whether a reaction force
            // was applied, which is exactly why the ENERGY side already uses
            // it.
            //
            // Cross-checked against the Kepler k(e) = -(1-e^2)/(2+e^2) law
            // that stood here first: flux/law has median 1.0000 with the
            // 10-90 percentile range 0.9923 to 1.0077, so the law was right
            // to within 0.8% and the flux adds the retardation, Darwin and
            // dipole content it omits.  The flux carries the M1 channel while
            // orbitalRadiatedEnergy does not; that contamination is at most
            // 9.3e-5 of the radiated angular momentum (measured at the
            // terminal radius, 2.2e-15 at a_Ps), an order below the spread
            // between the two routes.
            const double fluxAngularLoss=
                run.finalState.radiatedAngularMomentum.norm()/reducedMass;
            if(std::isfinite(fluxAngularLoss)&&fluxAngularLoss>0.0
               &&fluxAngularLoss<elements.specificAngularMomentum) {
                elements.specificAngularMomentum-=fluxAngularLoss;
            } else if(energyBefore>0.0&&energyAfter>0.0) {
                // Fallback on the Kepler law when the flux is unavailable --
                // it agrees to 0.8%, so this is a graceful degradation rather
                // than a different model.
                const double eSquared=std::max(0.0,1.0
                    +2.0*(-energyBefore)*elements.specificAngularMomentum
                        *elements.specificAngularMomentum
                        /(attractionParameter*attractionParameter));
                const double kOfE=-(1.0-eSquared)/(2.0+eSquared);
                elements.specificAngularMomentum*=
                    std::pow(energyAfter/energyBefore,kOfE);
            }
            if(std::getenv("CREM_APSIDAL")) {
                const double lawDelta=elements.specificAngularMomentum
                    -angularBefore;
                std::ostringstream cmp;
                // Strumien, nie roznica elementow: ta druga jest w trybie
                // stochastycznym zerem z konstrukcji, bo mierzona orbita nie
                // ma ciaglej sily reakcji.
                const double fluxDelta=
                    -run.finalState.radiatedAngularMomentum.norm()/reducedMass;
                cmp<<"LCOMP measured="<<std::setprecision(9)
                   <<deltaAngularMomentumPerOrbit
                   <<" flux="<<fluxDelta
                   <<" law="<<lawDelta
                   <<" ratio="<<(lawDelta!=0.0
                       ?deltaAngularMomentumPerOrbit/lawDelta:0.0)
                   <<" L="<<elements.specificAngularMomentum
                   <<std::setprecision(6);
                std::cerr<<cmp.str()<<std::endl;
            }
            radiatedEnergyTotal+=run.finalState.orbitalRadiatedEnergy;
        }
        // Measured orbital dissipation of this osculating orbit against the
        // Larmor rate for the same orbit.  Both sides are orbit averages over
        // the same period, so the ratio is a direct, parameter-free check of
        // the engine's radiation sector against textbook electrodynamics.
        {
            const double measuredPower=
                -deltaEnergyPerOrbit*reducedMass/measuredElapsed;
            const double semiMajorAxis=
                -attractionParameter/(2.0*elements.specificEnergy);
            const double eccentricity=std::sqrt(std::max(0.0,1.0
                +2.0*elements.specificEnergy*elements.specificAngularMomentum
                    *elements.specificAngularMomentum
                    /(attractionParameter*attractionParameter)));
            const double larmorPower=
                larmorOrbitAveragedPower(semiMajorAxis,eccentricity);
            if(std::isfinite(measuredPower)&&std::isfinite(larmorPower)
               &&larmorPower>0.0&&measuredPower>0.0) {
                larmorRatioSum+=measuredPower/larmorPower;
                ++larmorRatioCount;
            }
        }
        // Closed-form Larmor-orbit-averaged loss rate for the CURRENT
        // osculating orbit -- the same quantity larmorOrbitAveragedPower()
        // just above already computed for the Larmor-ratio diagnostic, not
        // a new formula.  Needed only by stochasticElectricDipole, whose
        // single measured orbit almost never contains a real photon (see
        // this reaction model's own comment in electrodynamics.hpp: hazard
        // per SINGLE orbit near a=3pm measures ~5.5e-5), so
        // deltaEnergyPerOrbit from that one orbit is noise-dominated and
        // unusable for sizing the skip -- exactly the envelope the photon
        // hazard integral below is itself derived against, so this is the
        // right substitute, not an approximation invented for convenience.
        // (isStochastic itself is declared above, by the guard that needs
        // it first.)
        //
        // The coherent M1 term added below uses the checkpoint's OWN
        // carried firstDipole/secondDipole -- not run.finalState's -- for
        // the same reason advanceSpinOrbitHalf does further down: they are
        // this checkpoint's authoritative current moments, and
        // orbitalAngularMomentumVector matches exactly what
        // advanceSpinOrbitHalf reconstructs from angularMomentumDirection.
        // See coherentMagneticDipoleOrbitAveragedPower's own comment for why
        // this is no longer skipped.
        const double semiMajorAxisForLoss=
            -attractionParameter/(2.0*elements.specificEnergy);
        const Vec3 orbitalAngularMomentumVector=angularMomentumDirection
            *(elements.specificAngularMomentum*reducedMass);
        // The two channels are kept SEPARATE from here on, not pre-summed.
        // They differ in more than magnitude: E1 comes from the orbiting
        // charge, so it carries the Kepler harmonic series and radiates about
        // the orbital normal, while M1 comes from the precessing coherent
        // moment, which has neither.  Summing them here and drawing every
        // photon as E1 -- what this used to do -- gives the M1 share the wrong
        // spectrum and the wrong axis.  See the emission block below.
        // secularElectricDipoleOrbitAveragedEmission, not Coulomb-only
        // Larmor: it carries the dipole force in the acceleration and the
        // relativistic/spectral correction (audit sections 78-79).
        // CREM_COULOMB_LARMOR restores the closed form, which is also the
        // fallback should the average fail.
        const double coulombLarmorForLoss=isStochastic
            ?larmorOrbitAveragedPower(
                 semiMajorAxisForLoss,
                 std::sqrt(std::max(0.0,1.0+2.0*elements.specificEnergy
                     *elements.specificAngularMomentum
                     *elements.specificAngularMomentum
                     /(attractionParameter*attractionParameter))))
            :0.0;
        static const bool coulombLarmorOnly=
            std::getenv("CREM_COULOMB_LARMOR")!=nullptr;
        const SecularElectricDipoleEmission electricEmissionForLoss=
            (isStochastic&&!coulombLarmorOnly)
                ?secularElectricDipoleOrbitAveragedEmission(
                     semiMajorAxisForLoss,
                     angularMomentumDirection
                         *(elements.specificAngularMomentum*reducedMass),
                     firstDipole,secondDipole,reducedMass,periapsisDirection)
                :SecularElectricDipoleEmission{};
        const double electricPowerForLoss=electricEmissionForLoss.valid
            ?electricEmissionForLoss.power:coulombLarmorForLoss;
        if(std::getenv("CREM_E1_CORRECTION")&&electricEmissionForLoss.valid)
            std::fprintf(stderr,
                "CREM_E1 t=%.9e a=%.9e force/coulomb=%.9e spectral=%.9e "
                "kinematic/closed=%.9e total/coulomb=%.9e nodes=%d\n",
                simulatedTimeTotal,semiMajorAxisForLoss,
                electricEmissionForLoss.forcePower
                    /electricEmissionForLoss.kinematicPower,
                electricEmissionForLoss.spectralFactor,
                electricEmissionForLoss.kinematicPower/coulombLarmorForLoss,
                electricEmissionForLoss.power/coulombLarmorForLoss,
                electricEmissionForLoss.phaseNodes);
        // E2: the charge quadrupole of the relative coordinate, closed
        // Peters-type form (multipole_photons.hpp; audit 396).  Zero for
        // every mass-symmetric pair (kappa_2 = 0), so e+e- is unchanged.
        const double quadrupoleChargeForLoss=pairQuadrupoleCharge(
            firstCharge,firstMass,secondCharge,secondMass);
        const double eccentricityForQuadrupole=std::sqrt(std::max(0.0,
            1.0+2.0*elements.specificEnergy*elements.specificAngularMomentum
                *elements.specificAngularMomentum
                /(attractionParameter*attractionParameter)));
        const double quadrupolePowerForLoss=(isStochastic
            &&quadrupoleChargeForLoss!=0.0)
            ?keplerQuadrupolePower(quadrupoleChargeForLoss,pairCoulombStrength,
                 reducedMass,semiMajorAxisForLoss,eccentricityForQuadrupole,
                 epsilon0,c)
            :0.0;
        const CoherentMagneticDipoleEmission magneticEmissionForLoss=
            isStochastic
                ?coherentMagneticDipoleOrbitAveragedEmission(
                     semiMajorAxisForLoss,orbitalAngularMomentumVector,
                     firstDipole,secondDipole,reducedMass,zeroPointPhase,
                     periapsisDirection)
                :CoherentMagneticDipoleEmission{};
        // CREM_M1_SHARE: the two radiated channels side by side, per
        // checkpoint.  This is the knife edge the 2gamma/3gamma selection
        // rule has in QED, expressed in the one place this model reproduces
        // its SHAPE: M1 radiates from the coherent sum mu1 + mu2, so with the
        // spins quantized (cos = +-1 exactly, the default) one channel gets
        // |m| = 2mu and the other gets |m| = 0 IDENTICALLY -- not "small".
        // The share was last measured over a SAMPLED mutual angle, where the
        // cancellation is exact only at the band edge and the two channels
        // came out 1.875e-3 against 1.903e-3, i.e. indistinguishable.  Under
        // the quantization that number cannot be the answer any more, and
        // this prints what replaces it.
        if(std::getenv("CREM_M1_SHARE")) {
            // Both secular powers are gated on isStochastic because the
            // continuous path MEASURES its loss from the integrated orbit
            // instead of taking it from these formulas.  That left this
            // diagnostic printing zeros under the production model, which
            // audit 135b then read as "production books nothing" -- a
            // statement about the print, not about the dynamics (the engine's
            // M1 torque runs under every model but `disabled`).  Evaluated
            // here, for the diagnostic only, so production reports the same
            // two numbers the cascade does.  Nothing below reads them.
            const SecularElectricDipoleEmission electricForReport=
                electricEmissionForLoss.valid?electricEmissionForLoss
                :secularElectricDipoleOrbitAveragedEmission(
                     semiMajorAxisForLoss,orbitalAngularMomentumVector,
                     firstDipole,secondDipole,reducedMass,periapsisDirection);
            const CoherentMagneticDipoleEmission magneticForReport=
                isStochastic?magneticEmissionForLoss
                :coherentMagneticDipoleOrbitAveragedEmission(
                     semiMajorAxisForLoss,orbitalAngularMomentumVector,
                     firstDipole,secondDipole,reducedMass,zeroPointPhase,
                     periapsisDirection);
            const double electricForReportPower=electricForReport.valid
                ?electricForReport.power
                :larmorOrbitAveragedPower(semiMajorAxisForLoss,
                     std::sqrt(std::max(0.0,1.0+2.0*elements.specificEnergy
                         *elements.specificAngularMomentum
                         *elements.specificAngularMomentum
                         /(attractionParameter*attractionParameter))));
            const double total=electricForReportPower
                +magneticForReport.power;
            std::fprintf(stderr,
                "CREM_M1_SHARE t=%.12e a=%.12e E1=%.6e M1=%.6e share=%.6e "
                "|m|/mu=%.6e\n",
                simulatedTimeTotal,
                semiMajorAxisForLoss,electricForReportPower,
                magneticForReport.power,
                total>0.0?magneticForReport.power/total:0.0,
                (firstDipole+secondDipole).norm()
                    /std::max(firstMagneticMoment,1.0e-300));
        }
        const double expectedLossPerOrbit=isStochastic
            ?(electricPowerForLoss+magneticEmissionForLoss.power)
                 *period/reducedMass
            :0.0;
        if(isStochastic
           ?!(expectedLossPerOrbit>0.0)
           :(!(deltaEnergyPerOrbit<0.0)||!std::isfinite(deltaEnergyPerOrbit))) {
            // No measurable energy loss this orbit: with the reaction force
            // disabled (or below numerical noise), the orbit is not
            // secularly decaying, so there is nothing further to observe.
            result.calibrationOutcome=SimulationOutcome::ObservationLimit;
            result.calibrationSeconds=simulatedTimeTotal+measuredElapsed;
            result.calibrationSecondsLab=labFrameTimeTotal
                +gammaFromBeta(centreOfMassVelocity.norm()/c)*measuredElapsed;
            result.secularLossAbsent=true;
            return result;
        }

        // --- Skipped orbits, integrated with the known functional form ---
        //
        // Freezing dE/dorbit across the jump is a zeroth-order hold, and it is
        // wrong in a known direction: the orbit tightens, so the true loss per
        // orbit GROWS and the hold always underestimates it.  That is why the
        // jump had to stay within 3% of |E|.
        //
        // With u = -E and dipole radiation, P ~ a^-4 and T ~ a^(3/2) give
        // du/dn = B u^(5/2), whose exact solution is
        //
        //     u(n) = u0 (1 - s)^(-2/3),      s = (3/2) n du0/u0,
        //
        // and expanding it to first order in s returns exactly the frozen-rate
        // answer, so this is a resummation of the same measurement rather than
        // a different model.  B is still taken from THIS checkpoint's measured
        // loss; only the shape of the interpolation between measurements
        // changes.  The period follows T(n) = T0 (1 - s), so the elapsed time
        // integrates to T0 n (1 - s/2) instead of T0 n.
        //
        // Checked against the engine on a full trajectory: fitting
        // log(dE/E) against log(u) gives slope 1.4617 (1.4465 over the first
        // three quarters) where this form predicts 3/2, so the exponent is
        // right to within 3%.  The angular momentum is carried by the measured
        // ratio k = (dL/L)/(du/u), which came out between -0.454 and -0.490
        // over that same trajectory, i.e. far steadier than dL/dorbit itself;
        // L then follows L = L0 (u/u0)^k.
        const double energyMagnitude=std::abs(elements.specificEnergy);
        const double lossPerOrbit=isStochastic
            ?expectedLossPerOrbit:std::abs(deltaEnergyPerOrbit);
        int orbitsToSkip=1;
        // Audit 859: CREM_JUMP_ECCENTRIC_CAP=1 (deterministic models only)
        // caps the jump so the dipole eccentricity factor
        // f(e) = (1+e^2/2)/(1-e^2)^(5/2) moves by at most ~2% per checkpoint:
        // the envelope above freezes f at its start-of-checkpoint value, and
        // orbit-averaged dipole loss gives d ln f / d ln|E| = -g(e),
        // g = (3/4) e^2 [(1-e^2)/(1+e^2/2) + 5]/(1+e^2/2).  With d ln|E| ~
        // (2/3) J the cap is J <= 1.5*0.02/g.  Off: bit-identical.
        static const bool eccentricCap859=
            std::getenv("CREM_JUMP_ECCENTRIC_CAP")!=nullptr;
        double jumpCap859=maximumJumpParameter;
        if(eccentricCap859&&!isStochastic) {
            const double e2=std::max(0.0,std::min(0.999999,1.0
                +2.0*elements.specificEnergy*elements.specificAngularMomentum
                    *elements.specificAngularMomentum
                    /(attractionParameter*attractionParameter)));
            const double h=1.0+0.5*e2;
            const double g=0.75*e2*((1.0-e2)/h+5.0)/h;
            if(g>0.0) jumpCap859=std::min(maximumJumpParameter,1.5*0.02/g);
        }
        if(lossPerOrbit>0.0&&energyMagnitude>0.0) {
            const double requestedOrbits=jumpCap859*energyMagnitude
                /(1.5*lossPerOrbit);
            // Saturate while the value is still floating-point.  For a tiny
            // measured loss requestedOrbits can exceed INT_MAX or become +inf;
            // converting either value to int before clamp has undefined
            // behaviour.  The bounded value is always representable because
            // maxOrbitsSkippedAtOnce itself is an int.
            const double boundedOrbits=std::isfinite(requestedOrbits)
                ?std::clamp(requestedOrbits,1.0,
                    static_cast<double>(maxOrbitsSkippedAtOnce))
                :static_cast<double>(maxOrbitsSkippedAtOnce);
            orbitsToSkip=static_cast<int>(boundedOrbits);
        }
        if(isStochastic&&checkpointEndsAtPhoton) {
            if(!hazardRatePrimed) {
                // New orbit, rate unknown: measure it on one orbit first.
                orbitsToSkip=1;
            } else if(hazardPerOrbitPrevious>0.0) {
                const double remainingHazard=
                    stochasticSkipThreshold-stochasticSkipHazard;
                const double orbitsToThreshold=
                    std::ceil(remainingHazard/hazardPerOrbitPrevious);
                // SKIP TO THE PHOTON (audit 328).  The s_max cap above sizes
                // a skip by how far the CONTINUOUS loss may move the
                // envelope.  With the measured orbit's loss now paid out as
                // photons there is no continuous loss in this model: the
                // orbit is conservative between photons, so the cap only
                // chopped the wait for the next photon into s_max-sized
                // pieces -- each costing one mechanical orbit -- and made the
                // run depend on s_max.  Here the skip runs to the photon,
                // within maxOrbitsSkippedAtOnce like any other skip.
                // CREM_STOCHASTIC_SMAX_CAP=1 keeps the cap.
                static const bool keepStochasticCap=
                    std::getenv("CREM_STOCHASTIC_SMAX_CAP")!=nullptr;
                // Audit 1413: CREM_SKIP_TO_PHOTON_UNCAPPED (off by default)
                // lifts maxOrbitsSkippedAtOnce here, bounded only by 1e9
                // (int range), when no external magnetic field is on -- the
                // orbit between photons is conservative, a checkpoint costs
                // the same ~2.6 s whatever its length, and long-lived states
                // (2S in a weak E field, ~1e8 orbits) otherwise take hundreds
                // of checkpoints.  The B secular branch moves the orbit inside
                // a skip, so with B the cap stays.  The wave lock cap below
                // still applies.
                static const bool uncappedSkipToPhoton=
                    std::getenv("CREM_SKIP_TO_PHOTON_UNCAPPED")!=nullptr;
                const double skipToPhotonCap=(uncappedSkipToPhoton
                    &&!(gExternalMagneticField.squaredNorm()>0.0))
                    ?1.0e9:static_cast<double>(maxOrbitsSkippedAtOnce);
                if(photonOnlyOrbitCredit&&!keepStochasticCap
                   &&std::isfinite(orbitsToThreshold)
                   &&orbitsToThreshold>=1.0)
                    orbitsToSkip=static_cast<int>(std::min(orbitsToThreshold,
                        skipToPhotonCap));
                else if(std::isfinite(orbitsToThreshold)
                   &&orbitsToThreshold>=1.0
                   &&orbitsToThreshold<static_cast<double>(orbitsToSkip))
                    orbitsToSkip=static_cast<int>(orbitsToThreshold);
            }
        }
        // CREM_SKIP_CENSUS: the integer that the checkpoint stepping turns a
        // continuous loss rate into.  requestedOrbits carries the M1 share
        // (through lossPerOrbit), so an M1 difference of 1e-19 shifts it by
        // 1e-19 -- invisible, UNLESS the value sits near an integer boundary,
        // where truncation resolves that infinitesimal into a whole orbit.
        // That is the only discrete quantity left in this path, and printing
        // the pre-truncation float beside the integer is what decides whether
        // it is the one that separates the channels.
        // Hold mode (audit 351): no emission, so the step is not sized by the
        // (hypothetical) radiated loss -- that held eccentric orbits to a
        // few fs per 1200 s.  The spin-orbit transport sub-steps itself
        // (<= 0.05 rad), so the longest skip is safe.
        if(holdingAfterClosure) orbitsToSkip=maxOrbitsSkippedAtOnce;
        // Wave lock (audit 424): while n is more than 1e-3 off its rung and
        // the lock is actually moving it, at most 1/lambda orbits (one
        // e-fold) per checkpoint.  Below 1e-3 the start-of-checkpoint
        // placement errs by < 5e-3 of the offset's hazard share -- the
        // spin-exchange wander (1e-5) never triggers the cap -- and at a
        // half-integer (the repelling point, slope 0) nothing moves, so
        // nothing is capped.
        if(isStochastic&&waveLockOn()&&elements.specificEnergy<0.0
           &&waveLockRate()>0.0) {
            const double levelHere=std::sqrt(pairBindingEnergy(activePair)
                /(-elements.specificEnergy*reducedMass));
            const double offset=levelHere-std::round(levelHere);
            const double angularHere=
                elements.specificAngularMomentum*reducedMass/hbar;
            const double angularOffset=waveLockAngularOn()
                ?angularHere-waveLockAngularRung(angularHere):0.0;
            if((levelHere>=0.5&&std::abs(offset)>1.0e-3
                &&std::abs(std::sin(2.0*pi*offset))>1.0e-6)
               ||(std::abs(angularOffset)>1.0e-3
                  &&std::abs(std::sin(2.0*pi*angularOffset))>1.0e-6))
                orbitsToSkip=std::min(orbitsToSkip,std::max(1,
                    static_cast<int>(1.0/waveLockRate())));
        }
        if(std::getenv("CREM_SKIP_CENSUS")) {
            const double requested=(lossPerOrbit>0.0&&energyMagnitude>0.0)
                ?maximumJumpParameter*energyMagnitude/(1.5*lossPerOrbit):-1.0;
            // Eccentricity beside it, because larmorOrbitAveragedPower
            // carries dipoleEccentricityFactor(e) = (1+e^2/2)/(1-e^2)^(5/2),
            // which is the one input to lossPerOrbit that can move fast while
            // a and the period move at 1e-11.
            const double eccNow=std::sqrt(std::max(0.0,
                1.0+2.0*elements.specificEnergy
                *elements.specificAngularMomentum
                *elements.specificAngularMomentum
                /(attractionParameter*attractionParameter)));
            // Total SPIN along the orbital axis, in hbar.  This is the
            // reservoir the ramp is attributed to: opposite charges invert
            // the spin-moment relation, so para (S=0) has mu1 = +mu2 and
            // therefore S1 = -S2 -- net spin ZERO -- while ortho (S=1) has
            // mu1 = -mu2 and S1 = +S2, a net spin of 2*S1.  Printing it beside
            // the ORBITAL angular momentum is what turns "the transport
            // exchanges L with the spin" from an inference into a balance
            // that either closes or does not.
            const double gyro1=firstGyromagneticRatioOf();
            const double gyro2=secondGyromagneticRatioOf();
            const Vec3 spinSum=
                (gyro1!=0.0?firstDipole*(1.0/gyro1):Vec3{})
               +(gyro2!=0.0?secondDipole*(1.0/gyro2):Vec3{});
            const double spinAlongOrbit=
                dot(spinSum,angularMomentumDirection)/hbar;
            // The PROJECTION can move without any transfer, because Lhat
            // itself rotates.  |S| separates the two: precession preserves
            // each spin's magnitude, so a falling projection at constant |S|
            // is the axis turning, not angular momentum changing hands.
            const double spinMagnitude=spinSum.norm()/hbar;
            std::fprintf(stderr,
                "CREM_SKIP t=%.12e requested=%.17e skip=%d frac=%.6e "
                "ecc=%.17e loss=%.17e period=%.17e measured=%.17e "
                "S=%.17e Smag=%.17e Emag=%.17e Lx=%.17e Ly=%.17e Lz=%.17e Lorb=%.17e mm=%.17e\n",
                simulatedTimeTotal,requested,orbitsToSkip,
                requested>0.0?requested-std::floor(requested):-1.0,
                eccNow,lossPerOrbit,period,measuredElapsed,
                spinAlongOrbit,spinMagnitude,
                std::abs(elements.specificEnergy),
                angularMomentumDirection.x,angularMomentumDirection.y,
                angularMomentumDirection.z,
                elements.specificAngularMomentum*reducedMass/hbar,
                (firstDipole+secondDipole).norm()
                    /std::max(firstMagneticMoment,1.0e-300));
        }
        // CREM_SPIN_VECTORS (audit 333): the full moment vectors and the
        // orbit's orientation at this checkpoint, so the orbit-averaged
        // dipole-dipole energy (tensor and contact parts) can be computed
        // outside the engine -- the census above prints only projections.
        if(std::getenv("CREM_SPIN_VECTORS"))
            std::printf("CREM_SPINVEC t=%.12e a=%.12e e=%.12e "
                "m1=%.12e,%.12e,%.12e m2=%.12e,%.12e,%.12e "
                "L=%.12e,%.12e,%.12e P=%.12e,%.12e,%.12e\n",
                simulatedTimeTotal,
                attractionParameter/(2.0*std::abs(elements.specificEnergy)),
                std::sqrt(std::max(0.0,1.0+2.0*elements.specificEnergy
                    *elements.specificAngularMomentum
                    *elements.specificAngularMomentum
                    /(attractionParameter*attractionParameter))),
                firstDipole.x,firstDipole.y,firstDipole.z,
                secondDipole.x,secondDipole.y,secondDipole.z,
                angularMomentumDirection.x,angularMomentumDirection.y,
                angularMomentumDirection.z,
                periapsisDirection.x,periapsisDirection.y,
                periapsisDirection.z);
        // HIDDEN ANGULAR MOMENTUM BOOKED IN L (audit 562, default;
        // CREM_NO_HIDDEN_ANGULAR_MOMENTUM=1 restores 561).  The conserved
        // total is J = L + S + Delta J_hid (audit 456: the moments' hidden
        // momentum in the partner's field together with the field momentum).
        // The secular transport keeps L + S, the photon step gives the photon
        // exactly what L + S lose, and the spin-energy exchange moves the
        // orbit at fixed L -- none of them is told that Delta J_hid moves
        // with the orbit and the moments (466: 1.9e-5 hbar at o-Ps 2p -> 1s,
        // unbooked).  The mechanical path carries the matching force
        // -d(m x E)/dt / c^2 (audit 123); here, after each of those three
        // processes, the change of Delta J_hid is taken from the orbit:
        //   L' = L - (Delta J_hid(L', moments) - Delta J_hid before),
        // solved by fixed point (Delta J_hid depends on e and on the plane).
        // The periapsis follows the plane.  Order alpha^2 hbar; the moments
        // are not touched.
        // CANONICAL L (audit 637, default; CREM_HIDDEN_J_MECHANICAL=1 restores
        // the booking above, 562-636).  The preparation sets the stored L to
        // the label, and the contact density, the level energies and the
        // labels all read it; the photon takes hbar L^ from it and the
        // transport keeps L + S.  So the stored L is the label-carrying
        // L_can = L_mech + Delta J_hid, and L_can + S is the conserved total
        // with no booking at all -- booking Delta J_hid into it counted the
        // hidden part twice: the 1S reached by a cascade sat at hbar/2
        // shifted by -1.9e-5 ... +1.1e-5 hbar with J' and the path (636),
        // the prepared 1S did not, and tau differed by up to 4.5e-5.
        static const bool bookHiddenJ=
            std::getenv("CREM_NO_HIDDEN_ANGULAR_MOMENTUM")==nullptr
            &&std::getenv("CREM_HIDDEN_J_MECHANICAL")!=nullptr;
        const auto hiddenJOf=[&](double Espec,double Lspec,const Vec3& axis,
                const Vec3& peri,const Vec3& m1,const Vec3& m2)->Vec3{
            if(!(Espec<0.0)||!(Lspec>0.0)||!(axis.norm()>0.0)) return {};
            const double semi=attractionParameter/(2.0*std::abs(Espec));
            const double e2=1.0+2.0*Espec*Lspec*Lspec
                /(attractionParameter*attractionParameter);
            return hiddenAngularMomentumOrbitAveraged(semi,
                std::min(0.999999,std::sqrt(std::max(0.0,e2))),
                axis,peri,m1,m2);
        };
        const auto hiddenJNow=[&](){
            return hiddenJOf(elements.specificEnergy,
                elements.specificAngularMomentum,angularMomentumDirection,
                periapsisDirection,firstDipole,secondDipole);
        };
        // MIDPOINT MAGNITUDE (audit 635; CREM_HIDDEN_J_ENDPOINT=1 restores).
        // Delta J_hid carries a part c L^ that turns with the orbit; booked
        // after a transport half in which L^ turned by theta, the vector update
        // L' - c (L^' - L^) shortens |L| by c (1 - cos theta) every time (633:
        // ~-1e-11 hbar per orbit), where the continuous exchange is
        // perpendicular to L.  With the direction before the process given,
        // |L| is set to |L'| - Delta J_hid . L^_mid (zero for the co-rotating
        // part), the direction kept from the vector update.
        static const bool hiddenEndpoint=
            std::getenv("CREM_HIDDEN_J_ENDPOINT")!=nullptr;
        const auto bookHiddenAngularMomentum=[&](const Vec3& hiddenBefore,
                                                 const char* where,
                                                 const Vec3& axisBefore=Vec3{}){
            if(!bookHiddenJ) return;
            const Vec3 orbital0=angularMomentumDirection
                *(elements.specificAngularMomentum*reducedMass);
            Vec3 change=hiddenJNow()-hiddenBefore;
            if(!(change.norm()>0.0)||!(orbital0.norm()>0.0)) return;
            for(int it=0;it<6;++it) {
                const Vec3 orbitalOld=angularMomentumDirection
                    *(elements.specificAngularMomentum*reducedMass);
                const Vec3 orbital=orbital0-change;
                const double norm=orbital.norm();
                if(!(norm>0.0)) return;
                periapsisDirection=transportOrbitPlaneDirection(
                    periapsisDirection,orbitalOld,orbital);
                angularMomentumDirection=orbital/norm;
                elements.specificAngularMomentum=norm/reducedMass;
                const Vec3 next=hiddenJNow()-hiddenBefore;
                const double moved=(next-change).norm();
                change=next;
                if(moved<=1.0e-15*hbar) break;
            }
            if(!hiddenEndpoint&&axisBefore.norm()>0.0) {
                const Vec3 mid=axisBefore/axisBefore.norm()+orbital0/orbital0.norm();
                if(mid.norm()>0.0) {
                    const double target=orbital0.norm()-dot(change,mid/mid.norm());
                    if(target>0.0) elements.specificAngularMomentum=target/reducedMass;
                }
            }
            const double movedHbar=change.norm()/hbar;
            result.hiddenAngularBookedHbar+=movedHbar;
            result.hiddenAngularLargestHbar=std::max(
                result.hiddenAngularLargestHbar,movedHbar);
            ++result.hiddenAngularBookings;
            if(std::getenv("CREM_DEBUG_HIDDEN_J")) {
                const Vec3 orbital=angularMomentumDirection
                    *(elements.specificAngularMomentum*reducedMass);
                // closure of L + Delta J_hid across the booking (the spins
                // are untouched here): (L' - L) + (Delta J_hid' - before)
                std::fprintf(stderr,"HIDDEN_J %s t %.9e |dJhid|/hbar %.6e"
                    " |dL+dJhid - dJhid_proc|/hbar %.3e |Jhid|/hbar %.6e\n",
                    where,simulatedTimeTotal,movedHbar,
                    ((orbital-orbital0)+change).norm()/hbar,
                    hiddenJNow().norm()/hbar);
            }
        };
        // SPIN-COUPLING ENERGY EXCHANGE (audit 334, default; opt out with
        // CREM_NO_SPIN_ENERGY_EXCHANGE=1).  Between photons the secular
        // transport conserves J = L + S1 + S2 but froze the orbital energy
        // while the moments precessed, so the dipole-dipole energy U moved
        // unbooked: 0.55 meV (8e-5 of the binding) for para before its first
        // photon on audit 333's case, 0.005 meV for ortho -- the order of the
        // para/ortho differences the model measures.  Now E_orb + U is held
        // fixed: every change of the orbit-averaged U since the previous
        // checkpoint (precession or photon alike) is taken from the orbit's
        // energy at fixed L.  Where that would push the orbit below the
        // circular floor for its L (e^2 < 0 -- a circle cannot lose energy
        // at fixed L), only the allowed part is applied and the rest is
        // carried to the next checkpoint (spinEnergyPendingJoules).
        if(isStochastic&&spinEnergyExchange
           &&elements.specificEnergy<0.0
           &&elements.specificAngularMomentum>0.0) {
            const Vec3 hiddenBeforeExchange=bookHiddenJ?hiddenJNow():Vec3{};
            const double semiMajorAxisHere=attractionParameter
                /(2.0*std::abs(elements.specificEnergy));
            const double eccentricityNow=std::sqrt(std::max(0.0,1.0
                +2.0*elements.specificEnergy
                    *elements.specificAngularMomentum
                    *elements.specificAngularMomentum
                    /(attractionParameter*attractionParameter)));
            const double dipoleEnergy=psEigenLevelEnergyHeld()   // audit 655
                ?gPsFieldEigen.levelEnergy
                :levelEnergyBeyondBohr(
                semiMajorAxisHere,std::min(eccentricityNow,0.999999),
                angularMomentumDirection,periapsisDirection,
                firstDipole,secondDipole,
                elements.specificAngularMomentum*reducedMass)
                -(psTransportLevelEnergy()?transportLevelCorrection:0.0);   // 657
            if(dipoleEnergyPrimed&&std::isfinite(dipoleEnergy)) {
                const double owed=(dipoleEnergy-previousDipoleEnergy)
                    +result.spinEnergyPendingJoules;
                // Never RAISE the energy by clamping: the spin-orbit
                // transport can leave L slightly above the circular value
                // for this energy (e^2 < 0 already), and clamping to that
                // floor injected energy -- 4 meV on a circular ortho run in
                // the first version of this block (audit 334).
                const double floorSpecific=std::min(elements.specificEnergy,
                    -attractionParameter*attractionParameter
                    /(2.0*elements.specificAngularMomentum
                        *elements.specificAngularMomentum));
                double target=elements.specificEnergy-owed/reducedMass;
                result.spinEnergyPendingJoules=0.0;
                if(target<floorSpecific) {
                    result.spinEnergyPendingJoules=
                        (floorSpecific-target)*reducedMass;
                    target=floorSpecific;
                    ++result.spinEnergyClamps;
                }
                if(target<0.0) {
                    result.spinEnergyCreditedJoules+=
                        (elements.specificEnergy-target)*reducedMass;
                    elements.specificEnergy=target;
                }
                bookHiddenAngularMomentum(hiddenBeforeExchange,"exchange");
            }
            if(std::isfinite(dipoleEnergy)) {
                previousDipoleEnergy=dipoleEnergy;
                dipoleEnergyPrimed=true;
            }
            if(std::getenv("CREM_SPIN_VECTORS"))
                std::printf("CREM_SPINENERGY t=%.12e U=%.12e credited=%.12e "
                    "pending=%.12e clamps=%llu\n",simulatedTimeTotal,
                    dipoleEnergy,result.spinEnergyCreditedJoules,
                    result.spinEnergyPendingJoules,result.spinEnergyClamps);
        }
        // PATH-MEMORY WAVE LOCK (audit 424, opt-in: CREM_WAVE_LOCK=1).
        // The orbit-averaged form of the de Broglie path-memory wave of the
        // prototypes (audits 411-419), theory 412 with the Bohr phase
        // phi_c = pi:
        //
        //     dn/dN = -lambda (1-q)^2/(2 pi q) F(2 pi n),
        //     F(theta) = q sin theta / (1 - 2 q cos theta + q^2),
        //
        // per orbit N, q = exp(-1/tau) from the memory length tau [orbits]
        // and lambda the linear relaxation rate per orbit near a rung, so
        // n = J/hbar is attracted to the nearest integer and repelled from
        // half-integers.  Between photons the motion is conservative here,
        // so the rungs sit exactly at J = n hbar whatever the strength
        // (412: the scale moves only the speed of the lock).  The lock acts
        // on J at fixed L, i.e. on the radial action, and is applied over
        // this checkpoint's orbits at its start -- the same first-order
        // placement as the spin energy exchange just above, whose drift of n
        // (~1e-5, audit 355) is what it removes between photons.  The energy
        // it moves is the wave's (an external reservoir in the prototypes)
        // and is booked in waveLockWorkJoules, not in the radiated total.
        //
        // What it replaces: import 5 (integer n at the start) -- any start
        // falls to the nearest rung before its first photon.  What it does
        // NOT replace: the photon's quantum E(n) - E(n - k) (import 1, part
        // ii): a classical k hbar omega photon followed by the lock lands in
        // the wrong basin for k >= 2 (from n = 3, k = 2 ends at J = 1.96 ->
        // n = 2, not 1), reversing the 3p branching.
        // CREM_WAVE_LOCK_RATE = lambda (default 1e-3 per orbit),
        // CREM_WAVE_LOCK_MEMORY = tau (default 3 orbits); while n is off its
        // rung the checkpoint is capped at 1/lambda orbits (below), so the
        // relaxation is followed by measured orbits instead of being booked
        // at the start orbit's period and hazard for a whole 2e5-orbit skip.
        if(isStochastic&&waveLockOn()&&elements.specificEnergy<0.0
           &&orbitsToSkip>0) {
            const double lockRate=waveLockRate();
            const double lockMemory=waveLockMemory();
            const double bindingScale=pairBindingEnergy(activePair);
            const double binding=-elements.specificEnergy*reducedMass;
            const double levelBefore=std::sqrt(bindingScale/binding);
            // Below n = 1/2 the nearest rung would be n = 0, which is not a
            // state; the lock does not act there.
            if(levelBefore>=0.5&&lockRate>0.0&&lockMemory>0.0) {
                const double q=std::exp(-1.0/lockMemory);
                const double gain=lockRate*(1.0-q)*(1.0-q)/(2.0*pi*q);
                const auto slope=[&](double n){
                    const double theta=2.0*pi*n;
                    return -gain*q*std::sin(theta)
                        /(1.0-2.0*q*std::cos(theta)+q*q);
                };
                const double orbits=static_cast<double>(orbitsToSkip);
                double level=levelBefore;
                if(lockRate*orbits>50.0
                   &&std::abs(levelBefore-std::round(levelBefore))<0.5) {
                    level=std::round(levelBefore);
                } else {
                    // RK4 in N, step lambda h <= 0.05.
                    const int steps=std::max(1,static_cast<int>(
                        std::ceil(lockRate*orbits/0.05)));
                    const double h=orbits/static_cast<double>(steps);
                    for(int i=0;i<steps;++i) {
                        const double k1=slope(level);
                        const double k2=slope(level+0.5*h*k1);
                        const double k3=slope(level+0.5*h*k2);
                        const double k4=slope(level+h*k3);
                        level+=h*(k1+2.0*k2+2.0*k3+k4)/6.0;
                    }
                }
                // Fixed L: n cannot fall below L/hbar (the circle).
                const double angularHbar=
                    elements.specificAngularMomentum*reducedMass/hbar;
                level=std::max(level,angularHbar);
                if(level!=levelBefore) {
                    const double target=-bindingScale/(level*level)
                        /reducedMass;
                    result.waveLockWorkJoules+=
                        (target-elements.specificEnergy)*reducedMass;
                    result.waveLockLargestShift=std::max(
                        result.waveLockLargestShift,
                        std::abs(level-levelBefore));
                    ++result.waveLockApplications;
                    elements.specificEnergy=target;
                    if(std::abs(level-levelBefore)>1.0e-6)
                        hazardRatePrimed=false;
                }
                if(std::getenv("CREM_DEBUG_WAVE_LOCK"))
                    std::fprintf(stderr,"WAVE_LOCK t=%.9e orbits=%d"
                        " n_before=%.12f n_after=%.12f L_hbar=%.9f"
                        " work_J=%.9e\n",simulatedTimeTotal,orbitsToSkip,
                        levelBefore,level,angularHbar,
                        result.waveLockWorkJoules);
                // LANGER ATTRACTOR (audit 453; on with the lock, off with
                // CREM_WAVE_LOCK_NO_L).  The same averaged wave law on
                // X = L/hbar with the Maslov phase of the angular loop:
                //   dX/dN = -lambda (1-q)^2/(2 pi q) F(2 pi (X - 1/2)),
                // rungs at L = (l + 1/2) hbar -- what import 6 (the Langer
                // start) writes in by hand.  L moves at fixed energy (only
                // e changes; n stays on its rung), never above the circle
                // (L <= n - 1/2 on the lattice) and never below 1/2; the
                // angular momentum is the wave's and is booked in
                // waveLockAngularHbar.  The spin-orbit transport (which keeps
                // J = L + S) is not told -- the wave is an external reservoir.
                if(waveLockAngularOn()) {
                    const double angularBefore=
                        elements.specificAngularMomentum*reducedMass/hbar;
                    if(angularBefore>0.0) {
                        double X=angularBefore;
                        const auto slopeL=[&](double x){ return slope(x-0.5); };
                        if(lockRate*orbits>50.0
                           &&std::abs(std::sin(2.0*pi*(X-0.5)))>1.0e-6) {
                            X=waveLockAngularRung(X);
                        } else {
                            const int steps=std::max(1,static_cast<int>(
                                std::ceil(lockRate*orbits/0.05)));
                            const double h=orbits/static_cast<double>(steps);
                            for(int i=0;i<steps;++i) {
                                const double k1=slopeL(X);
                                const double k2=slopeL(X+0.5*h*k1);
                                const double k3=slopeL(X+0.5*h*k2);
                                const double k4=slopeL(X+h*k3);
                                X+=h*(k1+2.0*k2+2.0*k3+k4)/6.0;
                            }
                        }
                        X=std::clamp(X,0.5,std::max(0.5,level-0.5));
                        // OPTION (audit 455): book Delta L in the spins, J = L + S
                        // kept as a vector.  |S| fixed; L turns in the (J, L)
                        // plane so that L' + S' = J (triangle |L'|, |S|, |J|);
                        // both moments turn rigidly with S (the angle between
                        // them -- and w -- unchanged), the periapsis turns with
                        // L.  No triangle (singlet, S ~ 0): the wave takes it.
                        static const bool toSpins=
                            std::getenv("CREM_WAVE_LOCK_L_TO_SPINS")!=nullptr;
                        bool spinsTookIt=false;
                        if(toSpins&&X!=angularBefore
                           &&firstDipole.norm()>0.0&&secondDipole.norm()>0.0) {
                            const double sg1=firstCharge<0.0?-1.0:1.0;
                            const double sg2=secondCharge<0.0?-1.0:1.0;
                            const Vec3 S=firstDipole*(sg1*0.5*hbar/firstDipole.norm())
                                +secondDipole*(sg2*0.5*hbar/secondDipole.norm());
                            const double Sn=S.norm();
                            const Vec3 Lhat=angularMomentumDirection
                                *(1.0/angularMomentumDirection.norm());
                            // Audit 456: the hidden angular momentum of the
                            // moments is part of the conserved total.
                            static const bool hiddenJ=
                                std::getenv("CREM_NO_HIDDEN_ANGULAR_MOMENTUM")==nullptr
                                &&std::getenv("CREM_HIDDEN_J_MECHANICAL")!=nullptr;  // audit 637
                            const double kSpec=attractionParameter;
                            const auto eccOf=[&](double Lspec){
                                return std::min(0.999999,std::sqrt(std::max(0.0,1.0
                                    +2.0*elements.specificEnergy*Lspec*Lspec/(kSpec*kSpec)))); };
                            const double semiHere=kSpec/(2.0*std::abs(elements.specificEnergy));
                            const Vec3 dJ0=hiddenJ?hiddenAngularMomentumOrbitAveraged(semiHere,
                                eccOf(angularBefore*hbar/reducedMass),Lhat,periapsisDirection,
                                firstDipole,secondDipole):Vec3{};
                            const Vec3 Jtotal=Lhat*(angularBefore*hbar)+S+dJ0;
                            Vec3 dJguess=dJ0;
                            Vec3 Jv=Jtotal-dJguess;
                            double Jn=Jv.norm(); const double Ln=X*hbar;
                            double cosA=(Ln*Ln+Jn*Jn-Sn*Sn)/(2.0*Ln*Jn);
                            // fixed point: Delta J depends on the new orientation and e
                            for(int it=0;it<6&&hiddenJ&&Sn>0.5*hbar&&Jn>0.0&&std::abs(cosA)<=1.0;++it) {
                                const Vec3 Jh=Jv*(1.0/Jn);
                                Vec3 ax=cross(Jh,Lhat); if(ax.norm()<1.0e-12) ax=cross(Jh,
                                    periapsisDirection.norm()>0.0?periapsisDirection:Vec3{1,0,0});
                                ax=ax*(1.0/ax.norm());
                                const Vec3 Lh2=rotateDipoleByAngularVelocity(Jh,ax*std::acos(cosA),1.0);
                                const Vec3 S2t=Jv-Lh2*Ln, shh=S*(1.0/Sn), sh2t=S2t*(1.0/S2t.norm());
                                Vec3 a2=cross(shh,sh2t); const double sb=a2.norm();
                                Vec3 m1t=firstDipole, m2t=secondDipole;
                                if(sb>1.0e-15){ a2=a2*(1.0/sb); const double an=std::atan2(sb,dot(shh,sh2t));
                                    m1t=rotateDipoleByAngularVelocity(firstDipole,a2*an,1.0);
                                    m2t=rotateDipoleByAngularVelocity(secondDipole,a2*an,1.0); }
                                Vec3 a3=cross(Lhat,Lh2); const double sc=a3.norm(); Vec3 pt=periapsisDirection;
                                if(sc>1.0e-15){ a3=a3*(1.0/sc); pt=rotateDipoleByAngularVelocity(periapsisDirection,a3*std::atan2(sc,dot(Lhat,Lh2)),1.0); }
                                dJguess=hiddenAngularMomentumOrbitAveraged(semiHere,eccOf(Ln/reducedMass),Lh2,pt,m1t,m2t);
                                Jv=Jtotal-dJguess; Jn=Jv.norm(); cosA=(Ln*Ln+Jn*Jn-Sn*Sn)/(2.0*Ln*Jn);
                            }
                            if(Sn>0.5*hbar&&Jn>0.0&&std::abs(cosA)<=1.0) {
                                const Vec3 Jhat=Jv*(1.0/Jn);
                                Vec3 axis=cross(Jhat,Lhat);
                                if(axis.norm()<1.0e-12) axis=cross(Jhat,
                                    periapsisDirection.norm()>0.0?periapsisDirection:Vec3{1,0,0});
                                axis=axis*(1.0/axis.norm());
                                const Vec3 Lhat2=rotateDipoleByAngularVelocity(
                                    Jhat,axis*std::acos(cosA),1.0);
                                const Vec3 S2=Jv-Lhat2*Ln;
                                // rotation taking S to S2 (same length), applied to both moments
                                const Vec3 sh=S*(1.0/Sn), sh2=S2*(1.0/S2.norm());
                                Vec3 ax2=cross(sh,sh2); const double sinB=ax2.norm();
                                const double angB=std::atan2(sinB,dot(sh,sh2));
                                if(sinB>1.0e-15) {
                                    ax2=ax2*(1.0/sinB);
                                    firstDipole=rotateDipoleByAngularVelocity(firstDipole,ax2*angB,1.0);
                                    secondDipole=rotateDipoleByAngularVelocity(secondDipole,ax2*angB,1.0);
                                }
                                // periapsis turns with L
                                Vec3 ax3=cross(Lhat,Lhat2); const double sinC=ax3.norm();
                                if(sinC>1.0e-15) {
                                    ax3=ax3*(1.0/sinC);
                                    periapsisDirection=rotateDipoleByAngularVelocity(
                                        periapsisDirection,ax3*std::atan2(sinC,dot(Lhat,Lhat2)),1.0);
                                }
                                angularMomentumDirection=Lhat2;
                                result.waveLockAngularToSpinsHbar+=X-angularBefore;
                                spinsTookIt=true;
                                if(std::getenv("CREM_DEBUG_WAVE_LOCK")) {
                                    const Vec3 Snew=firstDipole*(sg1*0.5*hbar/firstDipole.norm())
                                        +secondDipole*(sg2*0.5*hbar/secondDipole.norm());
                                    const Vec3 dJnew=hiddenJ?hiddenAngularMomentumOrbitAveraged(semiHere,
                                        eccOf(Ln/reducedMass),Lhat2,periapsisDirection,firstDipole,secondDipole):Vec3{};
                                    const Vec3 Jnew=Lhat2*Ln+Snew+dJnew;
                                    std::fprintf(stderr,"WAVE_LOCK_L_SPINS |J_total| %.12e -> %.12e"
                                        " |Jvec diff|/hbar %.3e |S|/hbar %.9f -> %.9f |hiddenJ|/hbar %.4e -> %.4e\n",
                                        Jtotal.norm()/hbar,Jnew.norm()/hbar,(Jnew-Jtotal).norm()/hbar,
                                        Sn/hbar,Snew.norm()/hbar,dJ0.norm()/hbar,dJnew.norm()/hbar);
                                }
                            } else ++result.waveLockSpinFallbacks;
                        }
                        if(X!=angularBefore) {
                            if(!spinsTookIt) result.waveLockAngularHbar+=X-angularBefore;
                            result.waveLockLargestAngularShift=std::max(
                                result.waveLockLargestAngularShift,
                                std::abs(X-angularBefore));
                            elements.specificAngularMomentum=
                                X*hbar/reducedMass;
                            if(std::abs(X-angularBefore)>1.0e-6)
                                hazardRatePrimed=false;
                        }
                        if(std::getenv("CREM_DEBUG_WAVE_LOCK"))
                            std::fprintf(stderr,"WAVE_LOCK_L L_before=%.12f"
                                " L_after=%.12f moved_hbar=%.9e\n",
                                angularBefore,X,result.waveLockAngularHbar);
                    }
                }
                // NUTATION LOCK (audit 703; opt-in CREM_WAVE_LOCK_J=1): the same averaged wave law on
                // X = |(l + 1/2) L^ + s^| -- rule Q's lengths, s^ = sign(q) m^ of the lighter particle --
                // with rungs at the integers k = j + 1/2 = l, l + 1; its repelling point X = l + 1/2 is
                // rule Q's threshold cos(L, s) = -1/(2l + 1), so the basins are rule Q's.  The lighter
                // moment turns in the (L^, s^) plane at fixed |m|; the change of the classical energy
                // (level energy beyond Bohr + its Zeeman energy) is the wave's, as for 424/453.
                static const bool lockJ=std::getenv("CREM_WAVE_LOCK_J")!=nullptr;
                if(lockJ&&!particleAntiparticlePair()&&!gSingletSpinTransport
                   &&std::abs(firstMass-secondMass)>1.0e-9*firstMass) {
                    const bool firstLight=firstMass<secondMass;
                    Vec3& light=firstLight?firstDipole:secondDipole;
                    const double sgnLight=(firstLight?firstCharge:secondCharge)<0.0?-1.0:1.0;
                    const double Lnow=elements.specificAngularMomentum*reducedMass/hbar;
                    const double mn=light.norm(), an=angularMomentumDirection.norm();
                    if(Lnow>=1.0-1.0e-9&&mn>0.0&&an>0.0) {
                        const int l=std::max(1,static_cast<int>(std::lround(Lnow-0.5)));
                        const double Ll=l+0.5;
                        const Vec3 Lhat=angularMomentumDirection*(1.0/an);
                        const Vec3 sHat=light*(sgnLight/mn);
                        const double cs=std::clamp(dot(Lhat,sHat),-1.0,1.0);
                        const double before=std::sqrt(Ll*Ll+1.0+2.0*Ll*cs);
                        double X=before;
                        if(lockRate*orbits>50.0&&std::abs(std::sin(2.0*pi*X))>1.0e-6) {
                            X=std::round(X);
                        } else {
                            const int steps=std::max(1,static_cast<int>(std::ceil(lockRate*orbits/0.05)));
                            const double h=orbits/static_cast<double>(steps);
                            for(int i=0;i<steps;++i) {
                                const double k1=slope(X), k2=slope(X+0.5*h*k1);
                                const double k3=slope(X+0.5*h*k2), k4=slope(X+h*k3);
                                X+=h*(k1+2.0*k2+2.0*k3+k4)/6.0;
                            }
                        }
                        const Vec3 perp=sHat-Lhat*cs;
                        const double pn=perp.norm();
                        if(X!=before&&pn>1.0e-12) {
                            const double cn=std::clamp((X*X-Ll*Ll-1.0)/(2.0*Ll),-1.0,1.0);
                            const double semiHere=attractionParameter/(2.0*std::abs(elements.specificEnergy));
                            const double eccHere=std::min(0.999999,std::sqrt(std::max(0.0,1.0
                                +2.0*elements.specificEnergy*elements.specificAngularMomentum
                                *elements.specificAngularMomentum/(attractionParameter*attractionParameter))));
                            const auto classical=[&](){
                                return levelEnergyBeyondBohr(semiHere,eccHere,angularMomentumDirection,
                                    periapsisDirection,firstDipole,secondDipole,Lnow*hbar)
                                    -dot(light,gExternalMagneticField);
                            };
                            const double energyBefore=classical();
                            light=(Lhat*cn+perp*(std::sqrt(std::max(0.0,1.0-cn*cn))/pn))*(sgnLight*mn);
                            result.waveLockWorkJoules+=classical()-energyBefore;
                            if(std::abs(X-before)>1.0e-6) hazardRatePrimed=false;
                            if(std::getenv("CREM_DEBUG_WAVE_LOCK"))
                                std::fprintf(stderr,"WAVE_LOCK_J t=%.9e orbits=%d X_before=%.12f X_after=%.12f"
                                    " cos_before=%.9f cos_after=%.9f\n",simulatedTimeTotal,orbitsToSkip,before,X,cs,cn);
                        }
                    }
                }
            }
        }
        if(isStochastic) {
            integrateAnnihilationTo(simulatedTimeTotal);
            annihilationRateHeld=currentAnnihilationRate();
            if(!(simulatedTimeTotal>0.0)&&elements.specificEnergy<0.0)
                result.annihilationContactDensityAtStart=contactDensityNow();
        }
        orbitsToSkipPrevious=orbitsToSkip;
        const double jumpParameter=std::min(
            1.5*static_cast<double>(orbitsToSkip)*lossPerOrbit/energyMagnitude,
            maximumJumpParameter);
        const double energyGrowth=std::pow(1.0-jumpParameter,-2.0/3.0);
        const double updatedEnergyMagnitude=energyMagnitude*energyGrowth;
        // THE ENVELOPE SHAPE APPLIES TO THE CONTINUOUS MODELS ONLY, and
        // this is the first of six places that has to say so.  The
        // resummed envelope u(n)=u0(1-s)^(-2/3) describes an orbit that
        // SINKS while it radiates, so its period shrinks across the skip
        // and orbitsToSkip orbits take less than orbitsToSkip*period.  The
        // factor (1-s/2) is that shortening.
        //
        // stochasticElectricDipole has no continuous reaction force at all:
        // between photons the pair moves on the bare mutual Lorentz-force
        // trajectory, exactly conserving energy (see the enum's own comment
        // in electrodynamics.hpp).  Measured directly -- CREM_SKIP_CENSUS
        // over a default trajectory shows the semi-major axis flat to five
        // digits for nine consecutive checkpoints, then one photon moving it
        // by a factor of four.  So for this model the orbit does NOT sink
        // within a skip, the period does NOT shrink, and every envelope
        // shape below is a step-dependent error rather than a correction.
        //
        // What it cost: the collapse time was not converged in s at all,
        // running monotonically and still climbing at the finest step,
        // because a coarser step both shortened every checkpoint and
        // inflated its hazard.  Both scans, before and after, are the table
        // at maximumJumpParameter, which carries the configuration stamp;
        // they are NOT repeated here.  A second unstamped copy of a
        // convergence table is exactly how the 124 ps table survived a
        // change of defaults, so this site points at the stamped one
        // instead of duplicating it.
        // Audit 860: CREM_JUMP_ECCENTRIC_SHAPE=1 (deterministic models only)
        // keeps the jump but stops freezing the dipole eccentricity factor
        // f(e) = (1+e^2/2)/(1-e^2)^(5/2) across it: e(a) follows the
        // orbit-averaged invariant a(1-e^2)/e^(4/3) from this checkpoint's
        // (a0, e0), the time is the frozen envelope times the mean of
        // f(e0)/f(e) over a uniform grid in a^3 (du/dt ~ u^4 f, u = |E| ~ 1/a),
        // and L follows the same invariant (see the deterministic branch
        // below).  Audit 861: default ON; CREM_JUMP_ECCENTRIC_SHAPE_LEGACY=1
        // restores the frozen envelope (pre-861) bit for bit.
        static const bool eccentricShape860=
            std::getenv("CREM_JUMP_ECCENTRIC_SHAPE_LEGACY")==nullptr;
        double shapeTimeFactor860=1.0, shapeAngularFactor860=1.0;
        if(eccentricShape860&&!isStochastic&&jumpParameter>0.0) {
            const double e2s=std::max(0.0,std::min(0.999999,1.0
                +2.0*elements.specificEnergy*elements.specificAngularMomentum
                    *elements.specificAngularMomentum
                    /(attractionParameter*attractionParameter)));
            const double es=std::sqrt(e2s);
            const double a0s=attractionParameter/(2.0*energyMagnitude);
            const double a1s=attractionParameter/(2.0*energyMagnitude*energyGrowth);
            if(es>1.0e-9&&a1s<a0s) {
                const auto fecc=[](double e){ const double q=e*e;
                    return (1.0+0.5*q)/std::pow(1.0-q,2.5); };
                const double f0=fecc(es);
                const double w0=a0s*a0s*a0s, w1=a1s*a1s*a1s;
                constexpr int panels=16;
                double sum=0.0;
                for(int i=0;i<=panels;++i) {
                    const double w=w0+(w1-w0)*static_cast<double>(i)/panels;
                    const double ei=dipoleCircularizingEccentricity(a0s,es,std::cbrt(w));
                    const double weight=(i==0||i==panels)?1.0:((i%2)?4.0:2.0);
                    sum+=weight*f0/fecc(ei);
                }
                shapeTimeFactor860=sum/(3.0*panels);
                const double e1s=dipoleCircularizingEccentricity(a0s,es,a1s);
                shapeAngularFactor860=std::sqrt(a1s*(1.0-e1s*e1s)/(a0s*(1.0-e2s)));
            }
        }
        const double checkpointProperTime=
            measuredElapsed*static_cast<double>(orbitsToSkip)
            *(isStochastic?1.0:(1.0-0.5*jumpParameter))*shapeTimeFactor860;
        // Symmetric operator split for the slow checkpoint: half of the
        // conservative spin-orbit transport, the complete radiative/photon
        // update below, then the other conservative half.  A whole
        // spin-orbit step after radiation is only first-order in the coupling
        // between the two sectors and lets the entire checkpoint's photon
        // hazard see a stale orbital plane.
        // The transport's duration is a PARAMETER, not half the checkpoint.
        // The symmetric split gives each half 0.5*checkpointProperTime on the
        // assumption that the radiation between them is a perturbation.  It
        // is not: one photon here can take the semi-major axis down by a
        // factor of eight, and the orbital period with it by a factor of
        // twenty, so a second half sized for the OLD orbit runs the new one
        // for twenty times the precession it should see.
        //
        // Measured (CREM_LS_BALANCE, seed 42, para), the damage sits entirely
        // in the half-step that follows a photon and scales with how far that
        // photon moved the orbit:
        //
        //     a x 0.333 (photon 1)   dL/L = 0.0003
        //     a x 0.224 (photon 2)   dL/L = 0.0185
        //     a x 0.130 (photon 3)   dL/L = 1.1886   <- L more than doubles
        //
        // Every other half-step of the 122 in that trajectory moves L by
        // 1e-5..1e-4 relative.  So the second half is given the proper time
        // that actually FOLLOWS the last photon, which is what the lab-frame
        // block above already computes for its own purposes.
        const auto advanceSpinOrbitHalf=[&](double semiMajorAxis,
                                            double elapsedTime) {
            const Vec3 tiltProbeDipoleBefore=firstDipole;
            const Vec3 tiltProbeAxisBefore=angularMomentumDirection;
            const Vec3 hiddenBeforeHalf=bookHiddenJ?hiddenJNow():Vec3{};
            const SecularSpinOrbitState input{
                angularMomentumDirection
                    *(elements.specificAngularMomentum*reducedMass),
                firstDipole,secondDipole,zeroPointPhase,
                periapsisDirection};
            // Audit 656 (diagnostic): candidate energies before and after
            // the half-step (a and the orbit's energy are fixed in it).
            static const bool transportEnergyPrint=
                std::getenv("CREM_DEBUG_TRANSPORT_ENERGY")!=nullptr;
            struct TransportEnergies { double Ueng,Ucl,Zs,Zorb,Ftr,Fsc,L,J,Hfs,Hhfs,Huz,perp,Hint,FtrZ; int k; bool hValid; };
            const auto transportEnergies=[&](const Vec3& Lv,const Vec3& d1,
                    const Vec3& d2,const Vec3& peri,double phase) {
                TransportEnergies t{};
                const double Ln=Lv.norm();
                const Vec3 Lh=Lv*(1.0/Ln);
                const double ecc=std::min(0.999999,std::sqrt(std::max(0.0,
                    1.0-Ln*Ln/(reducedMass*pairCoulombStrength*semiMajorAxis))));
                t.Ueng=levelEnergyBeyondBohr(semiMajorAxis,ecc,Lh,peri,d1,d2,Ln);
                t.Ucl=orbitAveragedDipoleEnergy(semiMajorAxis,ecc,Lh,peri,d1,d2)
                    +levelFineStructureEnergy(semiMajorAxis,Ln);
                t.Zs=-dot(d1+d2,gExternalMagneticField);
                t.Zorb=dot(secularLarmorAngularVelocity(),Lv);
                const auto base=orbitAveragedBmtAngularVelocities(semiMajorAxis,
                    Lv,d1,d2,reducedMass,phase,peri);
                t.FtrZ=std::numeric_limits<double>::quiet_NaN();
                t.Ftr=base.valid?positroniumTransportEnergy(semiMajorAxis,Lv,d1,d2,
                    base.firstExternal,base.secondExternal,&t.FtrZ)
                    :std::numeric_limits<double>::quiet_NaN();
                // Sommerfeld's F at the continuous k = |L_Langer + hbar s^| (no rounding)
                t.Fsc=std::numeric_limits<double>::quiet_NaN();
                if(!particleAntiparticlePair()&&Ln>=hbar*(1.0-1.0e-9)) {
                    const bool fl=firstMass<secondMass;
                    const Vec3& m=fl?d1:d2;
                    const int l=std::max(1,static_cast<int>(std::lround(Ln/hbar-0.5)));
                    const Vec3 tot=Lh*((l+0.5)*hbar)+m*(((fl?firstCharge:secondCharge)<0.0?-1.0:1.0)*hbar/m.norm());
                    const double langer=levelFineStructureEnergy(semiMajorAxis,(l+0.5)*hbar);
                    const double lam=std::abs(fl?firstGFactor:secondGFactor)-1.0;
                    t.Fsc=langer+lam*(levelFineStructureEnergy(semiMajorAxis,tot.norm())-langer);
                }
                // Audit 658: the hydrogen candidate F_H from the rates before the hyperfine rule
                if((transportEnergyPrint||pairTransportSwitch())&&!particleAntiparticlePair()) {
                    auto rates=secularRatesWithSStateRule(semiMajorAxis,Lv,d1,d2,
                        reducedMass,phase,peri);
                    if(rates.valid) {
                        applyContactAboveHbar(rates,semiMajorAxis,Lv,d1,d2,reducedMass);
                        applyBornInverseCube(rates,Lv);
                        applyRuleDipoleTensor(rates,semiMajorAxis,Lv,d1,d2);
                        const auto h=hydrogenTransportEnergy(rates,semiMajorAxis,Lv,d1,d2);
                        t.hValid=h.valid; t.Hfs=h.fineStructure; t.Hhfs=h.hyperfine;
                        t.Huz=h.zeeman; t.perp=h.perpendicular; t.k=h.k; t.Hint=h.interval;
                    }
                }
                t.L=Ln/hbar;
                t.J=(Lv+d1*(0.5*hbar*(firstCharge<0.0?-1.0:1.0)/d1.norm())
                    +d2*(0.5*hbar*(secondCharge<0.0?-1.0:1.0)/d2.norm())).norm()/hbar;
                return t;
            };
            const bool transportEnergyNeeded=transportEnergyPrint
                ||psTransportLevelEnergy();   // audit 657
            const TransportEnergies transportBefore=transportEnergyNeeded
                &&firstDipole.norm()>0.0&&secondDipole.norm()>0.0
                ?transportEnergies(input.orbitalAngularMomentum,firstDipole,
                    secondDipole,periapsisDirection,zeroPointPhase)
                :TransportEnergies{};
            // Audit 695 (print only): the formation-basis eigen-populations of the classical
            // coherent state |L^>|s1^>|s2^> after every substep, one line per stride.
            // The time is the transport's own clock (sum of the Strang half-steps), not
            // simulatedTimeTotal, which the second half-step already reads one checkpoint on.
            if(gPairFormationEigen.traceSet) {
                const double base=gPairFormationEigen.traceClock;
                gSpinSubstepTrace=[base](double advanced,const SecularSpinOrbitState& x) {
                    PairFormationEigenState& st=gPairFormationEigen;
                    const double t=base+advanced;
                    if(t<st.traceNext) return;
                    st.traceNext=t+pairQm1sTraceStride();
                    const auto inFrame=[&](const Vec3& v){ return Vec3{dot(v,st.e1),dot(v,st.e2),dot(v,st.b)}; };
                    const double ln=x.orbitalAngularMomentum.norm();
                    if(!(ln>0.0)) return;
                    std::complex<double> lc[3], c1[2], c2[2], psi[12];
                    psCoherentL1(inFrame(x.orbitalAngularMomentum*(1.0/ln)),lc);
                    psCoherentHalf(inFrame(x.firstDipole*st.s1),c1);
                    psCoherentHalf(inFrame(x.secondDipole*st.s2),c2);
                    for(int i=0;i<3;++i) for(int p=0;p<2;++p) for(int q=0;q<2;++q)
                        psi[4*i+2*p+q]=gSingletSpinTransport
                            ?lc[i]*((p==0&&q==1)?std::sqrt(0.5):(p==1&&q==0)?-std::sqrt(0.5):0.0)
                            :lc[i]*c1[p]*c2[q];
                    std::fprintf(stderr,"PAIR QM1S695 t %.9e p",t);
                    for(int k=0;k<12;++k) {
                        std::complex<double> o=0.0;
                        for(int j=0;j<12;++j) o+=st.V[j*12+k]*psi[j];
                        std::fprintf(stderr," %.9f",std::norm(o));
                    }
                    std::fprintf(stderr,"\n");
                };
            }
            const SecularSpinOrbitAdvance advance=
                advanceCoupledSecularSpinOrbit(
                    input,semiMajorAxis,reducedMass,elapsedTime);
            gSpinSubstepTrace=nullptr;
            gPairFormationEigen.traceClock+=elapsedTime;   // audit 695
            if(transportEnergyNeeded&&advance.completed
               &&firstDipole.norm()>0.0&&secondDipole.norm()>0.0
               &&advance.state.orbitalAngularMomentum.norm()>0.0) {
                const TransportEnergies a=transportEnergies(
                    advance.state.orbitalAngularMomentum,advance.state.firstDipole,
                    advance.state.secondDipole,advance.state.periapsisDirection,
                    advance.state.zeroPointPhase);
                const TransportEnergies& b=transportBefore;
                if(psTransportLevelEnergy()&&std::isfinite(a.Ftr)&&std::isfinite(b.Ftr)
                   &&std::isfinite(a.Ueng)&&std::isfinite(b.Ueng)) {
                    transportLevelCorrection+=(a.Ueng-b.Ueng)-(a.Ftr-b.Ftr);
                    transportLevelDrift+=a.Ftr-b.Ftr;
                    if(pairTransportSwitch()&&std::isfinite(a.FtrZ)&&std::isfinite(b.FtrZ))
                        transportZeemanChange+=a.FtrZ-b.FtrZ;
                }
                // Audit 659: the same ledger on F_H for the other pairs.
                if(pairTransportSwitch()&&!particleAntiparticlePair()&&a.hValid&&b.hValid
                   &&std::isfinite(a.Ueng)&&std::isfinite(b.Ueng)) {
                    const double FHb=b.Hfs+b.Hhfs+b.Huz+b.Zorb, FHa=a.Hfs+a.Hhfs+a.Huz+a.Zorb;
                    transportLevelCorrection+=(a.Ueng-b.Ueng)-(FHa-FHb);
                    transportLevelDrift+=FHa-FHb;
                    transportZeemanChange+=(a.Huz+a.Zorb)-(b.Huz+b.Zorb);
                }
                if(transportEnergyPrint) std::fprintf(stderr,"TRANSPORT_E t %.9e dt %.6e L %.9f J %.9f dJ %.3e"
                    " Ueng %.12e dUeng %.6e dUcl %.6e dZs %.6e dZorb %.6e Ftr %.12e dFtr %.6e dFsc %.6e\n",
                    simulatedTimeTotal,elapsedTime,b.L,b.J,a.J-b.J,b.Ueng,a.Ueng-b.Ueng,
                    a.Ucl-b.Ucl,a.Zs-b.Zs,a.Zorb-b.Zorb,b.Ftr,a.Ftr-b.Ftr,a.Fsc-b.Fsc);
                // Audit 658 (diagnostic): dF_H/dt split by operator of the continuous flow at the start state
                if(transportEnergyPrint&&b.hValid&&std::getenv("CREM_DEBUG_H_FLOW")) {
                    const Vec3 L0=input.orbitalAngularMomentum, p0=periapsisDirection;
                    const auto FH=[&](const Vec3& Lv,const Vec3& d1,const Vec3& d2,const Vec3& peri) {
                        auto r=secularRatesWithSStateRule(semiMajorAxis,Lv,d1,d2,reducedMass,zeroPointPhase,peri);
                        applyContactAboveHbar(r,semiMajorAxis,Lv,d1,d2,reducedMass);
                        applyBornInverseCube(r,Lv);
                        applyRuleDipoleTensor(r,semiMajorAxis,Lv,d1,d2);
                        const auto h=hydrogenTransportEnergy(r,semiMajorAxis,Lv,d1,d2);
                        const double Fn=(Lv+d1/firstGyromagneticRatioOf()+d2/secondGyromagneticRatioOf()).norm();
                        const double F0=(input.orbitalAngularMomentum+firstDipole/firstGyromagneticRatioOf()
                            +secondDipole/secondGyromagneticRatioOf()).norm();
                        static const bool frozenA=std::getenv("CREM_DEBUG_H_FLOW_FROZEN_A")!=nullptr;
                        return h.fineStructure+h.hyperfine*(frozenA?Fn/F0:1.0)+h.zeeman+dot(secularLarmorAngularVelocity(),Lv); };
                    auto r=secularRatesWithSStateRule(semiMajorAxis,L0,firstDipole,secondDipole,reducedMass,zeroPointPhase,p0);
                    applyContactAboveHbar(r,semiMajorAxis,L0,firstDipole,secondDipole,reducedMass);
                    applyBornInverseCube(r,L0);
                    applyRuleDipoleTensor(r,semiMajorAxis,L0,firstDipole,secondDipole);
                    applyAdiabaticHyperfine(r,semiMajorAxis,L0,firstDipole,secondDipole);
                    const Vec3 i1=r.first-r.firstExternal, i2=r.second-r.secondExternal;
                    const double g1=firstGyromagneticRatioOf(), g2=secondGyromagneticRatioOf();
                    const Vec3 J0=L0+firstDipole/g1+secondDipole/g2;
                    const Vec3 wl=secularLarmorAngularVelocity();
                    const double tau=1.0e-15;
                    double rate[3];
                    for(int op=0;op<3;++op) {
                        double F[2];
                        for(int sgn=0;sgn<2;++sgn) {
                            const double t=sgn?tau:-tau;
                            Vec3 L=L0, d1=firstDipole, d2=secondDipole, pe=p0;
                            if(op==0) { L=rotateDipoleByAngularVelocity(L0,wl,t);
                                pe=orbitPlaneDirection(L,rotateDipoleByAngularVelocity(p0,wl,t)); }
                            else if(op==1) { d1=rotateDipoleByAngularVelocity(d1,r.firstExternal,t);
                                d2=rotateDipoleByAngularVelocity(d2,r.secondExternal,t); }
                            else { d1=rotateDipoleByAngularVelocity(d1,i1,t);
                                d2=rotateDipoleByAngularVelocity(d2,i2,t); L=J0-d1/g1-d2/g2;
                                pe=orbitPlaneDirection(L,p0); }
                            F[sgn]=FH(L,d1,d2,pe);
                        }
                        rate[op]=(F[1]-F[0])/(2.0*tau);
                    }
                    std::fprintf(stderr,"H_FLOW dF/dt larmor %.6e spinExt %.6e internal %.6e sum %.6e W\n",
                        rate[0],rate[1],rate[2],rate[0]+rate[1]+rate[2]);
                }
                if(transportEnergyPrint&&a.hValid&&b.hValid) {
                    const double FHb=b.Hfs+b.Hhfs+b.Huz+b.Zorb, FHa=a.Hfs+a.Hhfs+a.Huz+a.Zorb;
                    std::fprintf(stderr,"TRANSPORT_H t %.9e FH %.12e dFH %.6e dFfs %.6e dFhfs %.6e dUZ %.6e dZorb %.6e"
                        " kb %d ka %d perp %.3e Ffs %.12e Fhfs %.6e interval %.9e\n",simulatedTimeTotal,FHb,FHa-FHb,a.Hfs-b.Hfs,
                        a.Hhfs-b.Hhfs,a.Huz-b.Huz,a.Zorb-b.Zorb,b.k,a.k,b.perp,b.Hfs,b.Hhfs,b.Hint);
                }
            }
            if(!advance.completed
               ||!(advance.state.orbitalAngularMomentum.norm()>0.0)
               ||advance.relativeAngularMomentumResidual>1.0e-12) {
                if(std::getenv("CREM_DEBUG"))
                    std::cerr<<std::setprecision(17)
                             <<"  DIAG coupled spin-orbit failure: completed="
                             <<advance.completed<<" substeps="
                             <<advance.substeps<<" maxAngle="
                             <<advance.maximumSubstepAngle<<" Jres="
                             <<advance.relativeAngularMomentumResidual
                             <<" a="<<semiMajorAxis<<" L="
                             <<input.orbitalAngularMomentum.norm()
                             <<" L2/Lcirc2="
                             <<input.orbitalAngularMomentum.squaredNorm()
                                /(reducedMass*pairCoulombStrength*semiMajorAxis)
                             <<std::setprecision(6)<<std::endl;
                result.calibrationOutcome=SimulationOutcome::NumericalFailure;
                result.calibrationSeconds=simulatedTimeTotal;
                result.calibrationSecondsLab=labFrameTimeTotal;
                return false;
            }
            firstDipole=advance.state.firstDipole;
            secondDipole=advance.state.secondDipole;
            zeroPointPhase=advance.state.zeroPointPhase;
            periapsisDirection=advance.state.periapsisDirection;
            const double orbitalNorm=
                advance.state.orbitalAngularMomentum.norm();
            angularMomentumDirection=
                advance.state.orbitalAngularMomentum/orbitalNorm;
            // No ground-state clamp here: it would add angular momentum after
            // the conservative solve and break the identity just enforced.
            const double angularMomentumBefore=
                elements.specificAngularMomentum;
            elements.specificAngularMomentum=orbitalNorm/reducedMass;
            // L.S-type transport -- OPT-IN (CREM_LS_FIXED_MAGNITUDE=1).
            // Introduced in audit 304, made the default in 305, and returned
            // to opt-in in audit 310 on the author's decision: audit 309
            // measured that it removes the para/ortho separation entirely
            // (0.999999, CI [0.999984, 1.000014]) while the free transport
            // gives 0.999408 (0/24, 13 sigma) with the opposite sign to
            // reality.  CREM_LS_FREE_MAGNITUDE is accepted and does nothing.
            //
            // The solve above conserves J and DEFINES L = J - S, so |L|
            // moves whenever the spins' sum changes its component along L --
            // at fixed orbital energy, with nothing paying for it.  Measured
            // in audit 303: after the E1 channel closes this pushes h^2/(Aa)
            // past 1 (off the bound-orbit sheet) and the energy it would
            // cost is 200-800x the available dipole coupling energy.  In an
            // L.S precession L and S turn rigidly about J and neither length
            // changes.
            //
            // Under this switch the half-step keeps the solver's J, spin
            // lengths and the spins' mutual angle, but not the length change
            // of L: L' has |L'| = |L| before the half-step and lies on the
            // cone about J fixed by |J|, |L| and |S|, as close as possible to
            // the solver's own L direction, and the spin pair is rotated
            // rigidly so that S' = J - L'.  J, |L|, |mu_1|, |mu_2| and
            // mu_1.mu_2 are then all exact.  If |J|, |L|, |S| violate the
            // triangle inequality the cone angle is clamped and J is not
            // exact; that is counted (CREM_DEBUG prints it).
            //
            // Measured before promotion (audit 304, seed 40, para): |L|
            // change per half-step 0 (was up to 1.97e-4 hbar), demanded
            // energy 2e-14 eV (was up to 2.5e-2), max |h/h_circ - 1| after
            // the E1 channel closes 1.4e-6 (was 8.9e-3), drain back on the
            // n^-3 law (0.997), photon times moved by at most 0.03%.
            static const bool fixedOrbitalMagnitude=
                std::getenv("CREM_LS_FIXED_MAGNITUDE")!=nullptr;
            if(fixedOrbitalMagnitude) {
                const Vec3 spinAfter=
                    firstDipole/firstGyromagneticRatioOf()
                    +secondDipole/secondGyromagneticRatioOf();
                const Vec3 total=advance.state.orbitalAngularMomentum+spinAfter;
                const double targetNorm=input.orbitalAngularMomentum.norm();
                const double totalNorm=total.norm();
                const double spinNorm=spinAfter.norm();
                if(targetNorm>0.0&&totalNorm>0.0&&spinNorm>0.0) {
                    const Vec3 totalHat=total/totalNorm;
                    const double rawCosine=
                        (totalNorm*totalNorm+targetNorm*targetNorm
                         -spinNorm*spinNorm)/(2.0*totalNorm*targetNorm);
                    const double cosine=std::clamp(rawCosine,-1.0,1.0);
                    if(cosine!=rawCosine&&std::getenv("CREM_DEBUG"))
                        std::cerr<<"  LS_FIXED triangle clamp cos="
                                 <<rawCosine<<std::endl;
                    const Vec3 transverse=orbitPlaneDirection(
                        totalHat,advance.state.orbitalAngularMomentum);
                    const Vec3 orbital=(totalHat*cosine
                        +transverse*std::sqrt(std::max(0.0,1.0-cosine*cosine)))
                        *targetNorm;
                    const Vec3 spinTarget=total-orbital;
                    const Vec3 axis=cross(spinAfter,spinTarget);
                    const double axisNorm=axis.norm();
                    if(axisNorm>0.0) {
                        const double angle=std::atan2(axisNorm,
                            dot(spinAfter,spinTarget));
                        const Vec3 rotation=axis/axisNorm*angle;
                        firstDipole=rotateDipoleByAngularVelocity(
                            firstDipole,rotation,1.0);
                        secondDipole=rotateDipoleByAngularVelocity(
                            secondDipole,rotation,1.0);
                    }
                    periapsisDirection=transportOrbitPlaneDirection(
                        periapsisDirection,
                        advance.state.orbitalAngularMomentum,orbital);
                    angularMomentumDirection=orbital/targetNorm;
                    elements.specificAngularMomentum=targetNorm/reducedMass;
                }
            }
            bookHiddenAngularMomentum(hiddenBeforeHalf,"transport",tiltProbeAxisBefore);
            // |L| <= L_circ(E) (audit 337, default; CREM_NO_L_CAP=1 opts out).
            // The coupled transport conserves J = L + S1 + S2 but at fixed
            // orbital energy it could push |L| above the circular value for
            // that energy -- e^2 < 0, no orbit at all -- and did so ten times
            // more in ortho (net spin ~1) than in para: audit 335 traced ~90%
            // of the para/ortho cascade-time difference to it.  Booking a
            // spin-orbit energy cannot repair it (audit 336: E_SO moves by
            // ~1e-5 eV where the excess needs ~4e-3 eV); a secular torque at
            // fixed energy can turn |L| or shorten it, never lift it past
            // L_circ.  So |L| is capped at L_circ along its own direction and
            // the excess goes back into the spins: S1' + S2' = S + Delta L
            // with both lengths fixed and the smallest change of the pair's
            // internal plane, which keeps J exact.  If the spins cannot take
            // all of it (|S + Delta L| outside [|s1-s2|, s1+s2]), the part
            // they can take is moved and the rest is recorded.
            static const bool capOrbitalMagnitude=
                std::getenv("CREM_NO_L_CAP")==nullptr;
            if(capOrbitalMagnitude&&elements.specificEnergy<0.0) {
                const double circularSpecific=attractionParameter
                    /std::sqrt(2.0*std::abs(elements.specificEnergy));
                if(elements.specificAngularMomentum>circularSpecific) {
                    const double g1=firstGyromagneticRatioOf();
                    const double g2=secondGyromagneticRatioOf();
                    const Vec3 spin1=firstDipole/g1, spin2=secondDipole/g2;
                    const double r1=spin1.norm(), r2=spin2.norm();
                    const Vec3 excess=angularMomentumDirection
                        *((elements.specificAngularMomentum-circularSpecific)
                            *reducedMass);
                    Vec3 target=spin1+spin2+excess;
                    double targetNorm=target.norm();
                    const double largest=r1+r2, smallest=std::abs(r1-r2);
                    double unresolved=0.0;
                    if(targetNorm>largest||targetNorm<smallest) {
                        const double reachable=std::clamp(targetNorm,
                            smallest,largest);
                        unresolved=std::abs(targetNorm-reachable)/hbar;
                        if(targetNorm>0.0) target=target*(reachable/targetNorm);
                        targetNorm=reachable;
                    }
                    if(targetNorm>0.0&&r1>0.0&&r2>0.0) {
                        const Vec3 that=target/targetNorm;
                        const double along=(targetNorm*targetNorm+r1*r1-r2*r2)
                            /(2.0*targetNorm);
                        const double across=std::sqrt(std::max(0.0,
                            r1*r1-along*along));
                        Vec3 transverse=spin1-that*dot(spin1,that);
                        if(!(transverse.norm()>1.0e-300*r1))
                            transverse=orbitPlaneDirection(that,spin1);
                        transverse=transverse/transverse.norm();
                        const Vec3 spin1New=that*along+transverse*across;
                        const Vec3 spin2New=target-spin1New;
                        firstDipole=spin1New*g1;
                        secondDipole=spin2New*g2;
                        const double moved=(target-(spin1+spin2)).norm();
                        const double newSpecific=elements.specificAngularMomentum
                            -moved/reducedMass;
                        elements.specificAngularMomentum=newSpecific;
                        ++result.orbitalCapEvents;
                        result.orbitalCapLargestExcessHbar=std::max(
                            result.orbitalCapLargestExcessHbar,moved/hbar);
                        result.orbitalCapUnresolvedHbar=std::max(
                            result.orbitalCapUnresolvedHbar,unresolved);
                    }
                }
            }
            // CREM_LS_BALANCE: what the L<->S exchange would COST.
            //
            // The solve above conserves total angular momentum exactly -- it
            // advances J by the external torque and then DEFINES the orbital
            // part as J minus the precessed spins.  What it does not do is
            // ask whether the orbit can hold the result at its own energy.
            // A bound Kepler orbit satisfies h^2 <= A a, with equality on the
            // circular orbit, so the circular orbit is the MAXIMUM angular
            // momentum available at a given energy and any increase beyond it
            // is not a bound orbit at all.
            //
            // The energy such an increase would need is fixed and has no free
            // parameter: for the circular family dE/dL = omega exactly (from
            // E=-mu^3 A^2/(2L^2) and L=mu sqrt(A a)).  This prints that
            // demand beside the dipole coupling energy that would have to pay
            // it, so "the exchange is too large" is a measurement rather than
            // an assertion.
            if(std::getenv("CREM_LS_BALANCE")) {
                const double circularSpecific=
                    std::sqrt(std::max(0.0,attractionParameter*semiMajorAxis));
                const double angularFrequency=semiMajorAxis>0.0
                    ?std::sqrt(attractionParameter
                        /(semiMajorAxis*semiMajorAxis*semiMajorAxis))
                    :0.0;
                const double demandedEnergy=angularFrequency*reducedMass
                    *(elements.specificAngularMomentum-angularMomentumBefore);
                const double couplingEnergy=azimuthAveragedDipoleEnergy(
                    regularizedPeriapsis(elements,attractionParameter,
                                         separationFloor()),
                    firstDipole,secondDipole,angularMomentumDirection);
                const auto consistency=[&](double specific) {
                    return semiMajorAxis>0.0
                        ?specific*specific
                            /(attractionParameter*semiMajorAxis):0.0;
                };
                std::fprintf(stderr,
                    "CREM_LS t=%.9e a=%.9e L_before=%.9e L_after=%.9e "
                    "L_circ=%.9e h2Aa_before=%.9e h2Aa_after=%.9e "
                    "dE_demanded_eV=%.9e U_dipole_eV=%.9e\n",
                    simulatedTimeTotal,semiMajorAxis,
                    angularMomentumBefore*reducedMass/hbar,
                    elements.specificAngularMomentum*reducedMass/hbar,
                    circularSpecific*reducedMass/hbar,
                    consistency(angularMomentumBefore),
                    consistency(elements.specificAngularMomentum),
                    demandedEnergy/eCharge,couplingEnergy/eCharge);
            }
            if(std::getenv("CREM_DEBUG"))
                std::cerr<<"  coupled spin-orbit half substeps="
                         <<advance.substeps<<" maxAngle="
                         <<advance.maximumSubstepAngle<<" Jres="
                         <<advance.relativeAngularMomentumResidual
                         <<" L="<<elements.specificAngularMomentum<<std::endl;
            // CREM_TILT: the angle between the pair's magnetic-moment axis and
            // the orbital angular momentum, sampled wherever the secular
            // transport has just moved both.  The orbit-averaged radial
            // dipole-dipole force carries P2(cos tilt), so <P2> over the
            // ensemble decides whether the para/ortho sign survives averaging
            // or cancels.  Isotropic tilts give <P2>=0 exactly.
            if(std::getenv("CREM_TILT")) {
                const double firstNorm=firstDipole.norm();
                const double secondNorm=secondDipole.norm();
                const double beforeNorm=tiltProbeDipoleBefore.norm();
                // The radial dipole-dipole force averaged over the ACTUAL
                // osculating ellipse, with Kepler's dt ~ r^2 dnu weighting and
                // the run's own dipoles, plane and eccentricity.  Reported
                // beside the tilt so the sign can be read off the force
                // itself rather than reconstructed from P2(cos tilt), which
                // holds only for a circular orbit and frozen moments.
                double averagedRadialForce=0.0, weightTotal=0.0;
                {
                    const double eSquared=1.0
                        +2.0*elements.specificEnergy
                            *elements.specificAngularMomentum
                            *elements.specificAngularMomentum
                        /(attractionParameter*attractionParameter);
                    const double e=std::sqrt(std::max(0.0,eSquared));
                    const Vec3 toPeriapsis=periapsisDirection.norm()>0.0
                        ?periapsisDirection/periapsisDirection.norm()
                        :orbitPlaneDirection(angularMomentumDirection,
                                             Vec3{1.0,0.0,0.0});
                    const Vec3 inPlaneQuadrature=
                        cross(angularMomentumDirection,toPeriapsis);
                    const double semiLatus=semiMajorAxis*(1.0-e*e);
                    const int nodes=720;
                    for(int node=0;node<nodes;++node) {
                        const double trueAnomaly=2.0*pi*(node+0.5)/nodes;
                        const double radius=semiLatus
                            /(1.0+e*std::cos(trueAnomaly));
                        if(!(radius>0.0)||!std::isfinite(radius)) continue;
                        const Vec3 direction=
                            toPeriapsis*std::cos(trueAnomaly)
                           +inPlaneQuadrature*std::sin(trueAnomaly);
                        const double weight=radius*radius;   // dt ~ r^2 dnu
                        averagedRadialForce+=weight*dot(
                            pairDipoleForce(direction*radius,
                                            firstDipole,secondDipole),
                            direction);
                        weightTotal+=weight;
                    }
                }
                const double radialForce=weightTotal>0.0
                    ?averagedRadialForce/weightTotal:0.0;
                if(firstNorm>0.0&&secondNorm>0.0&&beforeNorm>0.0)
                    std::printf("CREM_TILT %.9e %.9e %.9f %.9f %.9f %.9e"
                                " %.12f %.12f\n",
                                simulatedTimeTotal,semiMajorAxis,
                                dot(firstDipole,angularMomentumDirection)
                                    /firstNorm,
                                dot(secondDipole,angularMomentumDirection)
                                    /secondNorm,
                                dot(tiltProbeDipoleBefore,tiltProbeAxisBefore)
                                    /beforeNorm,
                                radialForce,
                                // How far each of the two vectors that define
                                // the tilt actually turned in space over this
                                // half-step.  If the tilt moves, one of these
                                // says which one moved.
                                dot(tiltProbeDipoleBefore,firstDipole)
                                    /(beforeNorm*firstNorm),
                                dot(tiltProbeAxisBefore,
                                    angularMomentumDirection));
            }
            return true;
        };
        if(!advanceSpinOrbitHalf(
               -attractionParameter/(2.0*elements.specificEnergy),
               0.5*checkpointProperTime))
            return result;
        // k, in CLOSED FORM rather than measured.  The previous approach
        // (k = (dL/L)/(dE/E) from this checkpoint's own measurement) tracked
        // smoothly while the orbit was still visibly eccentric but became
        // noise-dominated as e -> 0 (dL on one orbit shrinks toward the scale
        // of the background-subtraction artefact), and a bad k there gets
        // raised to a power and multiplied into L across tens of thousands of
        // skipped orbits, so the error compounds instead of averaging out:
        // on seed 42 the discriminant 1+2EL^2/mu^2 (=e^2), which can only
        // fall as the orbit radiates, instead climbed back from 0.0005 to
        // 0.15 over checkpoints 13-23 and went negative (unphysical) by
        // checkpoint 28.  EMA-smoothing the measurement was tried and made
        // it WORSE (negative by checkpoint 4), which is itself informative:
        // the drift is not noise around a fixed point, so damping it with a
        // stale average fights the real k, it does not filter a fake one.
        //
        // The real k is not empirical at all.  Orbit-averaging the dipole
        // reaction force -- a_react = gamma*r'''(t), Abraham-Lorentz on the
        // relative coordinate, gamma folding in q_eff^2/(6 pi eps0 mu c^3) --
        // over an unperturbed Kepler ellipse (same method as Peters 1964, but
        // for the dipole's P~r^-4 in place of the quadrupole's r^-6) gives,
        // with r'''=-(attractionParameter/r^3)[v-3(r-hat.v)r-hat]:
        //
        //   <dE/dt> = -gamma*attractionParameter^2*(1+e^2/2)
        //                 / (a^4 (1-e^2)^(5/2))
        //   <dL/dt> = -gamma*attractionParameter*L / (a^3 (1-e^2)^(3/2))
        //
        // using the standard time-averages <r^-n> = a^-n I_(n-1), I_n =
        // (1/2pi) integral (1-e cosE)^-n dE, generated by the recursion
        // I_n = I_(n-1) + (e/(n-1)) dI_(n-1)/de (from d/de[(1-e cosE)^-(n-1)]
        // integrated over one period).  <dE/dt> above reproduces
        // dipoleEccentricityFactor() exactly -- an independent check that
        // this is the same physics already used for the Larmor comparison,
        // not a new assumption -- and gamma cancels in the ratio, so k does
        // NOT depend on which reaction model (coherent or individual LL)
        // is active, only on the force law's r-dependence:
        //
        //   k = [<dL/dt>/L] / [d|E|/dt / |E|] = -(1-e^2)/(2+e^2)
        //
        // Checked against the (well-conditioned, e>0.02) part of the
        // measured seed-42 trajectory: matches the empirical k to 1-2e-4
        // absolute at every checkpoint (e.g. e^2=0.063: measured -0.454356,
        // formula -0.454154), i.e. the old measurement was already reading
        // this same formula, just with noise on top that grew as e shrank.
        // e^2 here is exactly the periapsis discriminant, so no new state is
        // needed to evaluate it.
        const double eccentricitySquared=std::max(0.0,1.0
            +2.0*elements.specificEnergy*elements.specificAngularMomentum
                *elements.specificAngularMomentum
                /(attractionParameter*attractionParameter));
        const double angularExponent=
            -(1.0-eccentricitySquared)/(2.0+eccentricitySquared);
        // (sAtPhoton, beta immediately BEFORE that photon's own kick) for
        // every photon fired within this checkpoint's while loop below,
        // read back after the loop to gamma-weight labFrameTimeTotal's own
        // increment per constant-beta segment (README point N).  Stays
        // empty -- and the increment below collapses to the simple
        // gamma(beta-entering-this-checkpoint) case -- for checkpoints that
        // fire no photon, and for the deterministic (non-stochastic) branch
        // entirely.
        std::vector<std::pair<double,double>> photonTimingsThisCheckpoint;
        if(isStochastic) {
            // Replace the deterministic bulk jump below with the sum of
            // individually fired, Poisson-timed photons over this same
            // span -- see stochasticElectricDipole's own comment
            // (electrodynamics.hpp) for why applying BOTH here would
            // double the very quantity the photons are meant to
            // discretize.  jumpParameter/energyGrowth/angularExponent
            // above still describe the ASSUMED classical envelope this
            // span's hazard integral (and each photon's individual
            // energy) is measured against -- inputs to the sampling
            // below, never applied directly for this model.
            //
            // skipHazard = integral(power/(hbar*omega) dt) over the whole
            // skip, in closed form against that same u(n)=u0(1-Jx)^(-2/3)
            // envelope (J=jumpParameter, x=n/orbitsToSkip in [0,1]),
            // T(n)=T0(1-Jx), power(n)=power0*(u(n)/u0)^4, omega(n)=
            // omega0*(u(n)/u0)^1.5 -- verified against brute-force
            // numerical quadrature to 1e-12 relative across the full
            // jumpParameter range this code ever produces (see README).
            // Photon energy: the LEVEL DIFFERENCE where the Bohr ladder has
            // a rung below, and hbar*omega where it has not.
            //
            // hbar*omega is the correspondence-principle value and it is the
            // right one asymptotically -- measured, dE(n->n-1)/hbar*omega is
            // 1.0152 at n=100, 1.0523 at n=30, 1.1728 at n=10 -- but it is
            // wrong by a factor of three at n=2, where the ladder's spacing is
            // nothing like the local orbital frequency.  Using the spacing
            // itself is what the emission physically is: the pair drops a
            // level and the photon carries what the drop released.
            //
            // Below n=2 there is no lower rung and the expression would
            // diverge as n->1, so the fallback is the historical hbar*omega.
            // That is not a patch over an awkward limit: the model's own
            // domain sits at n<=1.09 (measured across all four phenomena),
            // i.e. AT or BELOW the ground state, where a level difference is
            // not defined at all and the classical continuum is the only
            // description available.  The default --level 1 therefore never
            // reaches this branch and is bit-identical to before.
            // ONE prescription, used everywhere a photon energy is needed.
            // It used to be inlined here while the cascade refresh below
            // rebuilt hbar*omega_orb directly, and deduplicating the two is
            // worth doing on its own account.
            //
            // It is NOT the cause of the 119.2 -> 62.9 ps shift, and this
            // comment used to say it was.  That hypothesis was raised and
            // refuted in the same commit that recorded the shift: unifying
            // both paths through quantumFor produced results identical to
            // every digit, so the decoupled path never ran.  The actual
            // mechanism is at quantumFor's own comment just below -- the
            // energy removed IS invariant, and the shift is in the waiting
            // time, which nothing required to be.
            // Orbital transfer of the photon being evaluated, in hbar
            // (audit 396): NaN keeps the E1 rule below; E2/M1 set it for
            // their own quantumFor call only.
            double photonTransferOverride=
                std::numeric_limits<double>::quiet_NaN();
            const auto quantumFor=[&](double periodHere,double orbitalEnergy,
                                       double harmonic=1.0){
                // CREM_QUANTUM_CENSUS: which branch each call takes, so the
                // "6.6% of checkpoints" the ladder was withdrawn over can be
                // measured rather than assumed.
                ++gQuantumCensusTotal;
                const double classical=hbar*(2.0*pi/periodHere);
                const double bindingScale=pairBindingEnergy(activePair);
                if(!(orbitalEnergy>0.0)||!(bindingScale>0.0))
                    return classical*harmonic;
                const double level=std::sqrt(bindingScale/orbitalEnergy);
                // Extending the ladder below n=2 with E(n)-E(1) =
                // R(1 - 1/n^2) is the physically right quantum there --
                // hbar*omega_orb asks for 13.606 eV at n=1 against a binding
                // of 6.803, twice what the pair has, and positronium's
                // largest transition out of the ground state is 5.102 eV.
                // Switching it moved production by 45% (collapse median
                // 119.2 -> 62.9 ps, terminal binding 2.667 -> 3.883 keV) for
                // a change touching 6.6% of checkpoints, and that WAS
                // withdrawn as inexplicable.  It is no longer: the mechanism
                // is below, measured in both directions.  The cut stays at
                // n >= 2 for a different and smaller reason, also below.
                //
                // WHY 6.6% OF CHECKPOINTS MOVES THE ANSWER BY 45%.
                // Worked out in the README, under the collapse section: the
                // whole collapse is 2 or 3 photons, the two populations are
                // cleanly separated (terminal binding 0.23-0.35 keV against
                // 1.24-3.40, T/t_light 122-150 against 38-70), and which one
                // a trajectory lands in is a knife edge on whether
                // T/t_light falls above or below 150 after the SECOND photon.
                // Move the quantum and you move the state after that photon
                // and tip part of the sample across the edge.  That is the
                // 45%, and it is also why the terminal binding goes DEEPER
                // with a smaller quantum.  Granularity of the stopping rule,
                // not an energy leak: the balance closes.
                //
                // The framing that made it look impossible is worth keeping
                // in one line.  The invariance argument is correct and does
                // not apply: it constrains the ENERGY -- count scales as
                // 1/quantum, each photon carries the quantum, product
                // invariant, measured to six significant figures -- and says
                // nothing about the TIME, which is the sum of Q/P over the
                // steps with P running away as a^-4.  Two quantities, one
                // conserved and one not; the withdrawal tested the conserved
                // one.  tools/quantum_step_cost.py shows the step-size effect
                // alone produces both signs, and reproduces the coarse
                // direction measured on this code, 2.549 against 2.65.
                //
                // WHY THE CUT STILL STAYS AT n >= 2, which is now a much
                // smaller claim than "unexplained".  A ladder needs a lowest
                // rung.  Extended below n=2 without --ground-state-floor the
                // orbit passes n=1, where there is no rung, the quantum
                // reverts to hbar*omega, and hbar*omega/|E| = 2/n diverges:
                // measured photon energies reach 14.5 keV, each multiplying
                // the binding by 20, and 4 of 4 trajectories end in numerical
                // failure.  With the floor added it runs clean, 4 of 4
                // collapses.  So the extension exists -- CREM_LADDER_BELOW_2
                // -- and is not a drop-in: it turns a gradual inspiral into
                // whole transitions and needs the floor to be coherent.
                //
                // The deeper limitation is unchanged and is the real subject:
                // 93.4% of the collapse runs below n=1, where the ladder has
                // no states at all.  The artificial quantum there is a
                // symptom of the model being outside the ladder's domain, not
                // a defect inside it.
                // CREM_PHOTON_FROM_SPIN -- step 3 of the freeing plan, and
                // the first rule in this model whose quantum contains the
                // magnetic moments at all.
                //
                // Why it exists.  hbar*omega_orb has no moment in it, which
                // is exactly why the cascade obeys n -> sqrt(n^3/(n+2)), a
                // map with no fixed point and no memory of the Bohr ladder.
                // If the moment configuration is to set anything, it has to
                // enter the energy bookkeeping first.
                //
                // WHICH RATE.  The mutual libration rate |omega1-omega2| is
                // exactly zero for ortho by the exchange symmetry, so it
                // would switch emission off in one channel entirely and is
                // unusable.  max(|omega1|,|omega2|) -- the rate a moment
                // turns in the lab -- is defined in both and is what "one
                // photon per spin precession" means.
                //
                // WHAT IT DOES, stated before measuring so the prediction is
                // falsifiable: omega_spin/omega_orb is 2.7e-5 at a_pair and
                // peaks at 0.044 near 0.73 lambda_C, so this quantum is
                // FOUR TO FIVE ORDERS SMALLER than the default and the
                // photons become far more frequent, not rarer.  The plan's
                // "one photon per 23 orbits" was a statement about the
                // frequency ratio, not about the threshold this rule sets;
                // as an ENERGY rule it goes the other way.
                //
                // The orbit is resized to the energy this call was given --
                // a = k/(2E), with |L| scaled as sqrt(a) so the eccentricity
                // of the current state is preserved -- so the quantum tracks
                // the emission's own orbit the way the classical branch
                // does, rather than being frozen at the checkpoint.
                if(std::getenv("CREM_PHOTON_FROM_SPIN")) {
                    const double axisHere=
                        pairCoulombStrength/(2.0*orbitalEnergy);
                    const double axisNow=semiMajorAxisForLoss;
                    if(axisHere>0.0&&axisNow>0.0
                       &&orbitalAngularMomentumVector.norm()>0.0) {
                        const Vec3 scaledAngularMomentum=
                            orbitalAngularMomentumVector
                            *std::sqrt(axisHere/axisNow);
                        const OrbitAveragedBmtAngularVelocities spinRates=
                            orbitAveragedBmtAngularVelocities(axisHere,
                                scaledAngularMomentum,firstDipole,
                                secondDipole,reducedMass,zeroPointPhase,
                                periapsisDirection);
                        if(spinRates.valid) {
                            const double spinRate=std::max(
                                spinRates.first.norm(),spinRates.second.norm());
                            if(spinRate>0.0&&std::isfinite(spinRate))
                                return hbar*spinRate*harmonic;
                        }
                    }
                    return classical*harmonic;
                }
                // gBohrLevelPhotonEnergy off (the default): never import the
                // level-difference rule, always report what the orbit's own
                // frequency produces.  See its own comment in positronium.cpp.
                if(actionPhotonRule()&&actionStepQuanta(level,harmonic)>=1.0) {
                    double steps=actionStepQuanta(level,harmonic);
                    // SHORTENED STEP FOR Delta l = -1 (audit 384, default;
                    // CREM_REFUSE_ACTION_STEP=1 restores the refusal).  A
                    // photon that lowers L to L' = L - hbar cannot land
                    // below n' = L'/hbar (the circular floor); the step is
                    // shortened to the lowest level that holds L' instead
                    // of the photon being refused.  Refusal made d and f
                    // states 2-3.5x too long against QM, the shortened step
                    // agrees to 1-3 % (audit 383); p states never refused.
                    // Photons that RAISE L (s states, Delta l = +1) keep the
                    // refusal: they have no classical source, and the k = 1
                    // share is their correspondence estimate (audit 383).
                    static const bool refuseStep=
                        std::getenv("CREM_REFUSE_ACTION_STEP")!=nullptr;
                    if(!refuseStep&&photonSpinAlongOrbitalAxis()) {
                        const double angularNow=
                            elements.specificAngularMomentum*reducedMass;
                        const double transferHere=
                            std::isnan(photonTransferOverride)
                            ?axialPhotonSpinSign(angularNow)
                            :photonTransferOverride;
                        if(transferHere>0.0) {
                            const double angularAfter=
                                std::abs(angularNow-transferHere*hbar)/hbar;
                            while(steps>1.0
                                  &&level-steps<angularAfter-1.0e-9)
                                steps-=1.0;
                        }
                    }
                    const double lower=level-steps;
                    return modeBeatEnergy(bindingScale,level,lower);
                }
                if(!gBohrLevelPhotonEnergy) return classical*harmonic;
                // LADDER BELOW n=2 (CREM_LADDER_BELOW_2).
                //
                // The n>=2 gate is unreachable in practice: the orbit starts
                // at exactly n=2 and radiates a little before the first
                // photon, so the level is 1.9999951 by then and only falls.
                // Measured, 0 of 20 emissions engage the ladder without this.
                //
                // Below n=2 the only transition left is to the ground state,
                // E(n) - E(1) = R(1 - 1/n^2), which the source above already
                // calls the physically right quantum there.  Below n=1 there
                // is no state to land on and the classical value returns,
                // which is what --ground-state-floor exists to avoid reaching.
                // The census counts what is RETURNED, not what range the
                // level happens to fall in.  Counting the range said the
                // ladder had fired in 100% of calls on a run where every one
                // of them returned the classical value, because the extension
                // was off -- exactly the silent no-op this reporting exists to
                // expose.
                // HARMONICS ON THE LADDER (audit 322).  The k-th harmonic of
                // the classical orbit corresponds to the transition
                // n -> n - k (correspondence principle), so the ladder
                // quantum for harmonic k is E(n) - E(n - k), with n - k
                // floored at the ground state -- not k times E(n) - E(n - 1),
                // which is what multiplying the n -> n - 1 gap by k gave:
                // from n = 2 at e = 0.87 that asked for up to 28 x 3/4 B1.
                // Below n = 2 the only lower state is n = 1 for every k.
                // Anchored to experiment: 3/4 B1 = 5.10214 eV against the
                // measured Ps 1S-2S interval 5.10179 eV (Fee et al., PRL 70,
                // 1397 (1993), 1 233 607 216.4 MHz), 6.8e-5 relative -- the
                // alpha^2 fine-structure and QED terms the ladder omits.
                if(level>=2.0) {
                    ++gQuantumCensusLadderAbove2;
                    const double lower=std::max(1.0,level-harmonic);
                    return modeBeatEnergy(bindingScale,level,lower);
                }
                if(std::getenv("CREM_LADDER_BELOW_2")&&level>1.0) {
                    ++gQuantumCensusBelow2;
                    return modeBeatEnergy(bindingScale,level,1.0);
                }
                ++gQuantumCensusBelow1;
                return classical*harmonic;
            };
            // Single call, not a second copy of the rule: keeping the
            // prescription in one place is the whole point of quantumFor.
            const double photonEnergyReference=quantumFor(
                period,reducedMass*std::abs(elements.specificEnergy));
            // RATE QUANTUM (audit 368; CREM_HAZARD_FROM_GAP=1 restores 352).
            // The photon COUNT rate is the classical S(e) P / (hbar omega_orb):
            // with it the engine gives hydrogen 2p and 3p lifetimes of 1.665
            // and 5.428 ns against the measured 1.600(4) and 5.58(13) ns
            // (Bickel & Goodman, Phys. Rev. 148, 1 (1966); audit 367).  Under
            // the action rule each photon still CARRIES the level gap
            // (photonEnergyReference), so the hazard is divided by hbar omega
            // and the energy by the gap: dividing the rate by the gap too --
            // as 352 did -- made emission E_gap/hbar omega times too slow (3x
            // for 2p).  The classical Larmor power is then the emission clock,
            // not the energy source: the energy leaving per unit time is P
            // times E_gap/hbar omega.
            static const bool hazardFromGap=
                std::getenv("CREM_HAZARD_FROM_GAP")!=nullptr;
            const double hazardQuantum=(actionPhotonRule()&&!hazardFromGap)
                ?hbar*(2.0*pi/period):photonEnergyReference;
            // CREM_HARMONIC: see eccentricOrbitHazardSuppression's own
            // comment for the full derivation.  hazardReference (NOT
            // photonEnergyReference itself) drives the skip-hazard
            // integral below, so the EVENT RATE reflects S(e) -- fewer
            // events than the n=1-only estimate once power is genuinely
            // spread across many harmonics.  photonEnergyReference is left
            // untouched for use as the n=1 unit each fired photon's own
            // sampled harmonic multiplies below.
            // Production default since this commit: the harmonic
            // correction is now ON unless explicitly disabled
            // (CREM_HARMONIC=0), the same on-by-default/opt-out shape as
            // the stochasticElectricDipole promotion itself.  The env var
            // is kept, not removed, specifically so the pre-harmonic
            // behaviour stays one flag away for regression comparison --
            // see this file's own README section (point K) for the
            // measurement that justified promoting it.
            //
            // SIZE OF THE EFFECT, remeasured.  That section's number came
            // from a single batch: seed 42, fifteen trajectories, 60 s
            // budget, giving RMST 0.304 ns against 0.284 ns, i.e. +7.0%.
            // The comment here used to quote it as +7.7%, which is not what
            // the README's own two numbers give.
            //
            // The batch reproduces exactly -- rerun today it gives 306.8 ps
            // against 288.9 ps, with the median matching the recorded
            // 0.198748 ns to five significant figures -- but it is far too
            // small to size the effect: the two RMSTs carry +/-77 and +/-70
            // ps against a difference of 18 ps, so a single batch measures
            // the effect four times less precisely than the effect itself.
            //
            // Measured properly instead, paired across sixteen seeds at
            // twenty trajectories each (the pairing matters: the initial
            // conditions dominate the 57% spread in collapse time and are
            // shared between the two configurations at a given seed, so
            // they cancel in the difference):
            //
            //     +4.82%, 95% CI [+3.64%, +6.01%], sign positive in 16/16
            //
            // The per-seed spread is 2.41%, which puts the original +7.0%
            // at 0.90 sigma -- an ordinary draw, not a discrepancy.  The
            // median is unchanged, as that section says: the collapse time's
            // median is set by the energy budget, which this correction does
            // not touch.
            const char* harmonicEnv=std::getenv("CREM_HARMONIC");
            const bool harmonicCorrection=
                !harmonicEnv||std::strcmp(harmonicEnv,"0")!=0;
            const double eccentricityHere=std::sqrt(eccentricitySquared);
            // Audit 560: s-state channel rates (counter-rotating mode at the
            // midpoint orbit of rule B), used by the hazard and the harmonic.
            const bool sStateRule=sStateMidpointRate()&&actionPhotonRule()
                &&!e1NetTorqueRate()&&elements.specificEnergy<0.0
                &&elements.specificAngularMomentum*reducedMass<hbar*(1.0-1.0e-9);
            std::vector<double> sStateRates;
            double sStateRateTotal=0.0;
            // audit 583: the s-state E2 channels (counter-rotating quadrupole
            // mode at the midpoint), unless the classical count is asked for
            const bool sStateQuadrupoleRule=sStateRule&&!sStateClassicalQuadrupole();
            std::vector<double> sStateQuadrupoleRates;
            double sStateQuadrupoleRateTotal=0.0;
            if(sStateRule) {
                const double levelHere=std::sqrt(pairBindingEnergy(activePair)
                    /(reducedMass*std::abs(elements.specificEnergy)));
                sStateRates=sStateChannelRates(levelHere);
                for(double r: sStateRates) sStateRateTotal+=r;
                if(sStateQuadrupoleRule) {
                    sStateQuadrupoleRates=sStateQuadrupoleChannelRates(levelHere);
                    for(double r: sStateQuadrupoleRates) sStateQuadrupoleRateTotal+=r;
                }
            }
            // audit 585: Delta l = +1 channels from l >= 1 (counter-rotating
            // midpoint modes), added to the co-rotating count
            const bool upRule=upChannelRule()&&sStateMidpointRate()&&actionPhotonRule()
                &&!e1NetTorqueRate()&&elements.specificEnergy<0.0
                &&elements.specificAngularMomentum*reducedMass>=hbar*(1.0-1.0e-9);
            std::vector<double> upRates;
            double upRateTotal=0.0;
            if(upRule) {
                const double levelHere=std::sqrt(pairBindingEnergy(activePair)
                    /(reducedMass*std::abs(elements.specificEnergy)));
                upRates=upChannelRates(levelHere,
                    elements.specificAngularMomentum*reducedMass/hbar);
                for(double r: upRates) upRateTotal+=r;
            }
            // PHOTON COUNT RATE = CLASSICAL ANGULAR-MOMENTUM LOSS / hbar
            // (audit 370; CREM_HAZARD_SPECTRAL_TABLE=1 restores the DFT
            // table).  Each photon carries hbar of angular momentum (Delta l
            // = -1), and a Kepler orbit radiating P loses L at
            // dL/dt = f(e) P/omega with f(e) = omega dL/dE
            // = (1-e^2)^(3/2)/(1+e^2/2), so the count rate is f(e) P/(hbar
            // omega).  The harmonic table S(e) agrees with f(e) to 0.2 % at
            // e <= 0.5 and to 7 % at e -> 1 (audit 369): the rate is derived
            // from the photon's hbar, not a separate import.
            static const bool spectralTableHazard=
                std::getenv("CREM_HAZARD_SPECTRAL_TABLE")!=nullptr;
            // Since audit 409 the E1 photon is the co-rotating mode (see
            // coRotatingOverNetCount): its count is sum P_{s,+}/s, i.e.
            // f(e) times that ratio (1.004 at e = 0.66, 1.016 at 0.866).
            // Below |L| = hbar (s states, the counter-rotating photon) the
            // rate stays the net torque -- the s-state rate is open (384).
            const bool coRotatingCount=!e1NetTorqueRate()
                &&axialPhotonSpinSign(elements.specificAngularMomentum
                                      *reducedMass)>0.0;
            const double hazardSuppression=harmonicCorrection
                ?(spectralTableHazard
                    ?eccentricOrbitHazardSuppression(eccentricityHere)
                    :std::pow(std::max(0.0,1.0-eccentricityHere*eccentricityHere),1.5)
                        /(1.0+0.5*eccentricityHere*eccentricityHere)
                     *(coRotatingCount
                        ?coRotatingOverNetCount(eccentricityHere):1.0))
                :1.0;
            const double hazardReference=hazardQuantum
                /std::max(hazardSuppression,1.0e-12);
            if(hazardReference>0.0) {
                // Envelope shape, second site: this converts "loss per
                // orbit times orbits" into the energy a SINKING orbit
                // radiates over the same span.  A non-sinking one radiates
                // at a constant rate, so for the stochastic model the
                // conversion is the identity -- see checkpointProperTime.
                const double integralFactor=isStochastic?1.0
                    :(jumpParameter>1.0e-12
                    ?(3.0/jumpParameter)
                        *(1.0-std::pow(1.0-jumpParameter,1.0/3.0))
                    :1.0);
                // GROUND-STATE EMISSION FLOOR (--ground-state-floor, an
                // experiment; see gGroundStateEmissionFloor).  A photon has
                // to leave the pair in some state, and under the Bohr ladder
                // there is none below n=1.  Zeroing the hazard here rather
                // than refusing photons one at a time is deliberate: this
                // file already records that banking a refused hazard and
                // retrying deadlocks (the accumulator grows without bound and
                // nothing ever fires), so the rate itself has to go to zero.
                const bool atGroundState=holdingAfterClosure
                    ||(gGroundStateEmissionFloor
                    &&elements.specificEnergy<=groundStateSpecificEnergy());
                // Per-channel hazards, because the two channels convert power
                // into COUNTS at different quanta.  E1 is spread over the
                // Kepler harmonic series, so its rate carries the S(e)
                // suppression hazardReference folds in; M1 comes from the
                // precessing coherent moment, which has no orbital harmonic
                // structure at all, so applying S(e) to it would invent an
                // event-rate suppression for a spectrum that was never spread
                // (at e=0.9 that is a factor of 16).  Its quantum is the
                // unsuppressed reference, the same unified hbar*omega_orb the
                // resolved mechanical path deliberately uses for M1.
                //
                // The envelope identity below is preserved EXACTLY by this
                // split, and not by coincidence: each channel's hazard is
                // (its energy)/(its reference), so multiplying each back by
                // its own reference and summing returns the total energy
                // whatever the two references are.  That is the same reason
                // the identity never depended on hazardReference's value.
                // E2 joins as a third channel (audit 396); with no
                // quadrupole the fractions are the old ones, bit for bit.
                const double magneticLossFraction=
                    (electricPowerForLoss+magneticEmissionForLoss.power
                     +quadrupolePowerForLoss)>0.0
                        ?magneticEmissionForLoss.power
                            /(electricPowerForLoss
                              +magneticEmissionForLoss.power
                              +quadrupolePowerForLoss)
                        :0.0;
                const double quadrupoleLossFraction=
                    quadrupolePowerForLoss>0.0
                        ?quadrupolePowerForLoss
                            /(electricPowerForLoss
                              +magneticEmissionForLoss.power
                              +quadrupolePowerForLoss)
                        :0.0;
                // Count factor of the E2 spectrum: (sum P_k/k)/(sum P_k).
                const double quadrupoleCountFactor=quadrupoleLossFraction>0.0
                    ?keplerQuadrupoleSpectrum(eccentricityHere).countFactor:1.0;
                // The measured orbit joins the hazard (audit 328): its loss
                // is paid out as photons like the skipped orbits', instead of
                // being credited continuously above.
                const int hazardOrbits=orbitsToSkip
                    +((isStochastic&&photonOnlyOrbitCredit)?1:0);
                const double skipEnergy=lossPerOrbit*reducedMass
                    *static_cast<double>(hazardOrbits)*integralFactor;
                // Audit 560: an s state counts its E1 photons from the
                // counter-rotating midpoint modes (sStateChannelRates), over
                // the time the clock advances (measuredElapsed per orbit; equal
                // to the Kepler period here).  M1 and E2 keep their classical
                // counts: the E2 count adds 5.9 % (3s) / 2.3 % (4s) of hydrogen,
                // where the exact E2 rate of an s state is negligible.
                // audit 734: the Delta l = -1 count of an l >= 1 state from the
                // EBK-wave rates (integer level), over the same time
                bool downEbk=false;
                const double downEbkTotal=(actionPhotonRule()&&!e1NetTorqueRate()
                    &&elements.specificEnergy<0.0&&!sStateRule)
                    ?ebkDownRateTotal(std::sqrt(pairBindingEnergy(activePair)
                        /(reducedMass*std::abs(elements.specificEnergy))),
                        elements.specificAngularMomentum*reducedMass/hbar,downEbk):0.0;
                const double electricCoSkipHazard=atGroundState?0.0
                    :sStateRule?sStateRateTotal*measuredElapsed
                        *static_cast<double>(hazardOrbits)*integralFactor
                    :downEbk?downEbkTotal*measuredElapsed
                        *static_cast<double>(hazardOrbits)*integralFactor
                    :skipEnergy*(1.0-magneticLossFraction
                                 -quadrupoleLossFraction)/hazardReference;
                // audit 585: the Delta l = +1 count over the same time
                const double upSkipHazard=(atGroundState||!(upRateTotal>0.0))?0.0
                    :upRateTotal*measuredElapsed
                        *static_cast<double>(hazardOrbits)*integralFactor;
                // audit 1411: the Stark channel of a 2S state in a static
                // field (rule S), over the same time; 0 without a field
                const StarkQuenchRate starkHere=(atGroundState
                    ||!(gExternalElectricField.squaredNorm()>0.0)
                    ||!(elements.specificEnergy<0.0))?StarkQuenchRate{}
                    :starkQuenchRate(std::sqrt(pairBindingEnergy(activePair)
                            /(reducedMass*std::abs(elements.specificEnergy))),
                        elements.specificAngularMomentum*reducedMass/hbar,
                        firstDipole,secondDipole);
                const double starkRateHere=starkHere.rate;
                const double starkSkipHazard=!(starkRateHere>0.0)?0.0
                    :starkRateHere*measuredElapsed
                        *static_cast<double>(hazardOrbits)*integralFactor;
                const double electricSkipHazard=electricCoSkipHazard+upSkipHazard
                    +starkSkipHazard;
                // audit 736: the M1 count of a spin flip from the spin wave
                // (the rate of the triplet -> singlet transition the flip
                // performs, at the energy it releases; 0 with no lower state)
                static const bool m1OrbitalQuantumRule=
                    std::getenv("CREM_M1_ORBITAL_QUANTUM")!=nullptr;
                const bool m1Wave=m1SpinWaveRate()&&!m1OrbitalQuantumRule
                    &&isStochastic&&elements.specificEnergy<0.0
                    &&elements.specificAngularMomentum>0.0;
                double m1WaveRate=0.0;
                if(m1Wave&&!atGroundState&&hazardQuantum>0.0) {
                    const double semi=attractionParameter
                        /(2.0*std::abs(elements.specificEnergy));
                    const double ecc=std::min(0.999999,std::sqrt(
                        std::max(0.0,1.0+2.0*elements.specificEnergy
                            *elements.specificAngularMomentum
                            *elements.specificAngularMomentum
                            /(attractionParameter*attractionParameter))));
                    const double angular=elements.specificAngularMomentum*reducedMass;
                    const auto spinU=[&](const Vec3& a,const Vec3& b) {
                        return spinCouplingEnergy(semi,ecc,angularMomentumDirection,
                            periapsisDirection,a,b,angular);
                    };
                    const double before=spinU(firstDipole,secondDipole);
                    m1WaveRate=spinWaveM1Rate(std::max(
                        before-spinU(-firstDipole,secondDipole),
                        before-spinU(firstDipole,-secondDipole)));
                }
                const double magneticSkipHazard=
                    (atGroundState||!(hazardQuantum>0.0))?0.0
                    :m1Wave?m1WaveRate*measuredElapsed
                        *static_cast<double>(hazardOrbits)*integralFactor
                    :skipEnergy*magneticLossFraction/hazardQuantum;
                // audit 736: the E2 count of an l >= 1 state from the EBK-wave
                // channels (integer level), over the same time
                bool e2Ebk=false;
                std::vector<EbkQuadrupoleChannel> e2EbkChannels;
                double e2EbkTotal=0.0;
                const double e2EbkLevel=elements.specificEnergy<0.0
                    ?std::sqrt(pairBindingEnergy(activePair)
                        /(reducedMass*std::abs(elements.specificEnergy))):0.0;
                const double e2EbkAngular=elements.specificAngularMomentum*reducedMass/hbar;
                if(actionPhotonRule()&&!e1NetTorqueRate()&&elements.specificEnergy<0.0
                   &&!sStateRule&&quadrupoleLossFraction>0.0) {
                    e2EbkChannels=ebkQuadrupoleChannels(e2EbkLevel,e2EbkAngular,e2Ebk);
                    for(const auto& x: e2EbkChannels) e2EbkTotal+=x.rate;
                }
                const double quadrupoleSkipHazard=
                    (atGroundState||!(hazardQuantum>0.0)
                     ||!(quadrupoleLossFraction>0.0))?0.0
                    :sStateQuadrupoleRule
                        ?sStateQuadrupoleRateTotal*measuredElapsed
                            *static_cast<double>(hazardOrbits)*integralFactor
                    :e2Ebk
                        ?e2EbkTotal*measuredElapsed
                            *static_cast<double>(hazardOrbits)*integralFactor
                    :skipEnergy*quadrupoleLossFraction*quadrupoleCountFactor
                        /hazardQuantum;
                const double skipHazard=
                    electricSkipHazard+magneticSkipHazard
                    +quadrupoleSkipHazard;
                // Exact, linear in orbitsToSkip: the predictor for the next
                // checkpoint's length (see checkpointEndsAtPhoton).
                hazardPerOrbitPrevious=hazardOrbits>0
                    ?skipHazard/static_cast<double>(hazardOrbits):0.0;
                // CREM_L_BALANCE (audit 329): what the CLASSICAL far-zone flux
                // of the measured orbit would carry over the orbits this
                // hazard covers, energy and angular momentum side by side,
                // so the photons that pay the hazard (CREM_REACH) can be held
                // against it.  The flux angular momentum is projected on the
                // orbital axis, the component the orbit actually loses.
                // NOTE (audit 383): Lflux is the flux of the measured orbit,
                // not the photon hazard -- on the 3s orbit of Ps it is half
                // of R T, R = |dL/dt|/hbar, while the hazard itself agrees
                // with R (hydrogen p-state lifetimes, audits 370-372).
                if(std::getenv("CREM_L_BALANCE"))
                    std::printf("CREM_LBAL t=%.12e ecc=%.9e L=%.12e "
                        "hazardOrbits=%d Eflux=%.12e Lflux=%.12e "
                        "Eexpected=%.12e\n",
                        simulatedTimeTotal,eccentricityHere,
                        elements.specificAngularMomentum*reducedMass/hbar,
                        hazardOrbits,run.finalState.orbitalRadiatedEnergy,
                        dot(run.finalState.radiatedAngularMomentum,
                            angularMomentumDirection)/hbar,
                        lossPerOrbit*reducedMass);
                hazardRatePrimed=true;
                double hazardConsumedThisSkip=0.0;
                // Hazard-side reassembly of the same checkpoint envelope
                // (see the three totals' comment on CremCollapseEstimate).
                // Skipped when the ground-state floor has zeroed the rate:
                // there the hazard is deliberately NOT the envelope, so
                // comparing them would be asserting against the experiment's
                // own mechanism rather than against a wiring mistake.
                // Whether jumpParameter's own std::min clamped.  When it
                // does, the checkpoint's envelope is built from
                // maximumJumpParameter while its hazard is built from
                // orbitsToSkip*lossPerOrbit, and the two genuinely describe
                // different amounts of energy -- so such a checkpoint is
                // excluded from BOTH totals rather than allowed to fail an
                // identity it was never meant to satisfy.  Measured: it does
                // not occur at all in production runs (the totals came out
                // equal to fifteen digits), but it is reachable whenever one
                // orbit alone would radiate more than maximumJumpParameter.
                const bool jumpWasClamped=energyMagnitude>0.0
                    &&1.5*static_cast<double>(orbitsToSkip)*lossPerOrbit
                        /energyMagnitude>maximumJumpParameter;
                if(!atGroundState&&!jumpWasClamped) {
                    // The envelope this checkpoint is supposed to radiate
                    // over its SKIPPED orbits -- energyMagnitude is already
                    // post-credit for the one measured orbit, whose real
                    // retarded-field flux went into elements.specificEnergy
                    // further up, so this is exactly the part the photons
                    // below are responsible for.  Accumulated HERE rather
                    // than where updatedEnergyMagnitude is computed so that
                    // both sides of the identity skip the same checkpoints:
                    // a checkpoint with no hazard (floored, or a
                    // non-positive reference) must contribute to neither
                    // total or the comparison becomes meaningless.
                    // Envelope shape, third site: the mean hbar*omega over
                    // the skip against its value at the start.  omega is
                    // constant across a skip that does not sink, so this is
                    // 1 for the stochastic model.
                    const double meanInSkipGrowth=isStochastic?1.0
                        :(jumpParameter>1.0e-12
                        ?(std::pow(1.0-jumpParameter,-2.0/3.0)-1.0)
                            /(2.0*(1.0-std::pow(1.0-jumpParameter,1.0/3.0)))
                        :1.0);
                    // Envelope shape, fourth site.  The identity enforced
                    // below is a WIRING check -- both sides must be built
                    // from the same convention, or it stops testing
                    // anything.  For the continuous models that convention
                    // is the sinking envelope; for the stochastic one it is
                    // the constant-rate energy the photons are responsible
                    // for over the same orbits.  Both remain exact algebraic
                    // identities, so the check keeps its zero-variance
                    // character either way.
                    const double envelopeHere=isStochastic
                        ?lossPerOrbit*reducedMass
                            *static_cast<double>(hazardOrbits)
                        :(updatedEnergyMagnitude-energyMagnitude)*reducedMass;
                    // Each channel reassembled against its OWN quantum, so
                    // this stays the same total energy the single-channel
                    // form gave: hazard_E1*ref_E1 + hazard_M1*ref_M1 =
                    // skipEnergy either way.
                    // Audit 560: under the s-state midpoint rate the E1 count
                    // is not the envelope over hbar omega/f(e); its effective
                    // reference is that energy over the count, so the E1 term
                    // is the E1 envelope itself.  Audit 585: the Delta l = +1
                    // count is the counter-rotating modes, whose power is
                    // already in the classical envelope; the E1 term keeps
                    // the co-rotating count.
                    // Audit 734: the EBK-wave Delta l = -1 count is not the
                    // envelope over a quantum either -- same treatment as 560.
                    const double hazardSideHere=
                        (((sStateRule||downEbk)&&!atGroundState
                            ?skipEnergy*(1.0-magneticLossFraction
                                         -quadrupoleLossFraction)
                            :electricCoSkipHazard*hazardReference)
                         +((m1Wave&&!atGroundState)   // audit 736: M1 term = M1 envelope
                           ?skipEnergy*magneticLossFraction
                           :magneticSkipHazard*hazardQuantum)
                         +(((sStateQuadrupoleRule||e2Ebk)&&!atGroundState)
                           ?skipEnergy*quadrupoleLossFraction   // audit 583 / 736: E2 term = E2 envelope
                           :(quadrupoleSkipHazard>0.0
                             ?quadrupoleSkipHazard*hazardQuantum
                                 /quadrupoleCountFactor:0.0)))
                            *meanInSkipGrowth;
                    result.classicalEnvelopeEnergyJoules+=envelopeHere;
                    result.expectedQuantizedEnergyJoules+=hazardSideHere;
                    // ENFORCED, per checkpoint, not per batch.  This is an
                    // identity with exactly zero variance: both sides are
                    // built from the same five numbers (orbitsToSkip,
                    // lossPerOrbit, energyMagnitude, jumpParameter,
                    // hazardReference) and are equal for algebraic reasons,
                    // so any discrepancy at all is a code fault -- someone
                    // changing one of them without the others -- and never a
                    // statistical fluctuation.  That is why it can be
                    // enforced at 1e-9 and run on every production
                    // trajectory instead of being confined to a validation
                    // batch: it costs a few flops and cannot false-positive.
                    //
                    // It exists because the emission path is exactly where
                    // this file already lost the hazard/energy coupling once
                    // in argument (README, "Kwant emisji"), and because the
                    // OBVIOUS check -- comparing what was actually emitted
                    // against this envelope -- is worthless: see the three
                    // totals' comment for why a ~2.6-photon heavy-tailed sum
                    // stopped on its own maximum cannot be enforced at all.
                    if(envelopeHere>0.0
                       &&std::abs(hazardSideHere-envelopeHere)
                           >1.0e-9*envelopeHere) {
                        std::cerr<<"CREM ENFORCED CHECK FAILED: quantized-"
                                   "channel envelope balance broken at a "
                                   "checkpoint.  hazard side="<<hazardSideHere
                                 <<" J, envelope="<<envelopeHere
                                 <<" J, relative difference="
                                 <<(hazardSideHere-envelopeHere)/envelopeHere
                                 <<" (jumpParameter="<<jumpParameter
                                 <<", orbitsToSkip="<<orbitsToSkip
                                 <<").  These are equal by construction; a "
                                   "difference means the emission hazard and "
                                   "the energy envelope no longer describe "
                                   "the same radiated energy."<<std::endl;
                        result.calibrationOutcome=
                            SimulationOutcome::NumericalFailure;
                        result.calibrationSeconds=
                            simulatedTimeTotal+measuredElapsed;
                        result.calibrationSecondsLab=labFrameTimeTotal
                            +gammaFromBeta(centreOfMassVelocity.norm()/c)
                                *measuredElapsed;
                        return result;
                    }
                }
                stochasticSkipHazard+=skipHazard;
                if(std::getenv("CREM_DEBUG_HAZARD_CHANNELS"))
                    std::fprintf(stderr,"HAZARD E1 %.6e M1 %.6e E2 %.6e sRule %d sRate %.6e period %.6e orbits %d up %.6e upRate %.6e\n",
                        electricSkipHazard,magneticSkipHazard,quadrupoleSkipHazard,
                        int(sStateRule),sStateRateTotal,period,hazardOrbits,
                        upSkipHazard,upRateTotal);
                int photonCountDebug=0;
                // Whether elements.specificEnergy/specificAngularMomentum
                // have already been moved by an EARLIER photon within this
                // same while loop pass -- see the refresh block at the top
                // of the loop body, README point E4, for why this matters:
                // period/eccentricityHere/photonEnergyReference above are
                // all evaluated ONCE, from the state at THIS checkpoint's
                // own start, before any photon of this cascade has fired.
                bool cascadeStateAlreadyMoved=false;
                if(std::getenv("CREM_DEBUG"))
                    std::cerr<<"  SKIP orbitsToSkip="<<orbitsToSkip
                             <<" jumpParameter="<<jumpParameter
                             <<" skipHazard="<<skipHazard
                             <<" cumHazard="<<stochasticSkipHazard
                             <<" threshold="<<stochasticSkipThreshold
                             <<" photonEnergyReference="
                             <<photonEnergyReference<<"J"
                             <<" hazardSuppression="<<hazardSuppression
                             <<std::endl;
                while(stochasticSkipHazard>=stochasticSkipThreshold) {
                    // TEMPORARY, investigation-only: full round-trip
                    // precision (setprecision(17)) state dump, gated on a
                    // separate env var so it never disturbs CREM_DEBUG's
                    // existing output. Exists purely to trace the exact
                    // bit-level origin of the para/ortho divergence
                    // documented in README point L, sondy 9-11.
                    if(std::getenv("CREM_DEBUG_PRECISE")) {
                        std::cerr<<std::setprecision(17)
                                 <<"    PRECISE pre-draw: stream="
                                 <<stochasticSkipStream
                                 <<" hazard="<<stochasticSkipHazard
                                 <<" threshold="<<stochasticSkipThreshold
                                 <<" E="<<elements.specificEnergy
                                 <<" L="<<elements.specificAngularMomentum
                                 <<" Ldir=("<<angularMomentumDirection.x
                                 <<","<<angularMomentumDirection.y
                                 <<","<<angularMomentumDirection.z<<")"
                                 <<" vcm=("<<centreOfMassVelocity.x
                                 <<","<<centreOfMassVelocity.y
                                 <<","<<centreOfMassVelocity.z<<")"
                                 <<std::setprecision(6)<<std::endl;
                    }
                    // README point E4: photonEnergyReference/eccentricityHere
                    // above were evaluated ONCE, from this checkpoint's OWN
                    // starting state, before any photon of this cascade had
                    // fired -- correct for the first photon (nothing has
                    // moved yet) but stale for every later one, because
                    // elements.specificEnergy/specificAngularMomentum below
                    // ARE updated per photon within this same while loop.
                    // Measured effect of not refreshing: photons 2 and 3 of
                    // a 3-photon cascade came out 5.8x and 13.5x too small.
                    // Fix: for every photon after the first, recompute the
                    // period/eccentricity/energy-quantum reference from the
                    // CURRENT state directly (energyRatio=1 -- an exact
                    // value needs no envelope extrapolation, unlike the
                    // first photon, which still uses the checkpoint's own
                    // sAtPhoton/energyRatio machinery below because for it
                    // period/eccentricityHere ARE still the current state).
                    // orbitsToSkip/jumpParameter/skipHazard themselves are
                    // NOT re-derived here: they describe how many orbits
                    // this checkpoint's hazard integral spans and how the
                    // Poisson threshold-crossing bookkeeping already in
                    // flight (stochasticSkipHazard/stochasticSkipThreshold)
                    // is being consumed, independent of which reference a
                    // given photon's OWN energy/harmonic draw uses.
                    double effectivePhotonEnergyReference=photonEnergyReference;
                    double effectiveEccentricityHere=eccentricityHere;
                    // The period and orbital energy the reference above was
                    // built from.  Kept so the quantum can be re-evaluated AT
                    // the emission instead of scaled to it -- see the
                    // photonEnergy line below for why that distinction
                    // matters.
                    double referencePeriod=period;
                    double referenceOrbitalEnergy=
                        reducedMass*std::abs(elements.specificEnergy);
                    bool useExactEnergyRatio=false;
                    if(cascadeStateAlreadyMoved) {
                        const OsculatingElements currentElements{
                            elements.specificEnergy,
                            elements.specificAngularMomentum};
                        const double refreshedPeriod=regularizedPeriod(
                            currentElements,attractionParameter,
                            separationFloor());
                        // Same prescription as photonEnergyReference, not a
                        // bare hbar*omega: see quantumFor's comment.
                        effectivePhotonEnergyReference=quantumFor(
                            refreshedPeriod,
                            reducedMass*std::abs(elements.specificEnergy));
                        referencePeriod=refreshedPeriod;
                        referenceOrbitalEnergy=
                            reducedMass*std::abs(elements.specificEnergy);
                        const double refreshedEccentricitySquared=
                            std::max(0.0,1.0
                                +2.0*elements.specificEnergy
                                    *elements.specificAngularMomentum
                                    *elements.specificAngularMomentum
                                    /(attractionParameter
                                        *attractionParameter));
                        effectiveEccentricityHere=
                            std::sqrt(refreshedEccentricitySquared);
                        useExactEnergyRatio=true;
                    }
                    stochasticSkipHazard-=stochasticSkipThreshold;
                    hazardConsumedThisSkip+=stochasticSkipThreshold;
                    // Position within [0,1] of this skip where the running
                    // hazard integral reaches this photon's threshold,
                    // found by inverting the same closed form above.  A
                    // threshold consumed mostly out of hazard CARRIED IN
                    // from the previous skip (hFraction saturating at the
                    // clamp) is attributed to this skip's own start
                    // instead -- a boundary approximation, not exact.
                    // Measured, not just flagged (README point E4): in a
                    // 3-photon cascade within one skip call, all three got
                    // an IDENTICAL photonEnergy despite |E| growing by an
                    // order of magnitude between them, because the
                    // threshold was large enough that hFraction saturated
                    // for every one of them -- sAtPhoton pins to
                    // jumpParameter (the approximation's own ceiling)
                    // regardless of how much further the true state has
                    // already moved.  Photons 2 and 3 in that cascade came
                    // out 5.8x and 13.5x too small relative to
                    // photonEnergyReference recomputed from their own,
                    // already-updated E -- growing without bound deeper
                    // into a cascade.  FIXED below (README point E4): this
                    // paragraph still describes the approximation correctly
                    // for the FIRST photon of a cascade (period/
                    // eccentricityHere/photonEnergyReference above ARE the
                    // current state for it, nothing has moved yet) -- the
                    // cascadeStateAlreadyMoved block a few lines down
                    // refreshes them from the true current state for every
                    // photon after the first, instead -- so sAtPhoton/
                    // energyRatio below now only ever apply to that first
                    // photon, for which they are exact, not an
                    // approximation.
                    const double hFraction=skipHazard>0.0
                        ?std::clamp(
                            hazardConsumedThisSkip/skipHazard,0.0,1.0)
                        :1.0;
                    const double base=jumpParameter>1.0e-12
                        ?1.0-std::pow(1.0-jumpParameter,1.0/3.0):1.0;
                    // Envelope shape, fifth site.  Inverting the hazard
                    // integral gives where in a SINKING skip the threshold
                    // is reached.  On a flat one the hazard rate is
                    // constant, so the position is the hazard fraction
                    // itself and the quantum has not moved: energyRatio=1.
                    // Left as the envelope form the first photon of every
                    // stochastic skip came out up to 43% too energetic at
                    // s_max=0.30, which is most of the residual step
                    // dependence that survived the first four sites.
                    const double x=isStochastic?hFraction
                        :(jumpParameter>1.0e-12
                        ?(1.0-std::pow(1.0-hFraction*base,3.0))
                            /jumpParameter
                        :hFraction);
                    const double sAtPhoton=
                        jumpParameter*std::clamp(x,0.0,1.0);
                    const double energyRatio=isStochastic?1.0
                        :std::pow(1.0-sAtPhoton,-2.0/3.0);
                    // CREM_HARMONIC: which harmonic of omega_orb this
                    // specific event actually belongs to -- see
                    // eccentricOrbitHazardSuppression's own comment.
                    // Sampled independently of the hazard-rate correction
                    // above (that one only rescales HOW OFTEN events fire,
                    // this one decides, given that one just fired, which
                    // harmonic it is), from the directly-tabulated 2D
                    // quantile table (see eccentricOrbitHarmonicNumber's
                    // own comment -- no eccentricity gate needed: unlike
                    // the scale-invariance-based version this replaced,
                    // every table entry is independently computed at its
                    // own eccentricity, not extrapolated from a
                    // higher-eccentricity calibration set).  Uses
                    // effectiveEccentricityHere, NOT the once-per-checkpoint
                    // eccentricityHere the hazard-rate/hazardSuppression
                    // integral above is still (correctly) frozen at -- that
                    // integral genuinely describes the whole skip in
                    // aggregate, but THIS specific photon's own harmonic
                    // should reflect the orbit it actually fired from,
                    // refreshed above for every photon after the first in
                    // the same cascade (README point E4).
                    // Which channel THIS photon belongs to, drawn with
                    // probability equal to that channel's share of the
                    // combined COUNT rate (not power: a rare, large quantum
                    // still fires only once).  The two hazards above are
                    // already counts, so their ratio is exactly that share.
                    // Mirrors the resolved mechanical path's own channel draw
                    // in crem_trajectory.hpp.
                    const double magneticChannelShare=skipHazard>0.0
                        ?magneticSkipHazard/skipHazard:0.0;
                    // CREM_FORCE_M1 overrides the channel probability, the
                    // same "anything other than the physical value is a
                    // numerical experiment" shape as --zpf-scale.  It exists
                    // because the M1 branch is otherwise unreachable in
                    // practice and so would ship untested: the measured share
                    // runs 4.8e-19 at the n=2 start to 8.5e-15 by the time the
                    // orbit has tightened, i.e. no M1 photon is ever drawn in
                    // a real run.  Forced to 1 it confirms what the branch
                    // does -- harmonicNumber comes out 1 for every photon, and
                    // the emission direction stops lying on the orbital normal
                    // (measured: cos(theta) from its own axis 0.943 against
                    // dot(direction, Ldir) 0.888 for the same photon).
                    const char* forcedMagneticShare=std::getenv("CREM_FORCE_M1");
                    // One uniform for the channel, as before; E2 takes the
                    // next slice of it (audit 396), which is empty without a
                    // quadrupole, so the draw sequence is unchanged for e+e-.
                    const double channelUniform=skipHazard>0.0
                        ?drawUniformUnit(stochasticSkipStream):1.0;
                    const bool magneticPhoton=skipHazard>0.0
                        &&channelUniform
                            <(forcedMagneticShare
                                ?std::atof(forcedMagneticShare)
                                :magneticChannelShare);
                    // CREM_FORCE_E2 (audit 396, measurement): forces the E2
                    // channel, the same shape as CREM_FORCE_M1 -- the natural
                    // share is ~alpha^2 and would ship the branch untested.
                    const char* forcedQuadrupoleShare=std::getenv("CREM_FORCE_E2");
                    const double quadrupoleChannelShare=skipHazard>0.0
                        ?(forcedQuadrupoleShare&&quadrupoleSkipHazard>0.0
                            ?std::atof(forcedQuadrupoleShare)
                            :quadrupoleSkipHazard/skipHazard):0.0;
                    const bool quadrupolePhoton=!magneticPhoton
                        &&quadrupoleChannelShare>0.0
                        &&channelUniform<magneticChannelShare
                                         +quadrupoleChannelShare;
                    // Audit 585: an E1 photon from l >= 1 is Delta l = +1
                    // with the share of the counter-rotating midpoint count
                    // (drawn only where such channels exist, so the other
                    // states keep their stream bit for bit).
                    // CREM_FORCE_UP_CHANNEL (measurement): forces the branch.
                    const bool upPhoton=!magneticPhoton&&!quadrupolePhoton
                        &&upSkipHazard>0.0&&electricSkipHazard>0.0
                        &&(std::getenv("CREM_FORCE_UP_CHANNEL")!=nullptr
                           ||drawUniformUnit(stochasticSkipStream)
                               <upSkipHazard/electricSkipHazard);
                    // Audit 1411: the Stark photon of rule S (2S -> 1S through
                    // the 2p admixture: harmonic 1, L unchanged), drawn only
                    // where the Stark channel exists.
                    const bool starkPhoton=!magneticPhoton&&!quadrupolePhoton
                        &&!upPhoton&&starkSkipHazard>0.0&&electricSkipHazard>0.0
                        &&(starkSkipHazard>=electricSkipHazard
                           ||drawUniformUnit(stochasticSkipStream)
                               *(electricSkipHazard-upSkipHazard)
                               <starkSkipHazard);
                    if(starkPhoton) ++result.starkPhotonCount;
                    // Audit 1418: the S photon's level shift (recorded photon only).
                    const double starkLevelShift=starkPhoton?starkHere.shift:0.0;
                    if(starkPhoton) result.starkShiftImportJoules+=starkLevelShift;
                    const PhotonMultipole photonType=magneticPhoton
                        ?PhotonMultipole::M1
                        :(quadrupolePhoton?PhotonMultipole::E2
                                          :PhotonMultipole::E1);
                    // E2: harmonic k AND projection m from the quadrupole's
                    // own Kepler spectrum (multipole_photons.hpp).
                    const QuadrupoleHarmonic quadrupoleDraw=quadrupolePhoton
                        ?(sStateQuadrupoleRule&&sStateQuadrupoleRateTotal>0.0
                            ?[&]{   // audit 583: channel from the E2 mode rates, m = -2
                                const double u=drawUniformUnit(stochasticSkipStream)
                                    *sStateQuadrupoleRateTotal;
                                double acc=0.0; int k=static_cast<int>(sStateQuadrupoleRates.size());
                                for(size_t i=0;i<sStateQuadrupoleRates.size();++i) {
                                    acc+=sStateQuadrupoleRates[i];
                                    if(u<acc) { k=static_cast<int>(i)+1; break; }
                                }
                                return QuadrupoleHarmonic{k,-2,0.0};
                            }()
                            :(e2Ebk&&e2EbkTotal>0.0)   // audit 736: channel from the EBK rates
                            ?drawEbkQuadrupoleChannel(e2EbkChannels,e2EbkTotal,
                                e2EbkLevel,e2EbkAngular,
                                drawUniformUnit(stochasticSkipStream))
                            :drawQuadrupoleHarmonic(effectiveEccentricityHere,
                                drawUniformUnit(stochasticSkipStream)))
                        :QuadrupoleHarmonic{1,0,0.0};
                    if(quadrupolePhoton) ++result.quadrupolePhotonCount;
                    if(std::getenv("CREM_DEBUG_MULTIPOLE"))
                        std::fprintf(stderr,"MULTIPOLE type=%s k=%d m=%d "
                            "L/hbar=%.6f e=%.6f shareE2=%.6e shareM1=%.6e\n",
                            photonMultipoleName(photonType),
                            quadrupolePhoton?quadrupoleDraw.k:0,
                            quadrupoleDraw.m,
                            elements.specificAngularMomentum*reducedMass/hbar,
                            effectiveEccentricityHere,
                            skipHazard>0.0?quadrupoleSkipHazard/skipHazard:0.0,
                            magneticChannelShare);
                    if(std::getenv("CREM_DEBUG_M1"))
                        std::cerr<<"    M1_CHANNEL share="<<magneticChannelShare
                            <<" magneticPhoton="<<magneticPhoton
                            <<" precessionAxis="
                            <<magneticEmissionForLoss.precessionAxis.norm()
                            <<" P_M1/P_E1="<<(electricPowerForLoss>0.0
                                ?magneticEmissionForLoss.power
                                    /electricPowerForLoss:0.0)<<'\n';
                    // M1 IS A SPIN FLIP (audit 397; CREM_M1_ORBITAL_QUANTUM=1
                    // restores the orbital quantum hbar omega_orb of audits
                    // before 396).  The magnetic dipole photon (j = 1, even
                    // parity, Delta l = 0) leaves the orbit -- n and L -- as
                    // it is and takes its energy and its hbar from the spins:
                    // one moment turns over (|Delta S| = hbar), and the
                    // photon carries U_before - U_after of the spin coupling
                    // (spinCouplingEnergy, the same U the HFS and the
                    // annihilation W use).  From o-Ps (antiparallel moments)
                    // that is the 1^3S1 -> 1^1S0 transition at the model's
                    // HFS; from p-Ps no flip lowers U, so the photon is
                    // refused -- there is no lower spin state, although the
                    // classical coherent moment of p-Ps radiates M1.  The flip
                    // that releases more energy is taken.  The jump is
                    // reported to the spin-energy ledger as paid (audit 378's
                    // convention), and the photon's recoil (~1e-4 eV) is
                    // neglected.
                    static const bool m1OrbitalQuantum=
                        std::getenv("CREM_M1_ORBITAL_QUANTUM")!=nullptr;
                    if(magneticPhoton&&!m1OrbitalQuantum&&isStochastic
                       &&elements.specificEnergy<0.0
                       &&elements.specificAngularMomentum>0.0) {
                        const double semi=attractionParameter
                            /(2.0*std::abs(elements.specificEnergy));
                        const double ecc=std::min(0.999999,std::sqrt(
                            std::max(0.0,1.0+2.0*elements.specificEnergy
                                *elements.specificAngularMomentum
                                *elements.specificAngularMomentum
                                /(attractionParameter*attractionParameter))));
                        const double angular=
                            elements.specificAngularMomentum*reducedMass;
                        const auto spinU=[&](const Vec3& a,const Vec3& b) {
                            return spinCouplingEnergy(semi,ecc,
                                angularMomentumDirection,periapsisDirection,
                                a,b,angular);
                        };
                        const double before=spinU(firstDipole,secondDipole);
                        const double flipFirst=before
                            -spinU(-firstDipole,secondDipole);
                        const double flipSecond=before
                            -spinU(firstDipole,-secondDipole);
                        const bool firstFlips=flipFirst>=flipSecond;
                        const double spinFlipEnergy=std::max(flipFirst,flipSecond);
                        if(!(spinFlipEnergy>0.0)||!std::isfinite(spinFlipEnergy)) {
                            ++result.refusedMagneticFlips;
                            stochasticSkipThreshold=
                                drawEmissionThreshold(stochasticSkipStream);
                            continue;
                        }
                        if(firstFlips) firstDipole=-firstDipole;
                        else secondDipole=-secondDipole;
                        previousDipoleEnergy-=spinFlipEnergy;
                        if(gSpinQuantization)
                            gSingletSpinTransport=
                                contactTwoPhotonWeight(firstDipole,secondDipole)>0.5;
                        radiatedEnergyTotal+=spinFlipEnergy;
                        result.quantizedEmittedEnergyJoules+=spinFlipEnergy;
                        ++result.emittedPhotonCount;
                        ++result.magneticPhotonCount;
                        result.magneticFlipEnergyJoules+=spinFlipEnergy;
                        if(std::getenv("CREM_DEBUG_MULTIPOLE"))
                            std::fprintf(stderr,"MULTIPOLE M1 spin flip "
                                "E=%.6e J (%.6f GHz) %s moment, w after %.3f\n",
                                spinFlipEnergy,spinFlipEnergy/(2.0*pi*hbar)/1e9,
                                firstFlips?"first":"second",
                                contactTwoPhotonWeight(firstDipole,secondDipole));
                        stochasticSkipThreshold=
                            drawEmissionThreshold(stochasticSkipStream);
                        continue;
                    }
                    if(magneticPhoton) ++result.magneticPhotonCount;
                    // An M1 photon carries NO orbital harmonic.  The harmonic
                    // series eccentricOrbitHarmonicNumber samples is the
                    // Fourier content of the Kepler orbit itself -- the
                    // orbiting charge's E1 spectrum -- and the precessing
                    // coherent moment simply does not have it; its emission
                    // sits near the precession rate, which is why the
                    // mechanical path keeps M1 at the unified fundamental
                    // too.  Drawing an n=39 harmonic for an M1 photon would
                    // multiply its energy by a spectral structure belonging
                    // to a different source.
                    const int harmonicNumber=quadrupolePhoton
                        ?quadrupoleDraw.k
                        :starkPhoton?1   // audit 1411: n -> n - 1
                        :upPhoton
                        ?[&]{   // audit 585: channel n' = n - s from the up shares
                            const double u=drawUniformUnit(stochasticSkipStream)
                                *upRateTotal;
                            double acc=0.0;
                            for(size_t i=0;i<upRates.size();++i) {
                                acc+=upRates[i];
                                if(u<acc) return static_cast<int>(i)+1;
                            }
                            return static_cast<int>(upRates.size());
                        }()
                        :(downChannelRule()&&harmonicCorrection&&!magneticPhoton
                          &&actionPhotonRule()&&!e1NetTorqueRate()
                          &&elements.specificEnergy<0.0
                          &&elements.specificAngularMomentum*reducedMass>=hbar*(1.0-1.0e-9))
                        ?[&]{   // audit 613: channel n' from the G midpoint shares
                            const double u=drawUniformUnit(stochasticSkipStream);
                            const int nLev=static_cast<int>(std::lround(std::sqrt(
                                pairBindingEnergy(activePair)
                                /(reducedMass*std::abs(elements.specificEnergy)))));
                            const int lNow=static_cast<int>(std::floor(
                                elements.specificAngularMomentum*reducedMass/hbar+1.0e-6));
                            if(lNow<1||nLev-1<lNow) return 1;
                            const std::vector<double> w=downChannelShares(nLev,lNow);
                            double tot=0.0; for(double x: w) tot+=x;
                            double acc=0.0;
                            for(size_t i=0;i<w.size();++i) {
                                acc+=w[i]/tot;
                                if(u<acc) return nLev-(lNow+static_cast<int>(i));
                            }
                            return nLev-(lNow+static_cast<int>(w.size())-1);
                        }()
                        :(sStateRule&&!magneticPhoton&&sStateRateTotal>0.0)
                        ?[&]{
                            const double u=drawUniformUnit(stochasticSkipStream)
                                *sStateRateTotal;
                            double acc=0.0;
                            for(size_t i=0;i<sStateRates.size();++i) {
                                acc+=sStateRates[i];
                                if(u<acc) return static_cast<int>(i)+1;
                            }
                            return static_cast<int>(sStateRates.size());
                        }()
                        :(harmonicCorrection&&!magneticPhoton)
                        ?std::max(1,static_cast<int>(std::lround(
                            eccentricOrbitHarmonicNumber(
                                effectiveEccentricityHere,
                                drawUniformUnit(stochasticSkipStream),
                                !e1NetTorqueRate()
                                &&axialPhotonSpinSign(
                                    elements.specificAngularMomentum
                                    *reducedMass)>0.0))))
                        :1;
                    // ORBITAL ANGULAR MOMENTUM THE PHOTON TAKES, by type
                    // (audit 396): E1 keeps axialPhotonSpinSign at every site
                    // below (bit for bit); M1 takes none (Delta l = 0, spin
                    // flip); E2 takes m hbar with the Delta l rule of
                    // photonOrbitalTransferHbar.
                    const double photonTransferHbar=photonOrbitalTransferHbar(
                        photonType,quadrupoleDraw.m,
                        elements.specificAngularMomentum*reducedMass/hbar,
                        axialPhotonSpinSign(
                            elements.specificAngularMomentum*reducedMass));
                    const auto transferAt=[&](double angular) {
                        return photonType==PhotonMultipole::E1
                            ?(starkPhoton?0.0:upPhoton?-1.0:axialPhotonSpinSign(angular))
                            :photonTransferHbar;
                    };
                    // Audit 504 (import 20): Delta m along B and its energy.
                    bool zeemanPhoton=false;
                    double zeemanDeltaM=0.0, zeemanEnergy=0.0;
                    Vec3 zeemanAxis{}, zeemanAfterHat{};
                    if(zeemanPhotonEnabled()&&gExternalMagneticField.norm()>0.0
                       &&photonType==PhotonMultipole::E1
                       &&photonSpinAlongOrbitalAxis()) {
                        zeemanAxis=gExternalMagneticField
                            *(1.0/gExternalMagneticField.norm());
                        const double angularNow=
                            elements.specificAngularMomentum*reducedMass;
                        const Vec3 orbitalNow=angularMomentumDirection*angularNow;
                        const double angularAfter=std::abs(angularNow
                            -hbar*transferAt(angularNow));
                        (void)orbitalNow;
                        const double u=drawUniformUnit(stochasticSkipStream);
                        const ZeemanPhotonChoice choice=zeemanPhotonChoice(
                            angularMomentumDirection,angularNow,angularAfter,
                            zeemanAxis,u,transferAt(angularNow));
                        if(choice.valid) {
                            zeemanDeltaM=choice.deltaM;
                            zeemanAfterHat=choice.afterHat;
                            // Audit 685: Delta m from Born's rule on the 661 Hamiltonian.
                            if(pairBornDeltaM()&&pairFieldEigenEnabled()&&!particleAntiparticlePair()
                               &&firstDipole.norm()>0.0&&secondDipole.norm()>0.0
                               &&std::abs(firstMass-secondMass)>1.0e-9*firstMass
                               &&elements.specificEnergy<0.0&&elements.specificAngularMomentum>0.0
                               &&std::lround(angularNow/hbar-0.5)==1&&angularAfter<hbar*(1.0-1.0e-9)) {
                                const double binding=pairBindingEnergy(activePair);
                                const double nRung=std::round(std::sqrt(binding
                                    /(std::abs(elements.specificEnergy)*reducedMass)));
                                if(nRung-static_cast<double>(harmonicNumber)>=1.0) {
                                    const bool firstLight=firstMass<secondMass;
                                    const double sgn1=firstCharge<0.0?-1.0:1.0, sgn2=secondCharge<0.0?-1.0:1.0;
                                    const double m1=firstDipole.norm(), m2=secondDipole.norm();
                                    Vec3 e1,e2,b;
                                    psFieldFrame(gExternalMagneticField,e1,e2,b);
                                    const double semi2=attractionParameter
                                        /(2.0*binding/(nRung*nRung*reducedMass));
                                    const double sL=firstLight?sgn1:sgn2, mL=firstLight?m1:m2,
                                        mH=firstLight?m2:m1;
                                    const auto level=[&](double spinSign) {
                                        const Vec3 light=b*(spinSign*sL*mL), heavy=b*mH;
                                        return firstLight
                                            ?sommerfeldLevelFineStructureEnergy(semi2,b,light,heavy,1.5*hbar)
                                            :sommerfeldLevelFineStructureEnergy(semi2,b,heavy,light,1.5*hbar);
                                    };
                                    const double E[2]={level(-1.0),level(1.0)};
                                    const double qLight=firstLight?firstCharge:secondCharge,
                                        qHeavy=firstLight?secondCharge:firstCharge;
                                    const double massLight=firstLight?firstMass:secondMass;
                                    const double gLight=std::abs(firstLight?firstGFactor:secondGFactor);
                                    const double A[2]={
                                        hyperfineConstantPerIJ(semi2,1,0.5,qLight,qHeavy,massLight,gLight,mH),
                                        hyperfineConstantPerIJ(semi2,1,1.5,qLight,qHeavy,massLight,gLight,mH)};
                                    const double Bm=gExternalMagneticField.norm();
                                    const double a1=-sgn1*m1*Bm, a2=-sgn2*m2*Bm;
                                    const double aL=hbar*dot(secularLarmorAngularVelocity(),b);
                                    std::array<double,12> w; std::array<double,144> V;
                                    psJacobiEigen<12>(pairTwoPHamiltonian(E,A,aL,a1,a2,firstLight),w,V);
                                    const auto inFrame=[&](const Vec3& v){ return Vec3{dot(v,e1),dot(v,e2),dot(v,b)}; };
                                    std::complex<double> lc[3], c1[2], c2[2], psi12[12];
                                    psCoherentL1(inFrame(angularMomentumDirection),lc);
                                    psCoherentHalf(inFrame(firstDipole*(sgn1/m1)),c1);
                                    psCoherentHalf(inFrame(secondDipole*(sgn2/m2)),c2);
                                    for(int i=0;i<3;++i) for(int p=0;p<2;++p) for(int q=0;q<2;++q)
                                        psi12[4*i+2*p+q]=gSingletSpinTransport
                                            ?lc[i]*((p==0&&q==1)?std::sqrt(0.5):(p==1&&q==0)?-std::sqrt(0.5):0.0)
                                            :lc[i]*c1[p]*c2[q];
                                    double pB[3]={0,0,0}, pBt=0.0;
                                    for(int k=0;k<12;++k) {
                                        std::complex<double> o=0.0;
                                        for(int j=0;j<12;++j) o+=V[j*12+k]*psi12[j];
                                        for(int ii=0;ii<3;++ii) for(int a=0;a<4;++a)
                                            pB[ii]+=std::norm(o)*V[(4*ii+a)*12+k]*V[(4*ii+a)*12+k];
                                    }
                                    pBt=pB[0]+pB[1]+pB[2];
                                    if(pBt>0.0) {
                                        std::uint64_t bornStream=splitMix64(seed^0x685d3a11ULL
                                            ^static_cast<std::uint64_t>(result.emittedPhotonCount));
                                        const double ub=drawUniformUnit(bornStream);
                                        int ii=2; double acc=0.0;
                                        for(int r=0;r<3;++r) { acc+=pB[r]/pBt; if(ub<acc) { ii=r; break; } }
                                        const double dm=1.0-ii;   // block ii = 1 - Delta m
                                        const double along=dot(angularMomentumDirection,zeemanAxis)*angularNow;
                                        const double alongAfter=std::clamp((along-dm*hbar)/angularAfter,-1.0,1.0);
                                        Vec3 perp=angularMomentumDirection-zeemanAxis*dot(angularMomentumDirection,zeemanAxis);
                                        if(!(perp.norm()>1.0e-12)) perp=orbitPlaneDirection(zeemanAxis,{});
                                        perp=perp*(1.0/perp.norm());
                                        const double dJz=(along-dm*hbar)-alongAfter*angularAfter;
                                        const double dE=dJz*dot(secularLarmorAngularVelocity(),zeemanAxis);
                                        if(std::getenv("CREM_DEBUG_BORN"))
                                            std::fprintf(stderr,"PAIR BORNDM pB %.9f %.9f %.9f classical %d born %d"
                                                " dJz %.9e dE %.9e\n",pB[0]/pBt,pB[1]/pBt,pB[2]/pBt,
                                                static_cast<int>(std::lround(choice.deltaM)),static_cast<int>(dm),
                                                dJz/hbar,dE);
                                        zeemanDeltaM=dm;
                                        zeemanAfterHat=zeemanAxis*alongAfter
                                            +perp*std::sqrt(std::max(0.0,1.0-alongAfter*alongAfter));
                                    }
                                }
                            }
                            zeemanEnergy=zeemanDeltaM*hbar
                                *dot(secularLarmorAngularVelocity(),zeemanAxis);
                            zeemanPhoton=true;
                        }
                    }
                    // The quantum is EVALUATED at the emission, not scaled
                    // to it from the checkpoint.
                    //
                    // The old form multiplied the checkpoint's quantum by
                    // energyRatio^1.5.  That exponent belongs to hbar*omega
                    // and to nothing else: omega ~ |E|^(3/2), so for the
                    // classical quantum it is exact at every n.  The Bohr
                    // level difference has its own exponent, measured
                    // d ln Q/d ln|E| = 1.76 at n=4, 2.33 at n=2, 3.25 at
                    // n=1.5, diverging as n -> 1 -- which is exactly the
                    // region a ladder exists to serve.  Scaling any quantum
                    // but hbar*omega through that line is wrong, and worse
                    // the lower the orbit goes.
                    //
                    // Evaluating quantumFor at the emission's own period and
                    // energy is right for every prescription and needs no
                    // per-quantum exponent.  The orbit obeys |E| ~ ratio and
                    // T ~ |E|^(-3/2), so those are the arguments below.  For
                    // hbar*omega it reproduces the old expression exactly:
                    // hbar*2*pi/(T/ratio^1.5) = (hbar*2*pi/T)*ratio^1.5, so
                    // the default path is unchanged bit for bit, which is
                    // checked.
                    const double emissionRatio=
                        useExactEnergyRatio?1.0:energyRatio;
                    const double emissionScale=std::pow(emissionRatio,1.5);
                    // The harmonic goes INTO quantumFor: k x hbar*omega on the
                    // classical path (bit-identical to multiplying outside),
                    // E(n) - E(n-k) on the ladder (audit 322).
                    if(photonType!=PhotonMultipole::E1)
                        photonTransferOverride=photonTransferHbar;
                    else if(upPhoton) photonTransferOverride=-1.0;   // audit 585
                    else if(starkPhoton) photonTransferOverride=0.0;   // audit 1411: L' = L
                    double photonEnergy=quantumFor(
                            referencePeriod/emissionScale,
                            referenceOrbitalEnergy*emissionRatio,
                            static_cast<double>(harmonicNumber));
                    photonTransferOverride=
                        std::numeric_limits<double>::quiet_NaN();
                    // SPIN-ENERGY JUMP CARRIED BY THE PHOTON (audit 378,
                    // default with the QR contact; CREM_NO_PHOTON_SPIN_JUMP=1
                    // leaves it to the orbit as in audit 334).  The photon
                    // changes L and the level, and with them the spin
                    // coupling U (the Fermi term of 1s has no counterpart in
                    // 2p).  The level difference of the pair is the ladder
                    // gap plus U_before - U_after, so the photon takes that
                    // and the orbit still lands on the ladder; the spin
                    // bookkeeping below is told the jump is paid.
                    // Import 23 (audit 547): the first photon after a
                    // formation in a 2P field eigenstate, if it reaches l = 0,
                    // projects the spin state Tr_L |k><k| on the 1S field
                    // eigenstates; the spins after the photon are the
                    // classical image of the drawn state (assigned once the
                    // ledger has the state before the photon), and the
                    // photon carries the spin-energy difference below.
                    bool eigenPending=false, eigenEnds=false, eigenSinglet=false;
                    double eigenDeltaE=0.0;   // 1S triplet - singlet (audit 651)
                    Vec3 eigenFirst=firstDipole, eigenSecond=secondDipole;
                    PsFieldEigenImage eigenImage;
                    if(gPsFieldEigen.active&&elements.specificEnergy<0.0
                       &&elements.specificAngularMomentum>0.0) {
                        const double angularNow=
                            elements.specificAngularMomentum*reducedMass;
                        const double angularAfter=std::abs(angularNow
                            -hbar*transferAt(angularNow));
                        const double energyAfter=
                            elements.specificEnergy-photonEnergy/reducedMass;
                        eigenEnds=true;
                        if(angularAfter<hbar*(1.0-1.0e-9)&&energyAfter<0.0) {
                            const double semi=attractionParameter
                                /(2.0*std::abs(energyAfter));
                            const double ecc=std::min(0.999999,std::sqrt(
                                std::max(0.0,1.0+2.0*energyAfter
                                    *(angularAfter/reducedMass)
                                    *(angularAfter/reducedMass)
                                    /(attractionParameter*attractionParameter))));
                            const Vec3 b=gPsFieldEigen.b;
                            const double sgn1=firstCharge<0.0?-1.0:1.0,
                                sgn2=secondCharge<0.0?-1.0:1.0;
                            const double m1=firstDipole.norm(), m2=secondDipole.norm();
                            const double triplet=spinCouplingEnergy(semi,ecc,
                                angularMomentumDirection,periapsisDirection,
                                b*(sgn1*m1),b*(sgn2*m2),angularAfter);
                            const double singletE=spinCouplingEnergy(semi,ecc,
                                angularMomentumDirection,periapsisDirection,
                                b*(sgn1*m1),b*(-sgn2*m2),angularAfter);
                            std::uint64_t stream=gPsFieldEigen.stream;
                            const double u=drawUniformUnit(stream);
                            const double psi=2.0*pi*drawUniformUnit(stream);
                            eigenDeltaE=triplet-singletE;
                            eigenImage=psFieldEigenAtPhoton(triplet-singletE,u,psi);
                            eigenFirst=eigenImage.n1*(sgn1*m1);
                            eigenSecond=eigenImage.n2*(sgn2*m2);
                            eigenSinglet=eigenImage.singlet&&!psSingletFieldImage();
                            eigenPending=true;
                        }
                    }
                    // Audit 661: the field eigenstates at the photon for pairs that are
                    // not particle-antiparticle (default since audit 670; CREM_NO_PAIR_FIELD_EIGEN=1 off).  The
                    // classical state at the photon, |L^>|s1^>|s2^>, projected on the 2P
                    // eigenstates of the quantum F_H (pairTwoPHamiltonian) with the
                    // engine's numbers on the rung; k drawn with P(k) |<m_L = Delta m|k>|^2
                    // (Delta m of the Zeeman photon), the 1S state from the spin part of
                    // that component by Born's rule (Breit-Rabi), the photon carries
                    // E_2P(k) - E_1S(q) on the ladder gap, the spins take the 1S image.
                    // Audit 662: a pair holding a prepared singlet (gSingletSpinTransport) is
                    // projected as |L^> (x) |S>, as at the formation of import 23 (547).
                    bool pairEigenPending=false, pairEigenApplied=false;
                    double pairEigenJump=0.0, pairEigenGapShift=0.0, pairEigenE2P=0.0,
                        pairEigenE1S=0.0, pairEigenWeight=0.0;
                    double pairEigenHbar=0.0, pairEigenHu=0.0;   // audit 666
                    int pairEigenK=-1;
                    if(pairFieldEigenEnabled()&&!eigenPending&&!particleAntiparticlePair()
                       &&zeemanPhoton&&photonType==PhotonMultipole::E1
                       &&firstDipole.norm()>0.0&&secondDipole.norm()>0.0
                       &&std::abs(firstMass-secondMass)>1.0e-9*firstMass
                       &&elements.specificEnergy<0.0&&elements.specificAngularMomentum>0.0) {
                        const double angularNow=elements.specificAngularMomentum*reducedMass;
                        const double angularAfter=std::abs(angularNow-hbar*transferAt(angularNow));
                        const int lBefore=static_cast<int>(std::lround(angularNow/hbar-0.5));
                        const double binding=pairBindingEnergy(activePair);
                        const double nEff=std::sqrt(binding
                            /(std::abs(elements.specificEnergy)*reducedMass));
                        const double nRung=std::round(nEff), h=static_cast<double>(harmonicNumber);
                        const auto gapAt=[&](double n){ return modeBeatEnergy(binding,n,n-h); };
                        if(lBefore==1&&angularAfter<hbar*(1.0-1.0e-9)&&nRung-h>=1.0
                           &&std::abs(photonEnergy/gapAt(nEff)-1.0)<1.0e-9) {
                            const bool firstLight=firstMass<secondMass;
                            const double sgn1=firstCharge<0.0?-1.0:1.0, sgn2=secondCharge<0.0?-1.0:1.0;
                            const double m1=firstDipole.norm(), m2=secondDipole.norm();
                            const double Bm=gExternalMagneticField.norm();
                            Vec3 e1,e2,b;
                            psFieldFrame(gExternalMagneticField,e1,e2,b);
                            const double eSpecific2=-binding/(nRung*nRung*reducedMass),
                                eSpecific1=-binding/((nRung-h)*(nRung-h)*reducedMass);
                            const double semi2=attractionParameter/(2.0*std::abs(eSpecific2)),
                                semi1=attractionParameter/(2.0*std::abs(eSpecific1));
                            const double L2=1.5*hbar, L1=0.5*hbar;
                            // fine-structure levels k = 1, 2: the light spin along -+ L^ = b
                            const double sL=firstLight?sgn1:sgn2, mL=firstLight?m1:m2,
                                mH=firstLight?m2:m1;
                            const auto level=[&](double spinSign) {
                                const Vec3 light=b*(spinSign*sL*mL), heavy=b*mH;
                                return firstLight
                                    ?sommerfeldLevelFineStructureEnergy(semi2,b,light,heavy,L2)
                                    :sommerfeldLevelFineStructureEnergy(semi2,b,heavy,light,L2);
                            };
                            const double E[2]={level(-1.0),level(1.0)};
                            const double qLight=firstLight?firstCharge:secondCharge,
                                qHeavy=firstLight?secondCharge:firstCharge;
                            const double massLight=firstLight?firstMass:secondMass;
                            const double gLight=std::abs(firstLight?firstGFactor:secondGFactor);
                            const double A[2]={
                                hyperfineConstantPerIJ(semi2,1,0.5,qLight,qHeavy,massLight,gLight,mH),
                                hyperfineConstantPerIJ(semi2,1,1.5,qLight,qHeavy,massLight,gLight,mH)};
                            const double a1=-sgn1*m1*Bm, a2=-sgn2*m2*Bm;
                            const double aL=hbar*dot(secularLarmorAngularVelocity(),b);
                            std::array<double,12> w; std::array<double,144> V;
                            psJacobiEigen<12>(pairTwoPHamiltonian(E,A,aL,a1,a2,firstLight),w,V);
                            const auto inFrame=[&](const Vec3& v){ return Vec3{dot(v,e1),dot(v,e2),dot(v,b)}; };
                            const auto coherent=[&](const Vec3& Lhat,const Vec3& d1,const Vec3& d2,
                                                    std::complex<double>* psi) {
                                std::complex<double> lc[3], c1[2], c2[2];
                                psCoherentL1(inFrame(Lhat),lc);
                                psCoherentHalf(inFrame(d1*(sgn1/d1.norm())),c1);
                                psCoherentHalf(inFrame(d2*(sgn2/d2.norm())),c2);
                                for(int i=0;i<3;++i) for(int p=0;p<2;++p) for(int q=0;q<2;++q)
                                    psi[4*i+2*p+q]=gSingletSpinTransport   // audit 662: the prepared singlet
                                        ?lc[i]*((p==0&&q==1)?std::sqrt(0.5):(p==1&&q==0)?-std::sqrt(0.5):0.0)
                                        :lc[i]*c1[p]*c2[q];
                            };
                            std::complex<double> psi12[12];
                            coherent(angularMomentumDirection,firstDipole,secondDipole,psi12);
                            // Audit 697: the state at the photon instant.  The Strang split hands this
                            // block the spins and L of the checkpoint midpoint (T/2); a copy is
                            // transported on to the photon's own time t_ph (properTimeUpToS(sAtPhoton)).
                            if(pairPhotonInstant()>0) {
                                const double tMid=0.5*checkpointProperTime;
                                const double tPh=jumpParameter>1.0e-12
                                    ?measuredElapsed*static_cast<double>(orbitsToSkip)
                                        *(sAtPhoton/jumpParameter)*(isStochastic?1.0:(1.0-0.5*sAtPhoton))
                                    :0.0;
                                bool done=false;
                                std::complex<double> psiI[12];
                                if(tPh>=tMid) {
                                    const SecularSpinOrbitState now{
                                        angularMomentumDirection*(elements.specificAngularMomentum*reducedMass),
                                        firstDipole,secondDipole,zeroPointPhase,periapsisDirection};
                                    const SecularSpinOrbitAdvance inst=advanceCoupledSecularSpinOrbit(
                                        now,-attractionParameter/(2.0*elements.specificEnergy),reducedMass,tPh-tMid);
                                    const double ln=inst.state.orbitalAngularMomentum.norm();
                                    if(inst.completed&&ln>0.0) {
                                        coherent(inst.state.orbitalAngularMomentum*(1.0/ln),
                                            inst.state.firstDipole,inst.state.secondDipole,psiI);
                                        done=true;
                                    }
                                }
                                std::fprintf(stderr,"PAIR QM1S697 tmid %.9e tph %.9e delay %.9e done %d mid",
                                    tMid,tPh,tPh-tMid,done?1:0);
                                for(int pass=0;pass<2;++pass) {
                                    if(pass==1) std::fprintf(stderr," inst");
                                    for(int k=0;k<12;++k) {
                                        std::complex<double> o=0.0;
                                        for(int j=0;j<12;++j) o+=V[j*12+k]*((pass==1&&done)?psiI[j]:psi12[j]);
                                        std::fprintf(stderr," %.9f",std::norm(o));
                                    }
                                }
                                std::fprintf(stderr,"\n");
                                if(pairPhotonInstant()==2&&done)
                                    for(int j=0;j<12;++j) psi12[j]=psiI[j];
                            }
                            if(std::getenv("CREM_WAVE_LOCK_J")) {   // audit 703 (print only): |J_e| with rule Q's lengths at the photon
                                const Vec3 lightMoment=firstLight?firstDipole:secondDipole;
                                const double cs=dot(angularMomentumDirection*(1.0/angularMomentumDirection.norm()),
                                    lightMoment*(sL/lightMoment.norm()));
                                const double Ll=std::max(1,lBefore)+0.5;
                                std::fprintf(stderr,"PAIR JLOCK703 photon X %.12f cos %.12f\n",
                                    std::sqrt(Ll*Ll+1.0+2.0*Ll*cs),cs);
                            }
                            const int iL=1-static_cast<int>(std::lround(zeemanDeltaM));
                            if(gPairFormationEigen.traceSet) {   // audit 695 (print only): the photon's state, formation basis
                                std::fprintf(stderr,"PAIR QM1S695 photon spins %.9e checkpoint %.9e p",
                                    gPairFormationEigen.traceClock,simulatedTimeTotal);
                                for(int k=0;k<12;++k) {
                                    std::complex<double> o=0.0;
                                    for(int j=0;j<12;++j) o+=gPairFormationEigen.V[j*12+k]*psi12[j];
                                    std::fprintf(stderr," %.9f",std::norm(o));
                                }
                                std::fprintf(stderr,"\n");
                            }
                            double weight[12], total=0.0, ovlPhoton[12];   // audit 684: |<k|psi_ph>|^2
                            for(int k=0;k<12;++k) {
                                std::complex<double> o=0.0;
                                for(int j=0;j<12;++j) o+=V[j*12+k]*psi12[j];
                                double chi=0.0;
                                for(int a=0;a<4;++a) chi+=V[(4*iL+a)*12+k]*V[(4*iL+a)*12+k];
                                ovlPhoton[k]=std::norm(o);
                                weight[k]=std::norm(o)*chi; total+=weight[k];
                                pairEigenHu+=std::norm(o)*w[k];   // audit 666: <psi|H_2P|psi>
                            }
                            // Audit 683: the formation label, if one was drawn.
                            const bool formLabel=pairFormationEigen()&&gPairFormationEigen.active;
                            int kForm=-1; double formOverlap=0.0;
                            if(formLabel) {
                                for(int k=0;k<12;++k) {
                                    double o=0.0;
                                    for(int j=0;j<12;++j) o+=V[j*12+k]*gPairFormationEigen.v[j];
                                    if(std::abs(o)>formOverlap) { formOverlap=std::abs(o); kForm=k; }
                                }
                                for(int k=0;k<12;++k) weight[k]=k==kForm?1.0:0.0;
                                total=1.0;
                            }
                            // Audit 668: only the eigenstates of the classical j (adiabatic label).
                            // Audit 670: by default only where the eigenstates have pure j.
                            double jMix=1.0;
                            if(!formLabel&&!pairJProjectionForced()&&pairJProjectionDefault()&&total>0.0) {
                                const double unit[2]={0.0,1.0}, none[2]={0.0,0.0};
                                const std::array<double,144> P3=pairTwoPHamiltonian(unit,none,0.0,0.0,0.0,firstLight);
                                jMix=0.0;
                                for(int k=0;k<12;++k) {
                                    double p3=0.0;
                                    for(int i=0;i<12;++i) for(int j=0;j<12;++j)
                                        p3+=V[i*12+k]*P3[i*12+j]*V[j*12+k];
                                    jMix=std::max(jMix,std::min(p3,1.0-p3));
                                }
                                if(jMix<=0.01&&std::getenv("CREM_DEBUG_BORN"))
                                    std::fprintf(stderr,"PAIR j projection jmix %.3e\n",jMix);
                            }
                            if(!formLabel&&(pairJProjectionForced()||jMix<=0.01)&&total>0.0) {
                                const double kSom=sommerfeldLevelAngularMomentum(angularMomentumDirection,
                                    firstDipole,secondDipole,angularNow);
                                const double jClassical=kSom>1.5*hbar?1.5:0.5;
                                int blockM[12];
                                for(int k=0;k<12;++k) {
                                    double m=0.0;
                                    for(int j=0;j<12;++j)
                                        m+=V[j*12+k]*V[j*12+k]*((1-j/4)+(0.5-(j/2)%2)+(0.5-j%2));
                                    blockM[k]=static_cast<int>(std::lround(m));
                                }
                                double masked=0.0, kept[12];
                                for(int k=0;k<12;++k) {
                                    int rank=0;
                                    for(int kk=0;kk<12;++kk)
                                        if(blockM[kk]==blockM[k]&&(w[kk]<w[k]||(w[kk]==w[k]&&kk<k))) ++rank;
                                    const int nHalf=blockM[k]==0?2:std::abs(blockM[k])==1?1:0;
                                    kept[k]=((rank<nHalf?0.5:1.5)==jClassical)?weight[k]:0.0;
                                    masked+=kept[k];
                                }
                                if(std::getenv("CREM_DEBUG_BORN"))
                                    std::fprintf(stderr,"PAIR j projection jcl %.1f kept %.6f of %.6e\n",
                                        jClassical,masked/total,total);
                                if(masked>0.0) { for(int k=0;k<12;++k) weight[k]=kept[k]; total=masked; }
                            }
                            if(total>0.0) {
                                for(int k=0;k<12;++k) pairEigenHbar+=weight[k]/total*w[k];   // audit 666
                                std::uint64_t stream=splitMix64(seed^0x661e16e5ULL
                                    ^static_cast<std::uint64_t>(result.emittedPhotonCount));
                                const double u=drawUniformUnit(stream);
                                int k=11; double acc=0.0;
                                for(int i=0;i<12;++i) { acc+=weight[i]/total; if(u<acc) { k=i; break; } }
                                double chiNorm=0.0;
                                for(int a=0;a<4;++a) chiNorm+=V[(4*iL+a)*12+k]*V[(4*iL+a)*12+k];
                                PsFieldEigenState st;
                                st.e1=e1; st.e2=e2; st.b=b; st.a1=a1; st.a2=a2;
                                if(formLabel) {   // audit 683: Tr_L |k><k| over every m_L, as 547
                                    for(int a=0;a<4;++a) for(int c=0;c<4;++c) {
                                        double sum=0.0;
                                        for(int i=0;i<3;++i) sum+=V[(4*i+a)*12+k]*V[(4*i+c)*12+k];
                                        st.rho[a][c]=sum;
                                    }
                                } else
                                for(int a=0;a<4;++a) for(int c=0;c<4;++c)
                                    st.rho[a][c]=V[(4*iL+a)*12+k]*V[(4*iL+c)*12+k]/chiNorm;
                                // 1S: K = Delta E_HFS/4 from the classical contact, parallel vs antiparallel
                                const Vec3 afterAxis=zeemanAfterHat;
                                const double ecc1=std::min(0.999999,std::sqrt(std::max(0.0,1.0
                                    +2.0*eSpecific1*(L1/reducedMass)*(L1/reducedMass)
                                        /(attractionParameter*attractionParameter))));
                                const bool eligible=gSingletChannelEligible;
                                gSingletChannelEligible=false;
                                const double par=spinCouplingEnergy(semi1,ecc1,afterAxis,periapsisDirection,
                                    b*(sgn1*m1),b*(sgn2*m2),L1);
                                const double anti=spinCouplingEnergy(semi1,ecc1,afterAxis,periapsisDirection,
                                    b*(sgn1*m1),b*(-sgn2*m2),L1);
                                const double U1S=levelEnergyBeyondBohr(semi1,ecc1,afterAxis,periapsisDirection,
                                    b*(sgn1*m1),b*(sgn2*m2),L1);
                                gSingletChannelEligible=eligible;
                                const double K=0.5*(par-anti);
                                const PsFieldEigenState saved=gPsFieldEigen;
                                gPsFieldEigen=st;
                                const double psiAzimuth=2.0*pi*drawUniformUnit(stream);
                                eigenImage=psFieldEigenAtPhoton(4.0*K,drawUniformUnit(stream),psiAzimuth);
                                gPsFieldEigen=saved;
                                pairEigenK=k; pairEigenWeight=weight[k]/total;
                                // Audit 683 (print only): QM 1S distribution of the formation state
                                // and this path's expectation, the 1S states in energy order.
                                if(pairQm1sPrint()&&gPairFormationEigen.psiSet) {
                                    const std::array<double,16> H1{K+a1+a2,0,0,0, 0,-K+a1-a2,2*K,0,
                                        0,2*K,-K-a1+a2,0, 0,0,0,K-a1-a2};
                                    std::array<double,4> w1; std::array<double,16> V1;
                                    psJacobiEigen<4>(H1,w1,V1);
                                    int ord[4]={0,1,2,3};
                                    std::sort(ord,ord+4,[&](int x,int y){ return w1[x]<w1[y]; });
                                    const auto onState=[&](int kk,int blk,int i) {
                                        double s=0.0, nrm=0.0;
                                        for(int ii=0;ii<3;++ii) {
                                            if(blk>=0&&ii!=blk) continue;
                                            for(int a=0;a<4;++a)
                                                nrm+=V[(4*ii+a)*12+kk]*V[(4*ii+a)*12+kk];
                                            for(int a=0;a<4;++a) for(int c=0;c<4;++c)
                                                s+=V1[a*4+i]*V[(4*ii+a)*12+kk]*V[(4*ii+c)*12+kk]*V1[c*4+i];
                                        }
                                        return nrm>0.0?s/nrm:0.0;
                                    };
                                    double pq[4]={0,0,0,0}, ps[4]={0,0,0,0}, ptot=0.0;
                                    for(int kk=0;kk<12;++kk) {
                                        std::complex<double> o=0.0;
                                        for(int j=0;j<12;++j) o+=V[j*12+kk]*gPairFormationEigen.psi[j];
                                        const double pk=std::norm(o); ptot+=pk;
                                        for(int r=0;r<4;++r) pq[r]+=pk*onState(kk,-1,ord[r]);
                                        if(weight[kk]>0.0)
                                            for(int r=0;r<4;++r) ps[r]+=weight[kk]/total
                                                *onState(kk,formLabel?-1:iL,ord[r]);
                                    }
                                    int mlab[4];
                                    for(int r=0;r<4;++r) { const int i=ord[r];
                                        mlab[r]=V1[0*4+i]*V1[0*4+i]>0.5?1:V1[3*4+i]*V1[3*4+i]>0.5?-1:0; }
                                    // Audit 684 (print only): the default path's ingredients one by one --
                                    // V1 without the j rule, V2 also with Tr_L, V3 also without the m_L block
                                    // (Born's rule for the photon-time state); pB the Born m_L blocks.
                                    double v1[4]={0,0,0,0}, v2[4]={0,0,0,0}, v3[4]={0,0,0,0}, pB[3]={0,0,0},
                                        t12=0.0, t3=0.0;
                                    for(int kk=0;kk<12;++kk) {
                                        double chi=0.0;
                                        for(int a=0;a<4;++a) chi+=V[(4*iL+a)*12+kk]*V[(4*iL+a)*12+kk];
                                        for(int ii=0;ii<3;++ii) for(int a=0;a<4;++a)
                                            pB[ii]+=ovlPhoton[kk]*V[(4*ii+a)*12+kk]*V[(4*ii+a)*12+kk];
                                        const double wk=ovlPhoton[kk]*chi; t12+=wk; t3+=ovlPhoton[kk];
                                        for(int r=0;r<4;++r) {
                                            v1[r]+=wk*onState(kk,iL,ord[r]);
                                            v2[r]+=wk*onState(kk,-1,ord[r]);
                                            v3[r]+=ovlPhoton[kk]*onState(kk,-1,ord[r]);
                                        }
                                    }
                                    const double pBt=pB[0]+pB[1]+pB[2];
                                    std::fprintf(stderr,"PAIR QM1S684 v1 %.9f %.9f %.9f %.9f v2 %.9f %.9f %.9f %.9f"
                                        " v3 %.9f %.9f %.9f %.9f iL %d pB %.9f %.9f %.9f\n",
                                        v1[0]/t12,v1[1]/t12,v1[2]/t12,v1[3]/t12,v2[0]/t12,v2[1]/t12,v2[2]/t12,v2[3]/t12,
                                        v3[0]/t3,v3[1]/t3,v3[2]/t3,v3[3]/t3,iL,pB[0]/pBt,pB[1]/pBt,pB[2]/pBt);
                                    // Audit 689 (print only): V1 split by the 668 j label, p3 = Born P(j = 3/2)
                                    // in the m_L = Delta m block, q3 over every block, jcl the classical j.
                                    if(!formLabel&&!pairJProjectionForced()&&jMix<=0.01) {
                                        const double kSom=sommerfeldLevelAngularMomentum(angularMomentumDirection,
                                            firstDipole,secondDipole,angularNow);
                                        int blockM[12];
                                        for(int kk=0;kk<12;++kk) {
                                            double m=0.0;
                                            for(int j=0;j<12;++j)
                                                m+=V[j*12+kk]*V[j*12+kk]*((1-j/4)+(0.5-(j/2)%2)+(0.5-j%2));
                                            blockM[kk]=static_cast<int>(std::lround(m));
                                        }
                                        double vj[2][4]={{0,0,0,0},{0,0,0,0}}, tj[2]={0,0}, q3=0.0;
                                        for(int kk=0;kk<12;++kk) {
                                            int rank=0;
                                            for(int k2=0;k2<12;++k2)
                                                if(blockM[k2]==blockM[kk]&&(w[k2]<w[kk]||(w[k2]==w[kk]&&k2<kk))) ++rank;
                                            const int nHalf=blockM[kk]==0?2:std::abs(blockM[kk])==1?1:0;
                                            const int jj=rank<nHalf?0:1;
                                            double chi=0.0;
                                            for(int a=0;a<4;++a) chi+=V[(4*iL+a)*12+kk]*V[(4*iL+a)*12+kk];
                                            const double wk=ovlPhoton[kk]*chi; tj[jj]+=wk;
                                            if(jj==1) q3+=ovlPhoton[kk];
                                            for(int r=0;r<4;++r) vj[jj][r]+=wk*onState(kk,iL,ord[r]);
                                        }
                                        for(int jj=0;jj<2;++jj) for(int r=0;r<4;++r) vj[jj][r]=tj[jj]>0.0?vj[jj][r]/tj[jj]:0.0;
                                        std::fprintf(stderr,"PAIR QM1S689 jcl %.1f p3 %.9f q3 %.9f v12 %.9f %.9f %.9f %.9f"
                                            " v32 %.9f %.9f %.9f %.9f\n",kSom>1.5*hbar?1.5:0.5,tj[1]/(tj[0]+tj[1]),q3/t3,
                                            vj[0][0],vj[0][1],vj[0][2],vj[0][3],vj[1][0],vj[1][1],vj[1][2],vj[1][3]);
                                    }
                                    std::fprintf(stderr,"PAIR QM1S path %s qm %.9f %.9f %.9f %.9f sc %.9f %.9f %.9f %.9f"
                                        " m %d %d %d %d kform %d ovl %.12f\n",formLabel?"form":"photon",
                                        pq[0]/ptot,pq[1]/ptot,pq[2]/ptot,pq[3]/ptot,ps[0],ps[1],ps[2],ps[3],
                                        mlab[0],mlab[1],mlab[2],mlab[3],kForm,formOverlap);
                                }
                                pairEigenE2P=w[k];
                                pairEigenE1S=U1S-K+eigenImage.energy;
                                pairEigenGapShift=gapAt(nRung)-gapAt(nEff);
                                pairEigenJump=pairEigenE2P-pairEigenE1S-zeemanEnergy;
                                // Audit 676: the m = 0 image with <sigma_z> along B.
                                if(pairSigmaZImage()&&eigenImage.m==0) {
                                    Vec3 perp=eigenImage.n1-b*dot(eigenImage.n1,b);
                                    perp=perp.norm()>1.0e-12?perp*(1.0/perp.norm()):e1;
                                    const double s1=std::clamp(eigenImage.sigma1z,-1.0,1.0),
                                        s2=std::clamp(eigenImage.sigma2z,-1.0,1.0);
                                    const double side=eigenImage.singletWeight<0.5?1.0:-1.0;
                                    eigenImage.n1=perp*std::sqrt(1.0-s1*s1)+b*s1;
                                    eigenImage.n2=perp*(side*std::sqrt(1.0-s2*s2))+b*s2;
                                }
                                eigenFirst=eigenImage.n1*(sgn1*m1);
                                eigenSecond=eigenImage.n2*(sgn2*m2);
                                pairEigenPending=true;
                                if(std::getenv("CREM_DEBUG_BORN"))
                                    std::fprintf(stderr,"PAIR eigen draw k=%d P=%.6f dm %+d E %.9e %.9e A %.9e %.9e"
                                        " aL %.9e a1 %.9e a2 %.9e K %.9e w_k %.12e E1S %.12e q %.6f m %d P_S %.6f\n",
                                        k,pairEigenWeight,static_cast<int>(std::lround(zeemanDeltaM)),E[0],E[1],
                                        A[0],A[1],aL,a1,a2,K,w[k],pairEigenE1S,eigenImage.q,eigenImage.m,
                                        eigenImage.singletWeight);
                            }
                        }
                    }
                    // Audit 631: Born draw of J' for the spin-1 triplet at an E1 photon
                    // between levels with l, l' >= 1 (no field), own stream.  Written into
                    // eigenFirst / eigenSecond like the field image above, so the photon's
                    // spin-energy jump (378) already takes the drawn J'.
                    bool bornJPending=false; int bornJ=-1, bornJp=-1, bornBasin=-1, bornL=-1, bornLp=-1;
                    if(!eigenPending&&!photonJBasins()&&photonType==PhotonMultipole::E1
                       &&!(gExternalMagneticField.norm()>0.0)&&particleAntiparticlePair()
                       &&gSingletChannelEligible&&firstDipole.norm()>0.0&&secondDipole.norm()>0.0
                       &&!spinsAntiparallel(firstDipole,secondDipole)
                       &&elements.specificEnergy<0.0&&elements.specificAngularMomentum>0.0) {
                        const double angularNow=elements.specificAngularMomentum*reducedMass;
                        const double angularAfter=std::abs(angularNow-hbar*transferAt(angularNow));
                        const int lBefore=static_cast<int>(std::lround(angularNow/hbar-0.5));
                        const int lAfter=static_cast<int>(std::lround(angularAfter/hbar-0.5));
                        if(lBefore>=1&&lAfter>=1&&std::abs(lBefore-lAfter)==1) {
                            const double sgn1=firstCharge<0.0?-1.0:1.0;
                            const Vec3 Lh=angularMomentumDirection;
                            const Vec3 Sh=firstDipole*(sgn1/firstDipole.norm());
                            const int J=tripletJLabel(lBefore,Lh,Sh);
                            std::uint64_t jStream=splitMix64(seed^0x631a0e1dULL
                                ^static_cast<std::uint64_t>(result.emittedPhotonCount));
                            const int Jp=std::abs(lAfter-1)+formationDraw(
                                photonJWeights(lBefore,J,lAfter),drawUniformUnit(jStream));
                            const double LQ=lAfter+0.5;
                            const double target=std::acos(std::clamp(((Jp+0.5)*(Jp+0.5)
                                -LQ*LQ-2.25)/(2.0*LQ*1.5),-1.0,1.0));
                            eigenFirst=formationTurn(Sh,Lh,target,firstDipole);
                            eigenSecond=formationTurn(Sh,Lh,target,secondDipole);
                            bornJPending=true; bornJ=J; bornJp=Jp; bornL=lBefore; bornLp=lAfter;
                            bornBasin=tripletJLabel(lAfter,Lh,Sh);
                        }
                    }
                    // Audit 740: Born draw of F' at an E1 photon p -> s of a hydrogen-like
                    // pair (photonFDraw), own stream, written into eigenFirst / eigenSecond.
                    bool bornFPending=false; int bornFTwoJ=-1, bornF=-1, bornFp=-1;
                    if(!eigenPending&&!bornJPending&&!pairEigenPending&&photonFDraw()
                       &&photonType==PhotonMultipole::E1
                       &&!(gExternalMagneticField.norm()>0.0)&&!particleAntiparticlePair()
                       &&gSingletChannelEligible&&firstDipole.norm()>0.0&&secondDipole.norm()>0.0
                       &&elements.specificEnergy<0.0&&elements.specificAngularMomentum>0.0) {
                        const double angularNow=elements.specificAngularMomentum*reducedMass;
                        const double angularAfter=std::abs(angularNow-hbar*transferAt(angularNow));
                        const int lBefore=static_cast<int>(std::lround(angularNow/hbar-0.5));
                        if(lBefore==1&&angularAfter<hbar*(1.0-1.0e-9)) {
                            const bool firstLight=firstMass<secondMass;
                            const Vec3& lightMoment=firstLight?firstDipole:secondDipole;
                            const Vec3& heavyMoment=firstLight?secondDipole:firstDipole;
                            const double qLight=firstLight?firstCharge:secondCharge;
                            const double qHeavy=firstLight?secondCharge:firstCharge;
                            const Vec3 sHat=lightMoment*((qLight<0.0?-1.0:1.0)/lightMoment.norm());
                            const Vec3 iHat=heavyMoment*((qHeavy<0.0?-1.0:1.0)/heavyMoment.norm());
                            const Vec3 Lh=angularMomentumDirection;
                            const Vec3 Jvec=Lh*1.5+sHat;
                            const int k=std::clamp(static_cast<int>(std::lround(Jvec.norm())),1,2);
                            const double j=k-0.5;
                            const Vec3 Jhat=Jvec.norm()>0.0?Jvec*(1.0/Jvec.norm()):Lh;
                            const int F=std::clamp(static_cast<int>(std::lround(
                                (Jhat*static_cast<double>(k)+iHat).norm()-0.5)),
                                static_cast<int>(std::lround(std::abs(j-0.5))),
                                static_cast<int>(std::lround(j+0.5)));
                            // Audit 741: the level ledger (657/659) holds the energy of the
                            // basin the 2p state was prepared in; classical precession may
                            // carry the directions across the F threshold.  The draw takes
                            // the held label: E_hfs(F) = C <I.J>_F, nearest to E_now - C_ledger.
                            // CREM_PHOTON_F_INSTANT=1 restores 740 (F from the directions now).
                            static const bool heldF=std::getenv("CREM_PHOTON_F_INSTANT")==nullptr;
                            int Fheld=F;
                            if(heldF&&psTransportLevelEnergy()&&std::isfinite(transportLevelCorrection)) {
                                const auto IJ=[j](int f){ return 0.5*(f*(f+1.0)-j*(j+1.0)-0.75); };
                                const auto now=pStateHyperfineEnergy(
                                    attractionParameter/(2.0*std::abs(elements.specificEnergy)),
                                    Lh,firstDipole,secondDipole,angularNow);
                                if(now&&std::isfinite(*now)) {
                                    const double C=*now/IJ(F), held=*now-transportLevelCorrection;
                                    const int lo=static_cast<int>(std::lround(std::abs(j-0.5)));
                                    const int hi=static_cast<int>(std::lround(j+0.5));
                                    double best=std::abs(C*IJ(F)-held);
                                    for(int f=lo;f<=hi;++f)
                                        if(std::abs(C*IJ(f)-held)<best) { best=std::abs(C*IJ(f)-held); Fheld=f; }
                                    if(best>0.25*std::abs(C)) Fheld=F;   // not an F flip (e.g. j): as 740
                                    if(std::getenv("CREM_DEBUG_BORN"))
                                        std::fprintf(stderr,"BORN photon F held: 2j=%d F_now=%d F_held=%d ledger %.6e C %.6e\n",
                                            2*k-1,F,Fheld,transportLevelCorrection,C);
                                }
                            }
                            const std::array<double,2> w=photonFWeights(2*k-1,Fheld);
                            std::uint64_t fStream=splitMix64(seed^0x740f0e1dULL
                                ^static_cast<std::uint64_t>(result.emittedPhotonCount));
                            const int Fp=formationDraw({w[0],w[1]},drawUniformUnit(fStream));
                            const double half=Fp+0.5;
                            const double target=std::acos(std::clamp((half*half-2.0)/2.0,-1.0,1.0));
                            const Vec3 turned=formationTurn(sHat,iHat,target,lightMoment);
                            eigenFirst=firstLight?turned:firstDipole;
                            eigenSecond=firstLight?secondDipole:turned;
                            bornFPending=true; bornFTwoJ=2*k-1; bornF=Fheld; bornFp=Fp;
                        }
                    }
                    double photonSpinEnergyJump=0.0, photonSpinEnergyJumpClassical=0.0;
                    double photonZeemanCorrection=0.0;   // audit 659
                    static const bool photonSpinJump=
                        std::getenv("CREM_NO_PHOTON_SPIN_JUMP")==nullptr;
                    if(actionPhotonRule()&&photonSpinJump
                       &&qrContactSpinRule()&&photonSpinAlongOrbitalAxis()
                       &&isStochastic&&spinEnergyExchange
                       &&elements.specificEnergy<0.0
                       &&elements.specificAngularMomentum>0.0) {
                        // The after-state is evaluated with the orbit axis
                        // AFTER the photon: the Zeeman photon (import 20)
                        // tilts L' to zeemanAfterHat, and since import 21
                        // (audit 516) F reads j from L^.s -- with the old axis
                        // a 3d -> 2p photon in 1 T took 2P3/2 - 2P1/2 = 10.96 GHz
                        // the orbit did not release (audit 518).
                        const auto spinEnergyAt=[&](double specificEnergy,
                                                    double specificL,
                                                    const Vec3& axis,
                                                    const Vec3& moment1,
                                                    const Vec3& moment2) {
                            const double semi=attractionParameter
                                /(2.0*std::abs(specificEnergy));
                            const double ecc=std::sqrt(std::max(0.0,1.0
                                +2.0*specificEnergy*specificL*specificL
                                    /(attractionParameter
                                      *attractionParameter)));
                            return levelEnergyBeyondBohr(semi,
                                std::min(ecc,0.999999),
                                axis,periapsisDirection,
                                moment1,moment2,specificL*reducedMass);
                        };
                        const double angularNow=
                            elements.specificAngularMomentum*reducedMass;
                        const double angularAfterPhoton=std::abs(angularNow
                            -hbar*transferAt(angularNow));
                        const double energyAfterPhoton=
                            elements.specificEnergy-photonEnergy/reducedMass;
                        if(energyAfterPhoton<0.0&&angularAfterPhoton>0.0) {
                            const double beforeLedger=psEigenLevelEnergyHeld()   // audit 655
                                ?gPsFieldEigen.levelEnergy
                                :spinEnergyAt(
                                elements.specificEnergy,
                                elements.specificAngularMomentum,
                                angularMomentumDirection,
                                firstDipole,secondDipole)
                                -(psTransportLevelEnergy()?transportLevelCorrection:0.0);   // 657
                            // Audit 659: the pair's energy F = level + Zeeman is held and the
                            // photon does not turn the spins, so on the classical path the
                            // photon takes the level energy at its instant, U_form + dF - dZ.
                            if(pairTransportSwitch()&&!(eigenPending&&psEigenPhotonEnergy())
                               &&!pairEigenPending)
                                photonZeemanCorrection=transportZeemanChange;
                            const double before=beforeLedger-photonZeemanCorrection;
                            if(psTransportLevelEnergy()&&std::getenv("CREM_EMISSION_LEDGER")) {
                                if(pairTransportSwitch()) {
                                    const double nRung=std::round(std::sqrt(pairBindingEnergy(activePair)
                                        /(std::abs(elements.specificEnergy)*reducedMass)));
                                    std::fprintf(stderr,"CREM_TRANSPORT_LEVEL photon C %.12e sumdF %.12e"
                                        " CZ %.12e used %.12e Eorb %.15e rung %.15e W %.12e pending %.12e\n",
                                        transportLevelCorrection,transportLevelDrift,transportZeemanChange,
                                        photonZeemanCorrection,elements.specificEnergy*reducedMass,
                                        -pairBindingEnergy(activePair)/(nRung*nRung),
                                        result.waveLockWorkJoules,result.spinEnergyPendingJoules);
                                } else
                                std::fprintf(stderr,"CREM_TRANSPORT_LEVEL photon C %.12e sumdF %.12e\n",
                                    transportLevelCorrection,transportLevelDrift);
                            }
                            // Audit 676: the singlet contact after the photon only for a singlet 1S.
                            if(pairSigmaZImage()&&pairEigenPending)
                                gSingletChannelEligible=gSingletChannelEligible
                                    &&eigenImage.singletWeight>=0.5;
                            const double after=spinEnergyAt(energyAfterPhoton,
                                angularAfterPhoton/reducedMass,
                                zeemanPhoton?zeemanAfterHat
                                    :angularMomentumDirection,
                                eigenFirst,eigenSecond);
                            if(std::isfinite(before)&&std::isfinite(after))
                                photonSpinEnergyJump=before-after;
                            photonSpinEnergyJumpClassical=photonSpinEnergyJump;
                            // Audit 661: the pair's field eigenvalues, on the ladder gap.
                            if(pairEigenPending&&std::isfinite(pairEigenJump)) {
                                photonEnergy+=pairEigenGapShift;
                                photonSpinEnergyJump=pairEigenJump;
                                pairEigenApplied=true;
                                if(std::getenv("CREM_DEBUG_BORN"))
                                    std::fprintf(stderr,"PAIR eigen photon k=%d E2P %.12e E1S %.12e jump %.12e"
                                        " classical %.12e zeemanOrbit %.12e import %.12e gapShift %.12e\n",
                                        pairEigenK,pairEigenE2P,pairEigenE1S,pairEigenJump,
                                        photonSpinEnergyJumpClassical,zeemanEnergy,
                                        pairEigenJump-photonSpinEnergyJumpClassical+pairEigenGapShift,
                                        pairEigenGapShift);
                                // Audit 666: import = B + S2P - S1S exactly.
                                const double bornPart=pairEigenE2P-pairEigenHbar,
                                    s2p=pairEigenHbar-zeemanEnergy-before+pairEigenGapShift,
                                    s1s=pairEigenE1S-after;
                                result.pairEigenBornJoules+=bornPart;
                                result.pairEigenS2PJoules+=s2p;
                                result.pairEigenS1SJoules+=s1s;
                                // Same zero on both sides: the classical spin Zeeman energy
                                // -(mu_1 + mu_2).B, before (classical spins) and after (1S image).
                                const double zsBefore=-dot(firstDipole+secondDipole,gExternalMagneticField),
                                    zsAfter=-dot(eigenFirst+eigenSecond,gExternalMagneticField);
                                if(std::getenv("CREM_DEBUG_BORN"))
                                    std::fprintf(stderr,"PAIR eigen ledger Hbar %.12e Hu %.12e before %.12e after %.12e"
                                        " B %.12e S2P %.12e S1S %.12e Zsb %.12e Zsa %.12e\n",pairEigenHbar,pairEigenHu,before,after,
                                        bornPart,s2p,s1s,zsBefore,zsAfter);
                            }
                            // Audit 651: the eigenvalues of the 2P and 1S
                            // Hamiltonians instead of the classical spins.
                            if(eigenPending&&psEigenPhotonEnergy()) {
                                const Vec3 b=gPsFieldEigen.b;
                                const double sgn1=firstCharge<0.0?-1.0:1.0,
                                    sgn2=secondCharge<0.0?-1.0:1.0;
                                const double m1=firstDipole.norm(), m2=secondDipole.norm();
                                // The level energies sit on the rung: the orbit's own n
                                // and L (moved off the rung by the classical spin-orbit
                                // exchange in 2P) are replaced by the rung's, in the gap,
                                // the anchors and the 1S splitting.
                                const double binding=pairBindingEnergy(activePair);
                                const double orbitEnergy=std::abs(elements.specificEnergy)*reducedMass;
                                const double nEff=std::sqrt(binding/orbitEnergy);
                                const double nRung=std::round(nEff), h=static_cast<double>(harmonicNumber);
                                const auto gapAt=[&](double n){ return modeBeatEnergy(binding,n,n-h); };
                                const auto rungL=[&](double L){ return (std::round(L/hbar-0.5)+0.5)*hbar; };
                                double gapShift=0.0;
                                double energyBefore=elements.specificEnergy, lBefore=angularNow,
                                    energyAfter=energyAfterPhoton, lAfter=angularAfterPhoton;
                                if(nRung-h>=1.0&&std::abs(photonEnergy/gapAt(nEff)-1.0)<1.0e-9) {
                                    gapShift=gapAt(nRung)-gapAt(nEff);
                                    energyBefore=-binding/(nRung*nRung*reducedMass);
                                    energyAfter=-binding/((nRung-h)*(nRung-h)*reducedMass);
                                    lBefore=rungL(angularNow); lAfter=rungL(angularAfterPhoton);
                                }
                                const Vec3 afterAxis=zeemanPhoton?zeemanAfterHat:angularMomentumDirection;
                                const double zero2P=spinEnergyAt(energyBefore,lBefore/reducedMass,
                                    angularMomentumDirection,b*(sgn1*m1),b*(-sgn2*m2));
                                const double triplet1S=spinEnergyAt(energyAfter,lAfter/reducedMass,
                                    afterAxis,b*(sgn1*m1),b*(sgn2*m2));
                                // 1S splitting as at the draw of the image (spin coupling only)
                                const double semiAfter=attractionParameter/(2.0*std::abs(energyAfter));
                                const double eccAfter=std::min(0.999999,std::sqrt(std::max(0.0,1.0
                                    +2.0*energyAfter*(lAfter/reducedMass)*(lAfter/reducedMass)
                                        /(attractionParameter*attractionParameter))));
                                const double K=0.25*(spinCouplingEnergy(semiAfter,eccAfter,afterAxis,
                                        periapsisDirection,b*(sgn1*m1),b*(sgn2*m2),lAfter)
                                    -spinCouplingEnergy(semiAfter,eccAfter,afterAxis,
                                        periapsisDirection,b*(sgn1*m1),b*(-sgn2*m2),lAfter));
                                const double a1=gPsFieldEigen.a1, a2=gPsFieldEigen.a2;
                                const double wq=psOneSEigenvalue(K,a1,a2,eigenImage.m,
                                    eigenImage.singletWeight>=0.5);
                                const double eigenJump=(zero2P+gPsFieldEigen.energy)
                                    -(triplet1S-K+wq);
                                if(std::isfinite(eigenJump)) {
                                    photonEnergy+=gapShift;
                                    photonSpinEnergyJump=eigenJump;
                                    if(std::getenv("CREM_DEBUG_BORN"))
                                        std::fprintf(stderr,"BORN eigen photon k=%d w_k=%.9e"
                                            " w_q=%.9e jump %.9e classical %.9e import %.9e gapShift %.9e\n",
                                            gPsFieldEigen.k,gPsFieldEigen.energy,
                                            wq,eigenJump,
                                            photonSpinEnergyJumpClassical,
                                            eigenJump-photonSpinEnergyJumpClassical+gapShift,gapShift);
                                    // Audit 652 (diagnostic): both sides of the
                                    // import, classical energy with Zeeman.
                                    if(std::getenv("CREM_DEBUG_BORN")) {
                                        const Vec3& Bv=gExternalMagneticField;
                                        const double Ub=spinEnergyAt(energyBefore,lBefore/reducedMass,
                                            angularMomentumDirection,firstDipole,secondDipole);
                                        const double Ua=spinEnergyAt(energyAfter,lAfter/reducedMass,
                                            afterAxis,eigenFirst,eigenSecond);
                                        const double Zb=-dot(firstDipole+secondDipole,Bv);
                                        const double Za=-dot(eigenFirst+eigenSecond,Bv);
                                        const double E2P=zero2P+gPsFieldEigen.energy;
                                        const double E1S=triplet1S-K+wq;
                                        std::fprintf(stderr,"BORN Q photon Ub %.12e Ua %.12e Zb %.12e Za %.12e"
                                            " E2P %.12e E1S %.12e Qb %.12e Qa %.12e before %.12e after %.12e m %d dorb %.12e\n",
                                            Ub,Ua,Zb,Za,E2P,E1S,Ub+Zb-E2P,Ua+Za-E1S,
                                            before,after,eigenImage.m,
                                            (elements.specificEnergy-energyBefore)*reducedMass);
                                    }
                                    // STATE ENERGY (audit 654): the spin Zeeman
                                    // change since the last booking, and the
                                    // photon's part the pair does not pay (N).
                                    if(gPsFieldEigen.stateEnergySet) {
                                        const Vec3& Bv=gExternalMagneticField;
                                        const double Zb=-dot(firstDipole+secondDipole,Bv);
                                        const double Za=-dot(eigenFirst+eigenSecond,Bv);
                                        const double Rb=gPsFieldEigen.stateEnergy
                                            -(Zb-gPsFieldEigen.zeemanRef);
                                        const double Ra=Rb-(eigenJump-photonSpinEnergyJumpClassical)+(Zb-Za);
                                        gPsFieldEigen.stateEnergy=Ra;
                                        gPsFieldEigen.zeemanRef=Za;
                                        if(std::getenv("CREM_EMISSION_LEDGER")) {
                                            const double Ua=spinEnergyAt(energyAfter,lAfter/reducedMass,
                                                afterAxis,eigenFirst,eigenSecond);
                                            std::fprintf(stderr,"CREM_STATE_ENERGY photon Rb %.12e Ra %.12e Rdef %.12e"
                                                " N %.12e Zb %.12e Za %.12e Eorb %.15e U %.12e Uprev %.12e W %.12e pending %.12e\n",
                                                Rb,Ra,(triplet1S-K+wq)-(Ua+Za),
                                                eigenJump-photonSpinEnergyJumpClassical,Zb,Za,
                                                elements.specificEnergy*reducedMass,before,
                                                previousDipoleEnergy,result.waveLockWorkJoules,
                                                result.spinEnergyPendingJoules);
                                        }
                                    }
                                }
                            }
                        }
                        photonEnergy+=photonSpinEnergyJump;
                    }
                    // Audit 504: the orbital magnetic energy released.
                    if(zeemanPhoton) photonEnergy+=zeemanEnergy;
                    // Action rule: the ORBIT drops by the level gap Delta, so
                    // with recoil W'^2 = W^2 - 2 W E_gamma the photon gets
                    // E_gamma = Delta - Delta^2/(2W).
                    if(actionPhotonRule()) {
                        const double invariantNow=totalMass*c*c
                            +reducedMass*elements.specificEnergy;
                        if(invariantNow>0.0)
                            photonEnergy-=photonEnergy*photonEnergy
                                /(2.0*invariantNow);
                    }
                    // Audit 663: natural width from the engine's own rate.
                    double naturalWidthShift=0.0;
                    if(naturalWidthEnabled()&&hazardOrbits>0&&photonEnergy>0.0) {
                        const double rateHere=skipHazard
                            /(static_cast<double>(hazardOrbits)*measuredElapsed);
                        std::uint64_t stream=splitMix64(seed^0x663ULL
                            ^static_cast<std::uint64_t>(result.emittedPhotonCount));
                        do naturalWidthShift=0.5*hbar*rateHere
                            *std::tan(M_PI*(drawUniformUnit(stream)-0.5));
                        while(std::abs(naturalWidthShift)>=0.5*photonEnergy);
                        result.naturalWidthImportJoules+=naturalWidthShift;
                        if(std::getenv("CREM_DEBUG_BORN")||std::getenv("CREM_EMISSION_LEDGER"))
                            std::fprintf(stderr,"NATURAL width Gamma %.9e hbarGamma %.12e delta %.12e\n",
                                rateHere,hbar*rateHere,naturalWidthShift);
                    }
                    // LAST TRANSITION under --ground-state-floor.  Refusing
                    // an oversized photon outright (which is what the first
                    // version of this experiment did) strands the pair ABOVE
                    // the floor: measured, a trajectory parked at 1.2478
                    // a_Ps and stayed there, because the correspondence
                    // quantum hbar*omega_orb is 1.43 E_gs at that radius
                    // while only 0.20 E_gs of room remained, so no photon
                    // ever fit again.
                    //
                    // The physical rule is not "refuse" but "the last
                    // transition is a level jump": a pair one step above the
                    // ground state emits E(n)-E(1), not hbar*omega_orb.
                    // This file already carries that distinction for n>=2.
                    // Trimming the quantum to land exactly on the floor is
                    // that same rule applied to the final step.
                    if(gGroundStateEmissionFloor) {
                        // RECOIL-EXACT room to the floor.  The naive version
                        // of this was (E - E_gs)*mu, i.e. the INTERNAL energy
                        // gap, and it deadlocked the whole experiment.
                        //
                        // A photon of energy E_gamma does not lower the
                        // internal energy by E_gamma: the pair recoils, and
                        // W_b = sqrt(W_a^2 + E_gamma^2) + E_gamma exactly, so
                        // the internal drop exceeds the photon by the recoil
                        // kinetic energy, E_gamma^2 / 2 W_b.  Trimming to the
                        // internal gap therefore lands the pair just BELOW the
                        // floor -- by 7.2e-7 relative at the scales here,
                        // which is 700x the 1e-9 tolerance of the guard below,
                        // so that guard fired on EVERY such photon.  Its own
                        // comment said it "should not trigger"; measured, it
                        // triggered every time, and because it breaks after
                        // the hazard has already been consumed the pair sat at
                        // n = 1.367 firing and discarding photons for 460
                        // consecutive checkpoints without moving.  That is why
                        // --level 2 --ground-state-floor completed 0 of 16
                        // trajectories at a 60 s budget while reaching 41.8 ns.
                        //
                        // Inverting W_a^2 = W_b^2 - 2 W_b E_gamma for the
                        // E_gamma that lands W_a exactly on the floor gives
                        // E_gamma = (W_b^2 - W_a^2) / (2 W_b), which is what
                        // this computes.  It is smaller than the internal gap,
                        // by exactly the recoil.
                        const double restEnergyHere=totalMass*c*c;
                        const double invariantNow=restEnergyHere
                            +reducedMass*elements.specificEnergy;
                        const double invariantAtFloor=restEnergyHere
                            +reducedMass*groundStateSpecificEnergy();
                        const double roomToFloor=invariantNow>0.0
                            ?(invariantNow*invariantNow
                              -invariantAtFloor*invariantAtFloor)
                             /(2.0*invariantNow)
                            :0.0;
                        if(roomToFloor<=0.0) break;
                        photonEnergy=std::min(photonEnergy,roomToFloor);
                    }
                    // Photon emission angle relative to THIS PHOTON'S OWN
                    // rotation axis, drawn from the actual angular pattern of
                    // a rotating (not linearly oscillating) dipole:
                    // dP/dOmega proportional to (1+cos^2(theta)), theta from
                    // that axis -- maximal along it, half that in the plane
                    // perpendicular to it, not the sin^2(theta)
                    // (in-plane-maximal) pattern of a single linear dipole.
                    //
                    // The (1+cos^2) LAW is shared by both channels, because
                    // both are rotating dipoles; what is NOT shared is the
                    // axis.  E1 rotates with the orbiting charge, so its axis
                    // is the orbital normal.  M1 is the coherent moment
                    // mu1+mu2 precessing, whose rotation axis is
                    // cross(m,mdot) -- a completely different direction, and
                    // in general not even close to the orbital normal.  Using
                    // the orbital normal for both, as this used to, points
                    // the M1 share's whole angular distribution (and hence
                    // its recoil) along the wrong axis.  Same fallback rule
                    // as the mechanical path: an unresolvable precession axis
                    // reverts to the orbital normal.
                    // Inverted in closed form via Cardano's formula for the
                    // depressed cubic mu^3+3mu+(4-8u)=0 that solving
                    // CDF(mu)=u for this distribution reduces to (mu=cos
                    // theta); verified against the CDF numerically to
                    // 1e-15 absolute over the full [0,1) range of u.
                    // TWO UNIFORMS, DRAWN ONCE, USED BY WHICHEVER PATH
                    // WINS.  The prescribed path spends the first on
                    // Cardano's cubic and the second on the azimuth; the
                    // measured-pattern path hands both to the inversion
                    // sampler, which consumes exactly two by construction
                    // (audit 265).  Identical count and identical order
                    // either way, so the random stream does NOT shift when
                    // the switch is thrown -- which is what makes a
                    // seed-for-seed comparison of the two paths possible at
                    // all.  261d had to record that its comparison was
                    // unreadable for exactly the want of this.
                    const double firstEmissionUniform=
                        drawUniformUnit(stochasticSkipStream);
                    const double secondEmissionUniform=
                        drawUniformUnit(stochasticSkipStream);
                    // Kept only for the CREM_DEBUG trace below; the
                    // solve itself moved into
                    // rotatingDipoleCosineFromUniform.
                    const double cardanoQ=4.0-8.0*firstEmissionUniform;
                    // Kept drawn unconditionally: it is the fallback
                    // whenever no pattern has been accumulated yet, and
                    // drawing it here keeps this block's structure and its
                    // stream consumption unchanged when the computed path is
                    // off.  Shared with crem_trajectory.hpp's emission site
                    // and with the validation suite since 271 -- this used to
                    // be a second, untested copy of the same arithmetic.
                    // E2: the j = 2 angular law of its projection, from the
                    // same uniform (audit 396); E1/M1 keep 1 + cos^2.
                    const double prescribedCosTheta=quadrupolePhoton
                        ?sampleQuadrupoleCosTheta(quadrupoleDraw.m,
                                                  firstEmissionUniform)
                        :rotatingDipoleCosineFromUniform(
                            firstEmissionUniform);
                    // This photon's own rotation axis, per the channel drawn
                    // above.  magneticEmissionForLoss.precessionAxis is left
                    // zero when the coherent moment is not actually
                    // precessing, which is the documented fallback to the
                    // orbital normal.
                    Vec3 photonEmissionAxis=angularMomentumDirection;
                    if(magneticPhoton
                       &&magneticEmissionForLoss.precessionAxis.norm()>0.0) {
                        photonEmissionAxis=
                            magneticEmissionForLoss.precessionAxis
                            *(1.0/magneticEmissionForLoss
                                  .precessionAxis.norm());
                    }
                    // Orthonormal basis (e1,e2) perpendicular to THIS
                    // photon's emission axis.  Nothing physical ties a
                    // "reference" azimuth to it, so any basis will do.
                    // EMISSION DIRECTION FROM THE MEASURED PATTERN.
                    //
                    // The prescribed draw above is pdf (3/8)(1+mu^2) about
                    // the axis with a UNIFORM azimuth -- exact for the polar
                    // part of any planar orbit (audit 257d, 260b: c2/c0
                    // comes out 0.500 measured), and wrong in the azimuth,
                    // which carries an m=2 harmonic the uniform draw throws
                    // away.  258a measured that harmonic averaging away over
                    // a whole orbit in the lab frame, but 260c measured
                    // 4.9 percent of it surviving a whole ECCENTRIC orbit in
                    // the orbital frame, because emission concentrates at
                    // periapsis and the frame's first axis IS the periapsis.
                    //
                    // carriedPattern is in that frame, so the draw comes out
                    // in it and is rotated into the lab here.  Even l only,
                    // to l=2: odd l would import the front-back asymmetry,
                    // which 256d measured as capped by the history grid and
                    // swinging through order-unity angles under tolerance
                    // refinement.
                    //
                    // Off by default.  Changing the recoil distribution moves
                    // the collapse trajectory, hence every emission time
                    // after it, hence every register number that depends on
                    // this estimator (the standing warning of 123c).
                    // MAGNETIC PHOTONS ARE EXCLUDED, and not as a
                    // simplification.  The first version of this used
                    // photonEmissionAxis as the pattern's third axis, which
                    // is wrong twice over for an M1 photon.  By axis: that
                    // axis is then the precession axis, which the comment
                    // above records as "in general not even close to the
                    // orbital normal", while carriedPattern's moments were
                    // accumulated about the angular momentum.  And by kind:
                    // the flux those moments come from is the E1 channel
                    // with M1 already excluded (orbitalRadiatedEnergy's own
                    // comment in state.hpp), so it does not describe an M1
                    // photon's distribution at all.  M1 keeps the prescribed
                    // (1+cos^2) about its own axis until a separate M1
                    // pattern is measured.
                    Vec3 patternDirection{};
                    if(computedEmissionPatternEnabled()&&haveCarriedPattern
                       &&!magneticPhoton&&!quadrupolePhoton) {
                        int emissionUniformIndex=0;
                        patternDirection=drawLabDirectionFromOrbitalPattern(
                            carriedPattern,angularMomentumDirection,
                            periapsisDirection,[&]{
                                return emissionUniformIndex++==0
                                    ?firstEmissionUniform
                                    :secondEmissionUniform;
                            });
                    }
                    const bool usePatternDirection=
                        patternDirection.squaredNorm()>0.0;
                    if(computedEmissionPatternEnabled()) {
                        if(magneticPhoton) ++result.magneticPatternSkips;
                        else if(usePatternDirection)
                            ++result.patternDirectionDraws;
                        else ++result.prescribedDirectionDraws;
                    }
                    // Every downstream use reads this one, including the
                    // helicity weight (1+cos)^2/(2(1+cos^2)) below and its
                    // twin further down, so the weights follow the direction
                    // that was actually emitted rather than a discarded draw.
                    // Audit 504: the Zeeman photon's angular law is about B.
                    if(zeemanPhoton) photonEmissionAxis=zeemanAxis;
                    const double zeemanCosTheta=!zeemanPhoton?0.0
                        :(zeemanDeltaM==0.0
                            ?sinSquaredCosineFromUniform(firstEmissionUniform)
                            :rotatingDipoleCosineFromUniform(firstEmissionUniform));
                    const double cosThetaFromAxis=zeemanPhoton?zeemanCosTheta
                        :(usePatternDirection
                        ?std::clamp(dot(patternDirection,photonEmissionAxis),
                                    -1.0,1.0)
                        :prescribedCosTheta);
                    // Only the CREM_DEBUG trace reads this now; the
                    // direction is built by rotatingDipoleDirection.
                    const double photonAzimuth=
                        2.0*pi*secondEmissionUniform;
                    // Linear-momentum recoil, the fix this whole block
                    // exists for.  CREM's bound initial conditions are
                    // prepared at EXACTLY zero total momentum (see this
                    // function's own comment on centreOfMassVelocity), and
                    // every continuous model keeps that true by
                    // construction; only this discrete-photon model had
                    // been letting the photon carry momentum away
                    // unbalanced.  The photon's FULL 3D direction (not just
                    // its angle from the axis) is needed here, unlike for
                    // the tilt below, because the recoil is a real vector
                    // kick, not an averaged magnitude.
                    const Vec3 photonDirection=zeemanPhoton
                        ?rotatingDipoleDirection(photonEmissionAxis,
                            zeemanCosTheta,secondEmissionUniform)
                        :(usePatternDirection
                        ?patternDirection
                        :rotatingDipoleDirection(photonEmissionAxis,
                            prescribedCosTheta,secondEmissionUniform));
                    // PHOTON ENERGY CHOSEN AGAINST THE SPIN IT CARRIES.
                    //
                    // Only with the spin magnitude in force -- the default
                    // since audit 228 -- where |L| comes from the
                    // spin subtraction and the pair (E,L) is therefore no
                    // longer consistent by construction.  A bound Kepler orbit
                    // needs e^2 = 1 + 2 E L^2/A^2 >= 0, which for the L this
                    // photon will leave behind puts a CEILING on how much
                    // energy it may take:
                    //
                    //   E_spec_after >= -A^2/(2 L_spec_after^2)          (*)
                    //
                    // and with W_after^2 = W^2 - 2 W E_gamma that inverts in
                    // closed form to
                    //
                    //   E_gamma_max = [W^2 - (M c^2 + mu E_min)^2] / (2 W).
                    //
                    // Below that ceiling the emission lands on a real orbit;
                    // above it there is no orbit to land on.  A ceiling that
                    // comes out non-positive means this direction and helicity
                    // admit no photon at all -- the spin subtraction would
                    // RAISE |L| past what the remaining energy can hold -- and
                    // the draw is rejected the same way a kinematically
                    // forbidden energy already is.
                    //
                    // The helicity has to be known here rather than at its
                    // original site further down, since the ceiling depends on
                    // it.  Drawn early only under the switch, and reused there
                    // instead of redrawn, so the default path's stream order
                    // is untouched.
                    // DEFAULT since audit 228.  CREM_NO_SPIN_MAGNITUDE
                    // restores the classical k(e) magnitude.
                    const bool selectEnergyAgainstSpin=
                        std::getenv("CREM_NO_SPIN_MAGNITUDE")==nullptr;
                    double preselectedHelicity=0.0;
                    bool helicityPreselected=false;
                    if(selectEnergyAgainstSpin) {
                        // Audit 504: sigma+- about B, pi linear (h = +-1 at 1/2).
                        const double zeemanSign=zeemanPhoton?zeemanDeltaM:1.0;
                        const double plusProbability=(zeemanPhoton&&zeemanDeltaM==0.0)
                            ?0.5:std::clamp(
                            (1.0+zeemanSign*cosThetaFromAxis)*(1.0+zeemanSign*cosThetaFromAxis)
                            /(2.0*(1.0+cosThetaFromAxis*cosThetaFromAxis)),
                            0.0,1.0);
                        preselectedHelicity=
                            drawUniformUnit(stochasticSkipStream)
                                <plusProbability?1.0:-1.0;
                        helicityPreselected=true;
                        const Vec3 orbitalBeforeVector=angularMomentumDirection
                            *(elements.specificAngularMomentum*reducedMass);
                        // Same rule as the installed L below (audit 330):
                        // the ceiling must be computed for the L' the orbit
                        // will actually get.
                        const double angularAfter=
                            (orbitalBeforeVector
                             -(photonSpinAlongOrbitalAxis()
                                 ?angularMomentumDirection*(hbar
                                     *transferAt(elements
                                         .specificAngularMomentum
                                         *reducedMass))
                                 :photonDirection*(preselectedHelicity*hbar)))
                                .norm()/reducedMass;
                        const double invariantBefore=totalMass*c*c
                            +reducedMass*elements.specificEnergy;
                        double ceiling=-1.0;
                        if(angularAfter>=0.0&&invariantBefore>0.0) {
                            // As L' -> 0 the Kepler floor -A^2/(2 L'^2) runs
                            // to -infinity: a radial orbit can be bound
                            // arbitrarily deep, and the only limit left is
                            // kinematic -- the invariant mass after emission
                            // cannot go negative.  Hence the floor is clamped
                            // at zero and L' = 0 is allowed (audit 330).
                            // Before, L' = 0 failed the old L' > 0 test and a
                            // small L' gave a NEGATIVE floor whose square
                            // exceeded W^2: both refused the photon, and on
                            // the circle at n = 1 under the axial rule
                            // (L' = |L| - hbar ~ 0) every draw was refused
                            // until spin-orbit drift lifted L to 1.0018 hbar,
                            // 10 ns later instead of 187 ps.
                            const double invariantFloor=angularAfter>0.0
                                ?std::max(0.0,totalMass*c*c
                                    -reducedMass*attractionParameter
                                        *attractionParameter
                                        /(2.0*angularAfter*angularAfter))
                                :0.0;
                            ceiling=(invariantBefore*invariantBefore
                                     -invariantFloor*invariantFloor)
                                    /(2.0*invariantBefore);
                        }
                        // CREM_CLOSE_BELOW_HBAR (audit 346): no photon from
                        // |L| < hbar -- see emissionChannelClosed.
                        static const bool refuseBelowHbar=
                            std::getenv("CREM_CLOSE_BELOW_HBAR")!=nullptr;
                        if(refuseBelowHbar
                           &&elements.specificAngularMomentum*reducedMass<hbar)
                            ceiling=-1.0;
                        // ...and at n <= 1 there is no lower level at all:
                        // the closure rule ends the run at the next
                        // checkpoint, but a photon drawn before it (first
                        // checkpoint, or after a landing on n = 1 inside the
                        // same skip) would otherwise take the classical
                        // quantum, since quantumFor has no ladder below n = 1.
                        if(actionPhotonRule()
                           &&(ceiling<photonEnergy*(1.0-1.0e-9)
                              ||!(elements.specificEnergy<0.0)
                              ||actionStepQuanta(std::sqrt(
                                    groundStateSpecificEnergy()
                                    /elements.specificEnergy),1.0)<1.0))
                            ceiling=-1.0;
                        if(!(ceiling>0.0)) {
                            if(std::getenv("CREM_DEBUG"))
                                std::cerr<<"    REFUSED ceiling: photon="
                                    <<photonEnergy<<"J ceiling(raw)="
                                    <<(invariantBefore>0.0?1:0)
                                    <<" L/hbar="<<elements.specificAngularMomentum
                                        *reducedMass/hbar
                                    <<" Lafter/hbar="<<angularAfter*reducedMass/hbar
                                    <<" n="<<std::sqrt(groundStateSpecificEnergy()
                                        /elements.specificEnergy)<<std::endl;
                            ++result.refusedByCeiling;
                            stochasticSkipThreshold=
                                drawEmissionThreshold(stochasticSkipStream);
                            continue;
                        }
                        if(std::getenv("CREM_SPIN_TRIM"))
                            std::printf("CREM_TRIM %.9e %.9e %.9e\n",
                                        photonEnergy,ceiling,
                                        ceiling<photonEnergy
                                            ?ceiling/photonEnergy:1.0);
                        photonEnergy=std::min(photonEnergy,ceiling);
                    }
                    if(std::getenv("CREM_DEBUG_PRECISE")) {
                        std::cerr<<std::setprecision(17)
                                 <<"    PRECISE draws: harmonicNumber="
                                 <<harmonicNumber
                                 <<" cardanoQ="<<cardanoQ
                                 <<" cosThetaFromAxis="<<cosThetaFromAxis
                                 <<" photonAzimuth="<<photonAzimuth
                                 <<" photonEnergy="<<photonEnergy
                                 <<" photonDirection=("<<photonDirection.x
                                 <<","<<photonDirection.y
                                 <<","<<photonDirection.z<<")"
                                 <<std::setprecision(6)<<std::endl;
                    }
                    // LAB-FRAME PHOTON KINEMATICS, diagnostic only.
                    // Everything above (photonEnergy, photonDirection) and
                    // everything below (the recoil kick, the orbital-energy/
                    // angular-momentum updates) is computed correctly in S',
                    // the pair's instantaneous rest frame at this emission --
                    // self-consistent internal bookkeeping, unaffected by
                    // this block.  What follows answers a SEPARATE question,
                    // "what would a fixed, distant lab observer measure for
                    // this photon", via the standard special-relativistic
                    // Doppler/aberration boost from S' (moving with
                    // centreOfMassVelocity -- the PRE-kick recoil speed
                    // accumulated from any earlier photons this same
                    // trajectory already fired) to the lab.  Investigated at
                    // length before being written (README point L,
                    // "charakterystyki fotonu").  The exact four-momentum
                    // subtraction below independently uses this same S'
                    // photon and boost to update the pair; this block records
                    // the already-determined lab observables for plots.
                    {
                        const double sourceSpeed=centreOfMassVelocity.norm();
                        const double sourceBeta=sourceSpeed/c;
                        // Recorded PRE-kick, same convention as labPhoton
                        // below: this segment of the checkpoint's elapsed
                        // time -- up to and including this photon's own
                        // sAtPhoton position -- happened at the recoil speed
                        // the pair had BEFORE this photon's momentum kick.
                        photonTimingsThisCheckpoint.emplace_back(
                            sAtPhoton,sourceBeta);
                        // CREM_PHOTON_LADDER: this photon's energy against
                        // the orbit it left, so "does a photon fall on the
                        // n -> n-1 step" is a measurement.  n_E is the Bohr
                        // level the CURRENT energy corresponds to, whether or
                        // not it is an integer; the model has no rungs, so it
                        // generally is not.
                        if(std::getenv("CREM_PHOTON_LADDER")) {
                            const double bindingNow=
                                -elements.specificEnergy*reducedMass;
                            const double groundBinding=
                                -groundStateSpecificEnergy()*reducedMass;
                            std::fprintf(stderr,
                                "PHOTON_LADDER E=%.9e J  E_eV=%.9f"
                                "  a=%.9e  a/a_pair=%.6f  n_E=%.6f"
                                "  hbar_w_orb_eV=%.9f  Jphi_over_h=%.9f\n",
                                photonEnergy,photonEnergy/1.602176634e-19,
                                pairBohrRadius(activePair)
                                    *groundBinding/std::max(bindingNow,1e-300),
                                groundBinding/std::max(bindingNow,1e-300),
                                std::sqrt(std::max(0.0,
                                    groundBinding/std::max(bindingNow,1e-300))),
                                photonEnergyReference/1.602176634e-19,
                                elements.specificAngularMomentum
                                    *reducedMass/hbar);
                        }
                        LabFramePhoton labPhoton;
                        labPhoton.sourceBeta=sourceBeta;
                        labPhoton.energyJoules=photonEnergy+naturalWidthShift+starkLevelShift;
                        if(sourceBeta>1.0e-9) {
                            const double gammaFactor=1.0/std::sqrt(
                                std::max(1.0e-300,
                                    1.0-sourceBeta*sourceBeta));
                            const Vec3 betaHat=
                                centreOfMassVelocity*(1.0/sourceSpeed);
                            const double cosThetaSource=
                                dot(photonDirection,betaHat);
                            labPhoton.energyJoules=gammaFactor
                                *(photonEnergy+naturalWidthShift+starkLevelShift)
                                *(1.0+sourceBeta*cosThetaSource);
                            const double photonMomentumSource=photonEnergy/c;
                            const double pParallelLab=gammaFactor
                                *photonMomentumSource
                                *(cosThetaSource+sourceBeta);
                            const Vec3 pPerpLab=
                                (photonDirection-betaHat*cosThetaSource)
                                    *photonMomentumSource;
                            const Vec3 pLab=betaHat*pParallelLab+pPerpLab;
                            const double pLabNorm=pLab.norm();
                            if(pLabNorm>1.0e-300) {
                                const double cosThetaLabFromRecoil=
                                    dot(pLab,betaHat)/pLabNorm;
                                labPhoton.angleFromRecoilAxisRadians=
                                    std::acos(std::clamp(
                                        cosThetaLabFromRecoil,-1.0,1.0));
                            }
                        }
                        result.labFramePhotons.push_back(labPhoton);
                        if(std::getenv("CREM_DEBUG"))
                            std::cerr<<"    LAB FRAME: beta="<<sourceBeta
                                     <<" E_source="<<photonEnergy
                                     <<"J E_lab="<<labPhoton.energyJoules
                                     <<"J (E_lab/E_source-1)="
                                     <<(labPhoton.energyJoules
                                         /photonEnergy-1.0)
                                     <<" angleFromRecoilAxis="
                                     <<labPhoton.angleFromRecoilAxisRadians
                                     <<std::endl;
                    }
                    // Exact composite four-momentum recoil.  The osculating
                    // path does not retain the two instantaneous particle
                    // momenta, but it does retain exactly what is needed for
                    // the pair as a bound composite: its invariant energy
                    // W=M c^2+E_orbit and its lab velocity.  In the incoming
                    // rest frame P'=(W/c,0) and k'=(E_gamma/c,E_gamma*n/c),
                    // hence W_f^2=W^2-2 W E_gamma.  Boost P' and k' to the
                    // lab, subtract them, and read the new COM velocity from
                    // c^2 p_f/E_f.  This remains exact at every accumulated
                    // recoil speed and replaces the former Newtonian
                    // -p_gamma/M velocity increment plus kinetic correction.
                    // CREM_EMISSION_REACH: what one emission actually moves.
                    const Vec3 emissionAxisBefore=angularMomentumDirection;
                    const Vec3 emissionPeriapsisBefore=periapsisDirection;
                    const Vec3 emissionDipoleFirstBefore=firstDipole;
                    const Vec3 emissionDipoleSecondBefore=secondDipole;
                    if(bornFPending) {   // audit 740
                        firstDipole=eigenFirst;
                        secondDipole=eigenSecond;
                        if(std::getenv("CREM_DEBUG_BORN"))
                            std::fprintf(stderr,"BORN photon F: 2j=%d F=%d -> F'=%d\n",
                                bornFTwoJ,bornF,bornFp);
                    }
                    if(bornJPending) {
                        firstDipole=eigenFirst;
                        secondDipole=eigenSecond;
                        if(std::getenv("CREM_DEBUG_BORN")) {
                            const double sgn1=firstCharge<0.0?-1.0:1.0;
                            std::fprintf(stderr,"BORN photon l=%d J=%d -> l'=%d J'=%d"
                                " (basin %d, after turn %d)\n",bornL,bornJ,bornLp,bornJp,bornBasin,
                                tripletJLabel(bornLp,angularMomentumDirection,
                                    firstDipole*(sgn1/firstDipole.norm())));
                        }
                    }
                    if(eigenPending) {
                        firstDipole=eigenFirst;
                        secondDipole=eigenSecond;
                        gSingletSpinTransport=eigenSinglet
                            &&std::getenv("CREM_NO_SINGLET_TRANSPORT")==nullptr;
                        if(std::getenv("CREM_DEBUG_BORN"))
                            std::fprintf(stderr,"BORN field eigen (1S) q=%.4f m=%d"
                                " P_S=%.6f -> %s\n",eigenImage.q,eigenImage.m,
                                eigenImage.singletWeight,
                                eigenSinglet?"singlet"
                                    :eigenImage.singlet?"S' image":"triplet image");
                    }
                    if(pairEigenApplied) {   // audit 661
                        firstDipole=eigenFirst;
                        secondDipole=eigenSecond;
                        // Audit 662: a prepared singlet stays one only if the 1S state drawn is singlet-like.
                        const bool preparedSinglet=gSingletSpinTransport;
                        if(preparedSinglet) gSingletSpinTransport=eigenImage.singletWeight>=0.5;
                        if(std::getenv("CREM_DEBUG_BORN"))
                            std::fprintf(stderr,"PAIR prepared singlet %d -> %d\n",
                                preparedSinglet?1:0,gSingletSpinTransport?1:0);
                        if(std::getenv("CREM_DEBUG_BORN"))
                            std::fprintf(stderr,"PAIR field eigen (1S) q=%.4f m=%d P_S=%.6f\n",
                                eigenImage.q,eigenImage.m,eigenImage.singletWeight);
                    }
                    if(eigenEnds) gPsFieldEigen.active=false;
                    gPairFormationEigen.active=false;   // audit 683: one photon
                    gPairFormationEigen.traceSet=false;   // audit 695: trace ends at the photon
                    const Vec3 emissionComBefore=centreOfMassVelocity;
                    const double emissionEnergyBefore=elements.specificEnergy;
                    const double emissionLBefore=
                        elements.specificAngularMomentum;
                    const double restEnergy=totalMass*c*c;
                    const double invariantEnergyBefore=
                        restEnergy+reducedMass*elements.specificEnergy;
                    const long double invariantSquaredAfter=
                        static_cast<long double>(invariantEnergyBefore)
                            *invariantEnergyBefore
                        -2.0L*invariantEnergyBefore*photonEnergy;
                    if(!(invariantSquaredAfter>0.0L)) {
                        if(std::getenv("CREM_DEBUG"))
                            std::cerr<<"    REFUSED kinematics"<<std::endl;
                        ++result.refusedByKinematics;
                        stochasticSkipThreshold=
                            drawEmissionThreshold(stochasticSkipStream);
                        continue;
                    }
                    const double invariantEnergyAfter=static_cast<double>(
                        std::sqrt(invariantSquaredAfter));
                    const two_body::ParticleFourMomentum pairRestBefore{
                        invariantEnergyBefore,{0,0,0}};
                    const two_body::ParticleFourMomentum photonRest{
                        photonEnergy,photonDirection*(photonEnergy/c)};
                    const auto pairLabBefore=two_body::boostFourMomentum(
                        pairRestBefore,centreOfMassVelocity);
                    const auto photonLabFour=two_body::boostFourMomentum(
                        photonRest,centreOfMassVelocity);
                    const two_body::ParticleFourMomentum pairLabAfter{
                        pairLabBefore.energy-photonLabFour.energy,
                        pairLabBefore.momentum-photonLabFour.momentum};
                    if(gPhotonBalanceAudit.enabled) {
                        gPhotonBalanceAudit.emissions.fetch_add(
                            1,std::memory_order_relaxed);
                        // The emitted quantum must be null in the LAB, which
                        // tests the boost as well as the draw.
                        const double photonNull=std::abs(
                            photonLabFour.energy*photonLabFour.energy
                            -photonLabFour.momentum.squaredNorm()*c*c);
                        const double photonScale=std::max(
                            photonLabFour.energy*photonLabFour.energy,
                            std::numeric_limits<double>::min());
                        recordPhotonWorst(gPhotonBalanceAudit.worstNullResidual,
                                          photonNull/photonScale);
                        // FIXED tolerance here, deliberately, where the
                        // two-body path in crem_trajectory.hpp needs one that
                        // follows the cancellation.  The difference is real
                        // and was measured before being relied on: this path
                        // BUILDS the photon four-vector and boosts it, never
                        // differencing two large four-momenta, so no digits
                        // are lost and the residual does not depend on how
                        // small the photon is.  Over 200000 draws spanning
                        // eleven decades of E_pair/E_photon the median
                        // residual is flat at 1.85e-16 and the worst is
                        // 4.1e-15.  The two-body path differences MeV-scale
                        // energies to recover an eV-scale photon and cannot
                        // do better than 1e-16 * E_pair/E_photon, which is why
                        // its tolerance is written against that floor.
                        //
                        // 1e-12 leaves about 250x over the measured worst,
                        // rather than the 1e-9 this started at, which sat
                        // seven orders above the noise and would have missed
                        // a real error of any ordinary size.
                        if(photonNull/photonScale>1.0e-12)
                            gPhotonBalanceAudit.offShellPhoton.fetch_add(
                                1,std::memory_order_relaxed);
                        if(!(photonLabFour.energy>0.0))
                            gPhotonBalanceAudit.negativeEnergy.fetch_add(
                                1,std::memory_order_relaxed);
                        // The two routes to the residual pair must agree: the
                        // SCALAR one, W_f^2 = W^2 - 2 W E_gamma, which sets the
                        // orbital energy, against the VECTOR one, P_f = P - k,
                        // which sets the velocity.  A disagreement here would
                        // leave the pair's energy and its momentum describing
                        // different states.
                        const double vectorInvariantSquared=
                            pairLabAfter.energy*pairLabAfter.energy
                            -pairLabAfter.momentum.squaredNorm()*c*c;
                        const double scalarInvariantSquared=
                            static_cast<double>(invariantSquaredAfter);
                        const double denominator=std::max(
                            std::abs(scalarInvariantSquared),
                            std::numeric_limits<double>::min());
                        recordPhotonWorst(
                            gPhotonBalanceAudit.worstScalarVectorMismatch,
                            std::abs(vectorInvariantSquared
                                     -scalarInvariantSquared)/denominator);
                        // NOT tested against (m1+m2)c^2 here.  This pair is
                        // BOUND, so W < (m1+m2)c^2 by exactly its binding
                        // energy -- at the terminal radius that is a few
                        // hundred eV against a 1.022 MeV rest mass, and a
                        // floor at the rest-mass sum would flag every
                        // emission.  What the composite must satisfy is only
                        // that its invariant stays real and positive; the
                        // free-particle threshold belongs to the two-body
                        // path in crem_trajectory.hpp, where the residual is
                        // two separate particles, and is checked there.
                        if(!(vectorInvariantSquared>0.0)) {
                            gPhotonBalanceAudit.belowThreshold.fetch_add(
                                1,std::memory_order_relaxed);
                            recordPhotonWorst(
                                gPhotonBalanceAudit.worstThresholdDeficit,
                                -vectorInvariantSquared
                                /std::max(totalMass*c*c*totalMass*c*c,
                                          std::numeric_limits<double>::min()));
                        }
                        // Recorded for scale rather than as a failure: how
                        // deeply bound the residual pair is, in units of its
                        // own rest energy.
                        recordPhotonWorst(gPhotonBalanceAudit.worstBinding,
                            (totalMass*c*c
                             -std::sqrt(std::max(0.0,vectorInvariantSquared)))
                            /(totalMass*c*c));
                    }
                    const Vec3 recoiledVelocity=
                        two_body::velocityFromFourMomentum(pairLabAfter);
                    if(!isFinite(recoiledVelocity)) {
                        if(std::getenv("CREM_DEBUG"))
                            std::cerr<<"    REFUSED recoil"<<std::endl;
                        ++result.refusedByRecoil;
                        stochasticSkipThreshold=
                            drawEmissionThreshold(stochasticSkipStream);
                        continue;
                    }
                    centreOfMassVelocity=recoiledVelocity;
                    const double recoiledSpecificEnergy=
                        (invariantEnergyAfter-restEnergy)/reducedMass;
                    // The photon is trimmed above to land on the floor
                    // EXACTLY, recoil included, so this is a guard against a
                    // numerical overshoot rather than the mechanism.  It used
                    // to be the mechanism by accident: with the naive
                    // internal-gap trim it fired on every floor-reaching
                    // photon and deadlocked the run (see roomToFloor).  The
                    // tolerance is widened from 1e-9 to 1e-6 so that ordinary
                    // round-off in the trim cannot resurrect that, while an
                    // overshoot large enough to matter physically still trips
                    // it -- the recoil term it used to catch is itself only
                    // 7.2e-7 relative.
                    if(gGroundStateEmissionFloor
                       &&recoiledSpecificEnergy
                            <groundStateSpecificEnergy()*(1.0+1.0e-6))
                        break;
                    // ANGULAR MOMENTUM DIRECTION: NOT tilted here, and this
                    // is a finding, not an omission.  An earlier version of
                    // this block tilted angularMomentumDirection by
                    // treating the recoil as an r x delta-v kick to the
                    // RELATIVE motion (delta-v ~ photonEnergy/(c*reducedMass),
                    // r ~ semi-major axis).  That is inconsistent with the
                    // linear-momentum fix directly above: this system's
                    // bound initial conditions are prepared at r1 = r_rel*
                    // m2/M, r2 = -r_rel*m1/M (CM at the origin), so
                    // Sum m_i r_i = 0 identically, and the uniform
                    // centre-of-mass kick applied above -- m_i*deltaV_cm for
                    // both particles, the SAME vector -- therefore satisfies
                    // Sum r_i x (m_i*deltaV_cm) = deltaV_cm x Sum(m_i r_i)
                    // = 0 EXACTLY, for any mass ratio (checked numerically:
                    // e+e-, and 1836:1 and 3:1 mass ratios, residual
                    // 1e-17).  A uniform push through the system's own
                    // centre of mass cannot torque it.  The removed tilt
                    // was therefore spending the SAME photon momentum
                    // twice: once as the centre-of-mass recoil that
                    // conserves linear momentum (above), and again,
                    // uncoordinated with it, as an independent kick to the
                    // relative motion that conservation does not call for.
                    //
                    // The genuine remaining source of orbital-plane torque
                    // is the photon's own angular momentum, and for a real
                    // photon that is dominated by SPIN (+-hbar along its own
                    // propagation direction, an exact, universal fact for
                    // any spin-1 massless boson -- not an orbit-averaged
                    // estimate the way the orbital piece r x p would be).
                    // It is not modelled here because it is not a small
                    // correction: CREM's own starting point is the Bohr/SED
                    // value L = hbar (see physical_constants.hpp), so
                    // |L_photon|/|L_orbital| = hbar/hbar = 1 exactly at the
                    // very first photon, by construction of the initial
                    // condition, not as a result depending on any computed
                    // quantity.  Removing one photon's worth of hbar from an
                    // angular momentum that starts at one hbar is an O(1)
                    // disruption, every time, not a perturbation the
                    // orbit-averaged k ratio below (or any classical
                    // adiabatic treatment) is built to absorb -- this model
                    // sits exactly at the quantum limit where a real bound
                    // system's angular momentum is a discrete hbar-spaced
                    // ladder, not a continuous classical vector, so no
                    // classical bookkeeping trick closes this gap.  Left
                    // unmodelled and documented rather than forced in: the
                    // orbital-plane direction is carried forward unchanged
                    // by photon recoil (self-consistent with the linear-
                    // momentum fix above), and the model's magnitude-only
                    // representation is the honest limit of what this
                    // architecture can support.
                    // Eccentricity/k evaluated BEFORE this photon's own
                    // kick, mirroring the bulk formula's own convention
                    // (its eccentricitySquared above is likewise the
                    // pre-jump value).
                    const double eccentricitySquaredHere=std::max(0.0,1.0
                        +2.0*elements.specificEnergy
                            *elements.specificAngularMomentum
                            *elements.specificAngularMomentum
                            /(attractionParameter*attractionParameter));
                    const double energyBeforeKick=
                        std::abs(elements.specificEnergy);
                    elements.specificEnergy=
                        clampAboveGroundState(recoiledSpecificEnergy
                            +(photonSpinEnergyJump+zeemanEnergy)/reducedMass);
                    // Audit 378: the jump went to the photon, not the orbit.
                    previousDipoleEnergy-=photonSpinEnergyJumpClassical;   // 651: the spins' own jump
                    previousDipoleEnergy-=photonZeemanCorrection;   // 659: the ledger restarts at "after"
                    gPsFieldEigen.levelEnergySet=false;   // 655: the label's level ends with the photon
                    transportLevelCorrection=0.0; transportLevelDrift=0.0;   // 657
                    transportZeemanChange=0.0;   // 659
                    const double energyAfterKick=
                        std::abs(elements.specificEnergy);
                    // From here on, any further photon drawn within this
                    // same while loop pass must refresh its own energy/
                    // eccentricity reference above rather than reuse this
                    // checkpoint's stale, pre-cascade one (README point E4).
                    cascadeStateAlreadyMoved=true;
                    // CLASSICAL magnitude prediction from k(e), exactly
                    // integrated over this finite jump (see this file's own
                    // history/README for the derivation and its own
                    // verification).  History: for a long time this was
                    // kept ONLY as a diagnostic comparison, never applied to
                    // the state, on the reasoning that k comes from the
                    // classical reaction TORQUE, and "torque integrated on
                    // the orbit" and "what the continuous field carries
                    // away" are the SAME quantity by angular-momentum
                    // conservation -- so using this number ON TOP OF an
                    // independent, ALSO-magnitude-setting photon spin
                    // vector would double-count it.  That reasoning still
                    // holds for exactly the failure mode it describes
                    // (adding this to a full vector kick that separately
                    // sets magnitude, tried and rejected below, see (2) and
                    // (3)) -- but it does NOT forbid using this value to
                    // REPLACE the magnitude outright, the same
                    // "replace, don't add" relationship photonEnergy
                    // already has to the classical power rate.  Now used
                    // that way: see (4) below, in the photon-spin block,
                    // for the derivation and the numerical verification
                    // that motivated the switch (README point L).
                    double classicalEccentricitySquared=eccentricitySquaredHere;
                    if(eccentricitySquaredHere>1.0e-12
                       &&energyBeforeKick>0.0) {
                        const double energyRatio=
                            energyAfterKick/energyBeforeKick;
                        const double e0Fourth=eccentricitySquaredHere
                            *eccentricitySquaredHere;
                        const double rhsScale=
                            energyRatio*energyRatio*energyRatio
                            *(1.0-eccentricitySquaredHere)
                            *(1.0-eccentricitySquaredHere)
                            *(1.0-eccentricitySquaredHere);
                        double lo=0.0, hi=1.0-1.0e-15;
                        for(int iter=0; iter<80; ++iter) {
                            const double mid=0.5*(lo+hi);
                            const double lhs=
                                (1.0-mid)*(1.0-mid)*(1.0-mid)*e0Fourth;
                            const double rhs=rhsScale*mid*mid;
                            if(lhs>rhs) lo=mid; else hi=mid;
                        }
                        classicalEccentricitySquared=0.5*(lo+hi);
                    }
                    const double classicalAngularMomentumMagnitude=
                        std::sqrt(std::max(0.0,
                            attractionParameter*attractionParameter
                            *(1.0-classicalEccentricitySquared)
                            /(2.0*energyAfterKick)));
                    // PHOTON SPIN, applied for real: a photon is a massless
                    // spin-1 boson, so it carries EXACTLY +-hbar of angular
                    // momentum along its own propagation direction
                    // (photonDirection, already sampled above) -- not an
                    // orbit-averaged estimate, an exact per-photon fact,
                    // same status as photonEnergy=hbar*omega.  The
                    // conditional helicity distribution given the emission
                    // angle theta (cosThetaFromAxis, already sampled) is
                    // the standard result for a Delta-m=+-1 (circular)
                    // dipole transition: P(+|theta)=(1+cos theta)^2 /
                    // [2(1+cos^2 theta)], P(-|theta)=(1-cos theta)^2 /
                    // [2(1+cos^2 theta)] -- these sum to exactly the
                    // (1+cos^2 theta) pattern the emission angle itself was
                    // already drawn from, so this is not a new assumption
                    // layered on top, it is the polarization-resolved
                    // refinement of the SAME distribution (checked: at
                    // theta=0 and theta=pi the two poles give a helicity
                    // that, combined with photonDirection, ALWAYS points
                    // the actual angular-momentum vector h*hbar*n along the
                    // orbital axis, matching Delta-m=+1 exactly; at
                    // theta=pi/2 it is an even 50/50 mix in the orbital
                    // plane).  What this does NOT capture: the photon's
                    // ORBITAL angular momentum relative to the pair (r x p,
                    // r being the true anomaly this elements-only
                    // representation does not carry) -- checked by taking
                    // the expectation of the axial component over the full
                    // (1+cos^2 theta) distribution, <h cos theta> = 1/2,
                    // not 1, so spin alone recovers exactly half of the
                    // Delta-m=1 selection rule on average, the other half
                    // being the same true-anomaly-dependent piece the
                    // removed tilt could not evaluate either.  Left as an
                    // acknowledged, unavoidable shortfall of this
                    // architecture rather than patched with an arbitrary
                    // factor of 2, which would misrepresent an unverified
                    // guess as a measured correction.
                    //
                    // THREE attempts made at closing this gap, all tried
                    // and REJECTED before touching the state below (see
                    // README point L, "orbitalny moment pędu fotonu" for
                    // the full, numbered writeup):
                    //
                    // (1) Literal r x p from a sampled true anomaly
                    // (uniform in mean anomaly, Kepler-solved r(E)=a(1-e
                    // cosE)): parametrically too small.  For dipole
                    // radiation from a point-like source, |r x p_photon| ~
                    // a*(hbar*omega_photon/c) = hbar*n*(v_orbit/c), the
                    // standard multipole suppression of an orbital
                    // contribution relative to the intrinsic-hbar scale.
                    // v_orbit/c ~ 1e-3 for positronium, three orders of
                    // magnitude too small to close a factor-of-2 gap,
                    // whatever r is sampled to.
                    //
                    // (2) Uniformly doubling the spin vector
                    // (photonDirection*2*helicity*hbar), calibrated to
                    // exactly reproduce the classical
                    // k(e)=-(1-e^2)/(2+e^2) secular rate in ENSEMBLE
                    // AVERAGE (closed form: required average axial removal
                    // per photon is 2*|k(e)|*sqrt(1-e^2)/S(e), which the
                    // doubled term matches to within 7% for e in [0,0.97]
                    // -- not numerology, the textbook 50/50 spin/orbital
                    // split for a uniformly rotating classical dipole).
                    // IMPLEMENTED, MEASURED, REVERTED: on 10 independent
                    // seeds the resulting |L| after the first photon came
                    // out 2.3x-4.5x the classical target, not closer to it
                    // -- WORSE than the unpatched spin-only version.  Root
                    // cause, found and proven exactly (law of cosines):
                    // |L_after| = |L_before|*sqrt(1+x^2-2xy), x = R/|
                    // L_before|, y = cos(theta)*helicity in [-1,1].  R =
                    // 2*hbar/reducedMass is, by the SAME Bohr/SED
                    // convention this model's own initial condition uses
                    // (L_initial = hbar/reducedMass), almost exactly TWICE
                    // the model's own characteristic angular-momentum
                    // scale -- so x sits at 1.8-2.2 on every trajectory
                    // tested, not by chance but by construction.  At
                    // x>=2 the minimum of sqrt(1+x^2-2xy) over ALL possible
                    // y is |x-1|>=1: a magnitude DECREASE is geometrically
                    // impossible for every single photon draw, not merely
                    // unlikely.  Any uniform rescaling of a single ~hbar-
                    // scale vector kick hits this same wall, because
                    // positronium's own L lives at the hbar scale by
                    // construction, for the entire trajectory, not just
                    // near the first photon.
                    //
                    // (3) Solve exactly (not calibrate in average) for the
                    // magnitude R along the ALREADY-SAMPLED photonDirection
                    // that hits classicalAngularMomentumMagnitude exactly
                    // for THIS one photon: |L_before + R*n_hat|^2 = target^2
                    // is a quadratic in R with a real solution only if
                    // target >= |L_before|*sin(theta) (the geometric floor
                    // reachable by moving along a FIXED direction).  Tested
                    // on the same 10 seeds using each one's own sampled
                    // theta: 10/10 UNREACHABLE (target strictly below the
                    // floor in every case, because k(e) typically demands
                    // a ~45-50% magnitude drop per photon -- these are
                    // large discrete jumps, same reason photonEnergy itself
                    // jumps energy by O(1) -- while only ~19% of
                    // (1+cos^2 theta)-weighted directions land close enough
                    // to axis to reach that big a drop from any magnitude
                    // at all).  This is the decisive result: it is not a
                    // question of finding the right R, exact or otherwise
                    // -- a single scalar-times-fixed-direction vector has
                    // one degree of freedom and is being asked to satisfy
                    // two generically incompatible constraints (hit the
                    // classical target magnitude; point along a direction
                    // fixed by unrelated energy/polarization physics).
                    // (4) IMPLEMENTED: decouple magnitude from direction,
                    // instead of asking one vector to set both.  The root
                    // cause common to (2) and (3) was never the SIZE of the
                    // kick, it was that a single scalar-times-fixed-
                    // direction vector has one degree of freedom serving
                    // two generically incompatible jobs (hit the classical
                    // target magnitude; point along a direction fixed by
                    // unrelated energy/polarization physics).  Splitting
                    // the jobs removes the conflict instead of trying to
                    // satisfy it:
                    //   magnitude <- classicalAngularMomentumMagnitude
                    //     (the exact-ODE-integrated k(e) result computed
                    //     above, independently verified to 1-2e-4 against a
                    //     measured trajectory -- REPLACES the magnitude,
                    //     exactly the same "replace, don't add" relationship
                    //     photonEnergy already has to the classical power
                    //     rate, so this is not the double-counting the
                    //     comment above (1)-(3) warns against: that warning
                    //     was about ADDING k(e) on top of an independent
                    //     full vector that ALSO sets magnitude, not about
                    //     assigning k(e) the magnitude role outright.
                    //   direction <- the same spin-vector subtraction as
                    //     before, used ONLY for its direction (normalized),
                    //     never for its norm.  Peters-Mathews-style k(e) is
                    //     a magnitude-only result by construction (derived
                    //     orbit-averaged with the orbital plane held fixed)
                    //     -- it says nothing about direction, so assigning
                    //     the photon's real, Stokes-V-verified spin
                    //     structure to fill exactly that gap does not
                    //     double-count anything either.
                    // This sidesteps all three dead ends above: no r x p
                    // reconstruction (1), no single-vector geometry forcing
                    // a magnitude INCREASE for x>=2 (2), no reachability
                    // constraint on a fixed direction (3) -- because
                    // magnitude is now assigned, not solved for or read off
                    // a subtraction's norm.  Side effect, verified below:
                    // this also removes the spurious e^2->0 clamp
                    // (README point L) that the old magnitude-from-norm
                    // approach caused whenever the spin kick left |L| too
                    // large for the now-more-negative E, since (E,L) after
                    // this photon are consistent with each other by
                    // construction (both trace back to the same exact-ODE
                    // integration).
                    const double zeemanSignLate=zeemanPhoton?zeemanDeltaM:1.0;
                    const double helicityPlusProbability=(zeemanPhoton&&zeemanDeltaM==0.0)
                        ?0.5:std::clamp(
                        (1.0+zeemanSignLate*cosThetaFromAxis)*(1.0+zeemanSignLate*cosThetaFromAxis)
                        /(2.0*(1.0+cosThetaFromAxis*cosThetaFromAxis)),
                        0.0,1.0);
                    const double helicity=helicityPreselected
                        ?preselectedHelicity
                        :(drawUniformUnit(stochasticSkipStream)
                            <helicityPlusProbability?1.0:-1.0);
                    // CREM_AXIAL_SPIN: take the photon's angular momentum as
                    // hbar on the ORBITAL axis, rather than hbar along its own
                    // direction of flight.
                    //
                    // The reason is that hbar*h*n is only the SPIN part, and
                    // for this radiation that is half the answer.  Averaged
                    // over the model's own emission pattern (1+cos^2 theta)
                    // and its own helicity split, <h cos(theta)> = 1/2
                    // exactly, so hbar*h*n carries 0.5/omega of angular
                    // momentum per unit energy.  The classical rotating
                    // dipole it stands for carries 1/omega -- checked here
                    // against the textbook formulas, d. x d.. over |d..|^2,
                    // which gives 1.000000/omega.  The missing half is the
                    // field's ORBITAL angular momentum, the exp(i phi)
                    // azimuthal phase of a rotating dipole's field, which no
                    // spin vector along n can represent.
                    //
                    // In multipole language an E1 photon from a circular
                    // current is a j=1, m=+-1 state about the ORBITAL axis, so
                    // the quantity that is conserved and quantised is J_z on
                    // that axis, not a spin along n.  Taking it that way makes
                    // dE/dL = hbar*omega/hbar = omega, which is exactly the
                    // dE/dL a circular Kepler orbit has -- so the energy and
                    // angular-momentum losses become consistent by
                    // construction, with no ceiling on the photon energy and
                    // no tilt of the plane.
                    const bool axialSpin=photonSpinAlongOrbitalAxis();
                    const Vec3 photonSpinAngularMomentum=zeemanPhoton
                        // Audit 504: L' = |L'| a^ with a^.B^ fixed by Delta m.
                        ?angularMomentumDirection*(elements.specificAngularMomentum
                            *reducedMass)-zeemanAfterHat*std::abs(
                            elements.specificAngularMomentum*reducedMass
                            -hbar*transferAt(elements.specificAngularMomentum*reducedMass))
                        :(axialSpin
                        ?angularMomentumDirection*(hbar*transferAt(
                            elements.specificAngularMomentum*reducedMass))
                        :photonDirection*(helicity*hbar));
                    // Audit 644: the photon's polarization from the axis and
                    // projection its angular momentum is booked with.
                    Vec3 polarizationReal{}, polarizationImag{};
                    if(photonType==PhotonMultipole::E1) {
                        if(zeemanPhoton) {
                            std::tie(polarizationReal,polarizationImag)=
                                e1PhotonPolarization(zeemanAxis,
                                    static_cast<int>(std::lround(zeemanDeltaM)),
                                    photonDirection);
                        } else if(axialSpin) {
                            std::tie(polarizationReal,polarizationImag)=
                                e1PhotonPolarization(angularMomentumDirection,
                                    transferAt(elements.specificAngularMomentum
                                        *reducedMass)>0.0?1:-1,photonDirection);
                        } else {
                            std::tie(polarizationReal,polarizationImag)=
                                e1PhotonPolarization(photonDirection,
                                    helicity>0.0?1:-1,photonDirection);
                        }
                    }
                    if(!result.labFramePhotons.empty()) {
                        result.labFramePhotons.back().polarizationReal=
                            polarizationReal;
                        result.labFramePhotons.back().polarizationImag=
                            polarizationImag;
                    }
                    const Vec3 orbitalAngularMomentumBefore=
                        angularMomentumDirection
                            *(elements.specificAngularMomentum*reducedMass);
                    const Vec3 directionTrial=
                        orbitalAngularMomentumBefore-photonSpinAngularMomentum;
                    const double directionTrialNorm=directionTrial.norm();
                    if(directionTrialNorm>1.0e-300) {
                        periapsisDirection=transportOrbitPlaneDirection(
                            periapsisDirection,orbitalAngularMomentumBefore,
                            directionTrial);
                        angularMomentumDirection=
                            directionTrial*(1.0/directionTrialNorm);
                    }
                    // else: keep the previous direction rather than an
                    // undefined one -- the same fallback the old norm-based
                    // branch used (leaving specificAngularMomentum at its
                    // prior value in that branch); here the magnitude line
                    // below still runs regardless, so only direction is
                    // affected by this edge case.
                    // MAGNITUDE stays with the classical k(e) relation, and
                    // the reason is measured rather than assumed.
                    //
                    // Taking it instead from the same vector subtraction that
                    // sets the direction closes the angular-momentum balance
                    // EXACTLY -- |J_after - J_before + s_photon| falls from
                    // 0.5718 hbar mean, 1.0905 worst, to 0.0000 -- because the
                    // spins do not change here, so L_after = L_before -
                    // hbar*h*n is conservation by construction.  It also
                    // destroys the orbit.
                    //
                    // A bound Kepler orbit has two parameters, and the energy
                    // and angular-momentum losses are not free of each other:
                    // e^2 = 1 + 2 E L^2/k^2 must stay non-negative, which caps
                    // |L| at its circular value for the energy that remains.
                    // The photon's hbar does not reduce |L| by hbar: it is
                    // subtracted as a VECTOR in a near-random direction, so it
                    // removes only hbar*cos(angle) at best and INCREASES |L|
                    // whenever that angle is obtuse.  The energy removed
                    // meanwhile demands a definite reduction, so the orbit
                    // keeps too much L and e^2 goes negative on the FIRST
                    // emission.  (An earlier version of this comment put the
                    // mismatch at "45% against 11%".  That compared
                    // percentages of |L| across two runs whose |L| differed,
                    // one of them inflated by the very runaway being
                    // diagnosed, and it is withdrawn.)
                    // Measured on seed 42, e^2 after each of the first
                    // emissions: -1.37, -0.487, +0.0152, +0.363, -8.83,
                    // against machine zero throughout with k(e).
                    //
                    // So the two conservation laws over-determine this
                    // parametrization, and closing the angular one by itself
                    // is not available: it would need the photon's energy and
                    // its hbar to be drawn consistently with each other, which
                    // is a change to the emission, not to this line.
                    //
                    // The spin-magnitude subtraction, DEFAULT since audit
                    // 228, closes J.  CREM_NO_SPIN_MAGNITUDE turns it off.
                    //
                    // THE SECOND HALF OF THAT SENTENCE IS NOW STALE and is
                    // corrected here rather than left to mislead.  It used to
                    // read "and produces unphysical orbital elements; both
                    // are expected", on a measurement of e^2 after the first
                    // emissions reading -1.37, -0.487, +0.0152, +0.363,
                    // -8.83.  Remeasured after the operator-split fix to the
                    // L<->S transport and the envelope-shape fix to the
                    // secular step -- both of which changed what L is when a
                    // photon arrives -- it does NOT reproduce: over ten
                    // emissions on four seeds e^2 comes out 0.7124, 0.3615,
                    // 0.4017 and machine zero elsewhere, never negative.
                    //
                    // And it does what it was meant to do.  The angular
                    // momentum the orbit surrenders, against what the photon
                    // demands, goes from 0.266 of it on average with the
                    // classical k(e) magnitude (range 0.158..0.423) to 0.879
                    // with this one (range 0.451..2.305).
                    //
                    // It is still not the default, for a reason that is a
                    // cost rather than a defect: the resulting orbit is
                    // ECCENTRIC (e = 0.844 after the first photon on seed 42
                    // against exactly 0 with k(e)), the eccentricity factor
                    // (1+e^2/2)/(1-e^2)^(5/2) is then 30.6, and trajectories
                    // censor on the default wall-clock budget.  Whether that
                    // trade is worth making is a production decision, not a
                    // code one, and it wants an ensemble rather than the
                    // four seeds measured here.
                    // MADE THE DEFAULT in audit 228, on the measurement
                    // recorded above: the recorded blocker (e^2 < 0) does
                    // not reproduce, and the switch takes the angular
                    // momentum the orbit surrenders from 0.266 of what the
                    // photon demands to 0.879.  The remaining cost is
                    // compute, not physics -- the resulting orbit is
                    // eccentric and its eccentricity factor reaches 30.6,
                    // so trajectories are correspondingly slower and a
                    // caller on a tight wall-clock budget may see censoring
                    // it did not see before.  CREM_NO_SPIN_MAGNITUDE
                    // restores the classical k(e) magnitude exactly.
                    const bool useSpinMagnitude=
                        std::getenv("CREM_NO_SPIN_MAGNITUDE")==nullptr;
                    // CREM_L_UPDATE: the emission does not DECREMENT the
                    // angular momentum, it RECOMPUTES it from the post-kick
                    // energy, L = sqrt(A^2 (1-e^2)/(2 E_after)).  With e
                    // identically zero -- which is what the floor's clamp
                    // produces, and what is measured -- that is L =
                    // A/sqrt(2 E_after), so L is a pure function of the
                    // energy and must FALL as the orbit binds.  Printing the
                    // inputs beside the result is what turns "L rises where
                    // it should fall" into a located discrepancy.
                    if(std::getenv("CREM_L_UPDATE"))
                        std::fprintf(stderr,
                            "CREM_LUPD e2here=%.17e e2used=%.17e "
                            "Ebefore=%.17e Eafter=%.17e Lold=%.17e "
                            "Lnew=%.17e\n",
                            eccentricitySquaredHere,
                            classicalEccentricitySquared,
                            energyBeforeKick,energyAfterKick,
                            elements.specificAngularMomentum*reducedMass/hbar,
                            classicalAngularMomentumMagnitude
                                *reducedMass/hbar);
                    const double installedAngularMomentum=
                        clampAboveGroundStateAngularMomentum(
                            (useSpinMagnitude&&directionTrialNorm>1.0e-300)
                                ?directionTrialNorm/reducedMass
                                :classicalAngularMomentumMagnitude);
                    // The line above prints the CLASSICAL candidate as Lnew,
                    // which under the spin magnitude is not what is
                    // installed, so the per-photon closure could not be read
                    // from that trace at all (audit 140).  Printed here
                    // instead, after the choice, for the diagnostic only.
                    if(std::getenv("CREM_L_UPDATE"))
                        std::fprintf(stderr,"CREM_LUSED Lused=%.17e\n",
                            installedAngularMomentum*reducedMass/hbar);
                    elements.specificAngularMomentum=installedAngularMomentum;
                    const Vec3 hiddenBeforePhoton=bookHiddenJ?hiddenJOf(
                        emissionEnergyBefore,emissionLBefore,emissionAxisBefore,
                        emissionPeriapsisBefore,emissionDipoleFirstBefore,
                        emissionDipoleSecondBefore):Vec3{};
                    bookHiddenAngularMomentum(hiddenBeforePhoton,"photon");
                    if(gPhotonBalanceAudit.enabled) {
                        // Same balance as the two-body path, on the variables
                        // this one keeps: J = L_vector + S_1 + S_2, and the
                        // photon here DOES carry hbar*helicity along its own
                        // direction, so the conserving residual is
                        // J_after - J_before + s_photon = 0.
                        const double gyroFirst=firstGyromagneticRatioOf();
                        const double gyroSecond=secondGyromagneticRatioOf();
                        auto spinOf=[&](const Vec3& d,double gyro){
                            return gyro!=0.0?d*(1.0/gyro):Vec3{}; };
                        const Vec3 spinBefore=spinOf(emissionDipoleFirstBefore,
                                                     gyroFirst)
                                             +spinOf(emissionDipoleSecondBefore,
                                                     gyroSecond);
                        const Vec3 spinAfter=spinOf(firstDipole,gyroFirst)
                                            +spinOf(secondDipole,gyroSecond);
                        const Vec3 orbitalBefore=emissionAxisBefore
                            *(emissionLBefore*reducedMass);
                        const Vec3 orbitalAfter=angularMomentumDirection
                            *(elements.specificAngularMomentum*reducedMass);
                        // with the hidden angular momentum (audit 562): the
                        // conserved total is L + S + Delta J_hid
                        const Vec3 hiddenAfterPhoton=bookHiddenJ?hiddenJNow():Vec3{};
                        const Vec3 change=(orbitalAfter+spinAfter+hiddenAfterPhoton)
                                         -(orbitalBefore+spinBefore+hiddenBeforePhoton);
                        const Vec3 photonSpin=photonSpinAngularMomentum;
                        gPhotonBalanceAudit.angularSamples.fetch_add(
                            1,std::memory_order_relaxed);
                        const double residualHbar=
                            (change+photonSpin).norm()/hbar;
                        recordPhotonWorst(
                            gPhotonBalanceAudit.worstAngularResidualHbar,
                            residualHbar);
                        addPhotonSum(
                            gPhotonBalanceAudit.sumAngularResidualHbar,
                            residualHbar);
                        // What the vector subtraction alone would have given,
                        // against what the k(e) rule actually assigned.
                        const double subtractionMagnitude=
                            (orbitalBefore-photonSpin).norm();
                        recordPhotonWorst(
                            gPhotonBalanceAudit.worstMagnitudeOverrideHbar,
                            std::abs(orbitalAfter.norm()-subtractionMagnitude)
                                /hbar);
                        addPhotonSum(
                            gPhotonBalanceAudit.sumMagnitudeOverrideHbar,
                            std::abs(orbitalAfter.norm()-subtractionMagnitude)
                                /hbar);
                        const double orbitalChangeHbar=
                            (orbitalAfter-orbitalBefore).norm()/hbar;
                        recordPhotonWorst(
                            gPhotonBalanceAudit.worstOrbitalChangeHbar,
                            orbitalChangeHbar);
                        addPhotonSum(
                            gPhotonBalanceAudit.sumOrbitalChangeHbar,
                            orbitalChangeHbar);
                    }
                    if(std::getenv("CREM_EMISSION_REACH")) {
                        const double axisTurn=std::acos(std::clamp(
                            dot(emissionAxisBefore,angularMomentumDirection),
                            -1.0,1.0))*180.0/pi;
                        // e^2 = 1 + 2 E L^2 / k^2 -- it can only fall as the
                        // orbit radiates, and going negative is unphysical.
                        // This is the failure mode k(e) was introduced to
                        // avoid, so it is what the switch has to be judged on.
                        const double eccentricitySquaredAfter=1.0
                            +2.0*elements.specificEnergy
                            *elements.specificAngularMomentum
                            *elements.specificAngularMomentum
                            /(attractionParameter*attractionParameter);
                        // omega AT THE EMISSION, not at the checkpoint start.
                        // The orbit sinks within a skip, and the code already
                        // carries that: energyRatio = (1-s)^(-2/3) is |E|
                        // growing along the skip, and a Kepler orbit has
                        // omega ~ |E|^(3/2), so omega scales by
                        // energyRatio^1.5 -- the very factor photonEnergy is
                        // multiplied by.  When the cascade has already moved
                        // the state, effectivePhotonEnergyReference is instead
                        // rebuilt from the current elements and the ratio is 1.
                        // Either way hbar*omega at the emission is
                        //
                        //   effectivePhotonEnergyReference
                        //       * (useExactEnergyRatio ? 1 : energyRatio^1.5)
                        //
                        // which makes E_gamma/(hbar*omega) equal the harmonic
                        // number identically, before any trim.  That identity
                        // is checked in the print below and is what says the
                        // frequency is the right one.
                        const double hbarOmegaAtEmission=
                            effectivePhotonEnergyReference
                            *std::pow(useExactEnergyRatio?1.0:energyRatio,1.5);
                        const double omegaHere=hbarOmegaAtEmission/hbar;
                        const double staleOmega=2.0*pi/period;
                        const double demandedHbar=
                            photonEnergy/(omegaHere*hbar);
                        const double removedHbar=
                            std::abs(emissionLBefore
                                     -elements.specificAngularMomentum)
                            *reducedMass/hbar;
                        std::printf("CREM_REACH %.9e %.9e %.9e %.9e %.9e"
                                    " %.9e %.9e %.9e %.9e %.9e %d %.9e"
                                    " %.9e %.9e",
                            emissionEnergyBefore>0.0||emissionEnergyBefore<0.0
                                ?elements.specificEnergy/emissionEnergyBefore
                                :0.0,
                            emissionLBefore>0.0
                                ?elements.specificAngularMomentum/emissionLBefore
                                :0.0,
                            axisTurn,
                            (centreOfMassVelocity-emissionComBefore).norm(),
                            photonEnergy,
                            eccentricitySquaredHere,eccentricitySquaredAfter,
                            demandedHbar,removedHbar,
                            omegaHere/staleOmega,harmonicNumber,
                            // Effective principal level, the quantity the
                            // Bohr ladder is gated on (it reaches only n>=2).
                            std::sqrt(pairBindingEnergy(activePair)
                                /std::max(reducedMass
                                    *std::abs(emissionEnergyBefore),
                                    std::numeric_limits<double>::min())),
                            // the orbital angular momentum in hbar
                            emissionLBefore*reducedMass/hbar,
                            // and the simulated time AT THIS EMISSION, which
                            // is what the waiting time between photons is
                            // read from.  Until audit 359 this printed the
                            // checkpoint's start (audit 332); the photon sits
                            // at sAtPhoton inside the skip, and its offset is
                            // the same closed form properTimeUpToS uses for
                            // the lab clock below.
                            simulatedTimeTotal+(jumpParameter>1.0e-12
                                ?measuredElapsed
                                    *static_cast<double>(orbitsToSkip)
                                    *(sAtPhoton/jumpParameter)
                                    *(isStochastic?1.0:(1.0-0.5*sAtPhoton))
                                :0.0));
                        // audit 1418: column 16 (S-photon level shift, J) only with a field
                        if(gExternalElectricField.squaredNorm()>0.0)
                            std::printf(" %.9e\n",starkLevelShift);
                        else std::printf("\n");
                    }
                    // CREM_EMISSION_LEDGER (audit 466, diagnostic only): the
                    // full state before and after this photon, for checking
                    // every classical and quantum conservation law offline --
                    // orbit (E, L vector, periapsis), both moments, the level
                    // energy beyond Bohr (U + F), the hidden angular momentum
                    // of the moments (audit 456), the pair's velocity, and the
                    // photon (energy, direction, helicity, angular momentum).
                    if(std::getenv("CREM_EMISSION_LEDGER")) {
                        const double kSpec=attractionParameter;
                        const auto ledgerSide=[&](double Espec,double Lspec,
                                const Vec3& axis,const Vec3& peri,
                                const Vec3& m1,const Vec3& m2,
                                double& level,Vec3& hidden){
                            const double semi=kSpec/(2.0*std::abs(Espec));
                            const double e2=std::max(0.0,1.0+2.0*Espec*Lspec
                                *Lspec/(kSpec*kSpec));
                            const double ecc=std::min(0.999999,std::sqrt(e2));
                            level=levelEnergyBeyondBohr(semi,ecc,axis,peri,
                                m1,m2,Lspec*reducedMass);
                            hidden=hiddenAngularMomentumOrbitAveraged(semi,ecc,
                                axis,peri,m1,m2);
                        };
                        double levelBefore=0.0,levelAfter=0.0;
                        Vec3 hiddenBefore,hiddenAfter;
                        ledgerSide(emissionEnergyBefore,emissionLBefore,
                            emissionAxisBefore,emissionPeriapsisBefore,
                            emissionDipoleFirstBefore,emissionDipoleSecondBefore,
                            levelBefore,hiddenBefore);
                        ledgerSide(elements.specificEnergy,
                            elements.specificAngularMomentum,
                            angularMomentumDirection,periapsisDirection,
                            firstDipole,secondDipole,levelAfter,hiddenAfter);
                        const auto v3=[](const Vec3& v){
                            char b[96]; std::snprintf(b,sizeof b,"%.12e %.12e %.12e",
                                v.x,v.y,v.z); return std::string(b); };
                        std::fprintf(stderr,"CREM_LEDGER t %.9e Eg %.12e harm %d"
                            " hel %.0f singlet %d dir %s sphoton %s"
                            " epsR %s epsI %s"
                            " | B E %.15e L %.15e ax %s peri %s m1 %s m2 %s"
                            " vcm %s UF %.12e hidJ %s"
                            " | A E %.15e L %.15e ax %s peri %s m1 %s m2 %s"
                            " vcm %s UF %.12e hidJ %s\n",
                            // Audit 502: the photon's own time -- the clock
                            // plus this checkpoint up to sAtPhoton (the clock
                            // itself advances only after the photon loop, so
                            // printing it alone dropped the checkpoint).
                            simulatedTimeTotal+(jumpParameter>1.0e-12
                                ?measuredElapsed*static_cast<double>(orbitsToSkip)
                                    *(sAtPhoton/jumpParameter)
                                    *(isStochastic?1.0:(1.0-0.5*sAtPhoton))
                                :0.0),photonEnergy+naturalWidthShift+starkLevelShift,harmonicNumber,
                            helicity,int(gSingletChannelEligible),
                            v3(photonDirection).c_str(),
                            v3(photonSpinAngularMomentum).c_str(),
                            v3(polarizationReal).c_str(),
                            v3(polarizationImag).c_str(),
                            emissionEnergyBefore*reducedMass,
                            emissionLBefore*reducedMass,
                            v3(emissionAxisBefore).c_str(),
                            v3(emissionPeriapsisBefore).c_str(),
                            v3(emissionDipoleFirstBefore).c_str(),
                            v3(emissionDipoleSecondBefore).c_str(),
                            v3(emissionComBefore).c_str(),levelBefore,
                            v3(hiddenBefore).c_str(),
                            elements.specificEnergy*reducedMass,
                            elements.specificAngularMomentum*reducedMass,
                            v3(angularMomentumDirection).c_str(),
                            v3(periapsisDirection).c_str(),
                            v3(firstDipole).c_str(),v3(secondDipole).c_str(),
                            v3(centreOfMassVelocity).c_str(),levelAfter,
                            v3(hiddenAfter).c_str());
                    }
                    radiatedEnergyTotal+=photonEnergy;
                    result.quantizedEmittedEnergyJoules+=photonEnergy;
                    ++result.emittedPhotonCount;
                    ++photonCountDebug;
                    if(std::getenv("CREM_DEBUG"))
                        std::cerr<<"    PHOTON #"<<photonCountDebug<<" x="<<x
                                 <<" harmonic="<<harmonicNumber
                                 <<" photonEnergy="<<photonEnergy
                                 <<"J W_after="<<invariantEnergyAfter
                                 <<"J |v_cm|="<<centreOfMassVelocity.norm()
                                 <<" energyBeforeKick="<<energyBeforeKick
                                 <<" newE="<<elements.specificEnergy
                                 <<" e0^2="<<eccentricitySquaredHere
                                 <<" helicity="<<helicity
                                 <<" L_spec(magnitude=k(e))="
                                 <<elements.specificAngularMomentum
                                 <<" L_spec(classical k)="
                                 <<classicalAngularMomentumMagnitude
                                 <<" |L_dir|="<<angularMomentumDirection.norm()
                                 <<std::endl;
                    stochasticSkipThreshold=
                        drawEmissionThreshold(stochasticSkipStream);
                }
            }
        } else {
            radiatedEnergyTotal+=
                (updatedEnergyMagnitude-energyMagnitude)*reducedMass;
            elements.specificEnergy=
                clampAboveGroundState(-updatedEnergyMagnitude);
            if(shapeAngularFactor860!=1.0)
                elements.specificAngularMomentum*=shapeAngularFactor860;
            else
                elements.specificAngularMomentum*=
                    std::pow(energyGrowth,angularExponent);
        }
        // A photon changed the orbit: the rate measured on the old one no
        // longer predicts the next threshold crossing.
        if(!photonTimingsThisCheckpoint.empty()) hazardRatePrimed=false;
        simulatedTimeTotal+=checkpointProperTime;
        // Lab-frame counterpart (README point N): the checkpoint's elapsed
        // proper time as a function of position s in [0,jumpParameter]
        // through its envelope (period shrinks linearly over the
        // orbitsToSkip orbits, so integrating the per-orbit period from 0 to
        // s/jumpParameter gives this closed form -- it reduces to the
        // formula immediately above at s=jumpParameter exactly).  Guarded at
        // jumpParameter<=1e-12 for the same reason sAtPhoton's own formula
        // is (README point E4): in that regime sAtPhoton is forced to ~0 for
        // every photon regardless of hFraction, so "time elapsed up to
        // there" is correctly ~0 too, and the whole checkpoint collapses to
        // one segment at the LATEST beta below.
        const auto properTimeUpToS=[&](double s) {
            if(jumpParameter<=1.0e-12) return 0.0;
            return measuredElapsed*static_cast<double>(orbitsToSkip)
                *(s/jumpParameter)*(isStochastic?1.0:(1.0-0.5*s));
        };
        {
            double labIncrement=0.0;
            double previousS=0.0;
            for(const auto& timing:photonTimingsThisCheckpoint) {
                const double sAtThisPhoton=timing.first;
                const double betaBeforeThisPhoton=timing.second;
                labIncrement+=gammaFromBeta(betaBeforeThisPhoton)
                    *(properTimeUpToS(sAtThisPhoton)
                        -properTimeUpToS(previousS));
                previousS=sAtThisPhoton;
            }
            // Tail segment: from the last photon fired this checkpoint (or
            // the very start, if none fired) to the checkpoint's own end, at
            // the recoil speed left behind by whichever photons already
            // fired -- exactly centreOfMassVelocity's current value, since
            // nothing else moves it.
            // Was a sixth, independent copy of checkpointProperTime's
            // formula, which is exactly how the lab clock came to disagree
            // with the proper clock the moment the shape above changed.
            // One definition, used twice.
            const double totalProperThisCheckpoint=checkpointProperTime;
            const double tailBeta=centreOfMassVelocity.norm()/c;
            labIncrement+=gammaFromBeta(tailBeta)
                *(totalProperThisCheckpoint-properTimeUpToS(previousS));
            // The pair's own drift (audit section 110) multiplies the whole
            // checkpoint, evaluated at its MIDPOINT so a checkpoint is not
            // timed entirely at either end's speed.  Factorized against the
            // photon-recoil gammas above rather than added inside each
            // segment: the two speeds are independent to O(beta^2
            // beta_drift^2), and at the drift speeds measured here (5e-3 at
            // the end of an inspiral) that cross term is below 1e-10.
            const Vec3 driftAtMidpoint=dipoleDriftMomentum
                +driftPerOrbit*(0.5*static_cast<double>(orbitsToSkip));
            labIncrement*=labDriftGamma(
                driftAtMidpoint.norm()/((firstMass+secondMass)*c));
            dipoleDriftMomentum=dipoleDriftMomentum
                +driftPerOrbit*static_cast<double>(orbitsToSkip);
            result.centreOfMassDriftBeta=
                dipoleDriftMomentum.norm()/((firstMass+secondMass)*c);
            labFrameTimeTotal+=labIncrement;
        }
        revolutionsTotal+=static_cast<double>(orbitsToSkip);
        if(print858) {
            const auto axis858=[&](const OsculatingElements& el){
                return -attractionParameter/(2.0*el.specificEnergy); };
            const auto ecc858=[&](const OsculatingElements& el){
                return std::sqrt(std::max(0.0,1.0+2.0*el.specificEnergy
                    *el.specificAngularMomentum*el.specificAngularMomentum
                    /(attractionParameter*attractionParameter))); };
            const double a0=axis858(elementsAtStart858), e0=ecc858(elementsAtStart858);
            const double a1=axis858(elements), e1=ecc858(elements);
            const double kepler=2.0*pi*std::sqrt(a0*a0*a0/attractionParameter);
            const double averagedLoss=kepler*attractionParameter
                *classicalInspiralCoefficient()*(1.0+0.5*e0*e0)
                /(2.0*a0*a0*a0*a0*std::pow(1.0-e0*e0,2.5));
            const double apair=pairBohrRadius(activePair);
            std::fprintf(stderr,"ORBIT858 seed %llu phen %d ck %d t %.9e tlab %.9e rev %.6e"
                " a0 %.9e e0 %.9f a1 %.9e e1 %.9f einv %.9f LoverL0 %.9f skip %d"
                " loss %.9f per %.9f tavg %.9e\n",
                static_cast<unsigned long long>(seed),selectedPhenomenon,checkpoint,
                simulatedTimeTotal,labFrameTimeTotal,revolutionsTotal,
                a0/apair,e0,a1/apair,e1,
                dipoleCircularizingEccentricity(result.initialSemiMajorAxis,
                    result.initialEccentricity,a1),
                elements.specificAngularMomentum/angularMomentumAtPreparation858,
                orbitsToSkip,std::abs(lossPerOrbit)/averagedLoss,
                measuredElapsed/kepler,
                dipoleCircularizingInspiralSeconds(result.initialSemiMajorAxis,
                    result.initialEccentricity,a1));
        }
        // Second half of the symmetric conservative step, now evaluated at
        // the post-radiation semi-major axis and orbital vector.
        //
        // The measured mechanical orbit is an OBSERVATION used to size this
        // checkpoint, not an additional state advance.  checkpointProperTime
        // already contains all orbitsToSkip orbits, including that first
        // measured orbit.  Starting both halves from the checkpoint's own
        // carried moments, rather than from run.finalState, counts that orbit
        // exactly once over the two half-steps.
        // Proper time that actually follows the last photon of this
        // checkpoint.  With no photon this is 0.5*checkpointProperTime and
        // the split stays symmetric, exactly as before; with one it is the
        // remainder, which is what stops the new orbit being transported for
        // the old one's share.  Capped at the symmetric half so a photon
        // early in the skip cannot lengthen this side beyond it.
        const double secondHalfElapsed=[&]{
            if(photonTimingsThisCheckpoint.empty())
                return 0.5*checkpointProperTime;
            const double lastPhotonS=photonTimingsThisCheckpoint.back().first;
            return std::min(0.5*checkpointProperTime,
                std::max(0.0,checkpointProperTime
                    -properTimeUpToS(lastPhotonS)));
        }();
        if(!advanceSpinOrbitHalf(
               -attractionParameter/(2.0*elements.specificEnergy),
               secondHalfElapsed)) {
            // Bare return: calibrationOutcome is whatever it was, and if
            // nothing has set it this is still its NumericalFailure default,
            // so the trajectory is reported as a numerical failure with no
            // diagnostic at all.  Name it.
            if(std::getenv("CREM_DEBUG"))
                std::cerr<<"  DIAG failure=spin-orbit-half-second"
                         <<" specificEnergy="<<elements.specificEnergy
                         <<" specificAngularMomentum="
                         <<elements.specificAngularMomentum
                         <<" a="<<(-attractionParameter
                             /(2.0*elements.specificEnergy))<<std::endl;
            return result;
        }
        // CREM_PAIR_L_WITH_E: an EXPERIMENT, off by default.
        //
        // Measured between photons in the production path: |E| and L move
        // TOGETHER, dE/E = +4.069e-07 against dL/L = +4.079e-07 per
        // checkpoint.  For a Kepler orbit at e = 0 the relation is
        // L = A/sqrt(2|E|), i.e. dL/L = -1/2 dE/E, so L should fall at half
        // the rate rather than rise at the same one -- the pair drifts off
        // its own (E,L) relation until the next photon recomputes L from E
        // and snaps it back.  This re-imposes that relation at the END of
        // every checkpoint, using exactly the formula the emission already
        // uses, so no new physics enters: it only asks what the observable
        // does when the drift is removed.
        //
        // Deliberately NOT the default.  The drift is bounded and reset at
        // each emission, the transport that produces it conserves J to
        // machine precision, and the spin-orbit torque it represents is a
        // real effect rather than an obvious fault -- so the honest move is
        // to measure the consequence behind a flag, not to legislate the
        // answer into the production path.
        if(std::getenv("CREM_PAIR_L_WITH_E")
           &&elements.specificEnergy<0.0) {
            const double eccentricitySquaredNow=std::max(0.0,1.0
                +2.0*elements.specificEnergy
                    *elements.specificAngularMomentum
                    *elements.specificAngularMomentum
                    /(attractionParameter*attractionParameter));
            const double keplerConsistent=std::sqrt(std::max(0.0,
                attractionParameter*attractionParameter
                *(1.0-eccentricitySquaredNow)
                /(2.0*std::abs(elements.specificEnergy))));
            if(std::isfinite(keplerConsistent)&&keplerConsistent>0.0)
                elements.specificAngularMomentum=
                    clampAboveGroundStateAngularMomentum(keplerConsistent);
        }
        if(!(elements.specificEnergy<0.0)||!std::isfinite(elements.specificEnergy)
           ||!std::isfinite(elements.specificAngularMomentum)) {
            if(std::getenv("CREM_DEBUG"))
                std::cerr<<"  DIAG failure=elements-after-second-half"
                         <<" specificEnergy="<<elements.specificEnergy
                         <<" specificAngularMomentum="
                         <<elements.specificAngularMomentum<<std::endl;
            result.calibrationOutcome=SimulationOutcome::NumericalFailure;
            result.calibrationSeconds=simulatedTimeTotal;
            result.calibrationSecondsLab=labFrameTimeTotal;
            return result;
        }
    }
    result.calibrationOutcome=SimulationOutcome::ObservationLimit;
    result.calibrationSeconds=simulatedTimeTotal;
    result.calibrationSecondsLab=labFrameTimeTotal;
    return result;
}

// The historical signature: the reaction model selected on the command line.
inline CremCollapseEstimate estimateCremCollapse(std::uint64_t seed,
                                           int selectedPhenomenon,
                                           double wallClockBudgetSeconds) {
    return estimateCremCollapse(seed,selectedPhenomenon,wallClockBudgetSeconds,
                                gRadiationReactionModel);
}

// Fills the collapse-time fields of `target` (see collapseTransitSeconds):
// the continuous electric-dipole transit from a_pair to collisionBoundaryRadius
// for the same seed and channel.  `sameModelRun` is the estimate already made
// under the command-line model; when that model IS the continuous one it is
// reused instead of integrated twice.
inline void measureCollapseTransit(CremCollapseEstimate& target,
                                   const CremCollapseEstimate& sameModelRun,
                                   std::uint64_t seed,int selectedPhenomenon,
                                   double wallClockBudgetSeconds) {
    constexpr ChargeRadiationReactionModel continuousModel=
        ChargeRadiationReactionModel::individualLandauLifshitz;
    // Audit 856: the transit starts at the PREPARED separation -- a_n = n^2
    // a_pair (--level) or --start-radius -- not at a_pair regardless of the
    // preparation; at n = 1 without --start-radius this is a_pair * 1 * 1,
    // bit-identical.  CREM_COLLAPSE_TRANSIT_LEGACY=1 restores a_pair (a start
    // anywhere else then yields no collapse time).
    static const bool legacy856=std::getenv("CREM_COLLAPSE_TRANSIT_LEGACY")!=nullptr;
    const double startRadius=legacy856
        ?pairBohrRadius(activePair)
        :(gInitialSeparationOverride>0.0
            ?gInitialSeparationOverride
            :pairBohrRadius(activePair)
                *static_cast<double>(gInitialPrincipalLevel)
                *static_cast<double>(gInitialPrincipalLevel));
    const double endRadius=collisionBoundaryRadius;
    const double coefficient=3.0*classicalInspiralCoefficient();
    target.collapseTransitReferenceSeconds=
        (std::pow(startRadius,3.0)-std::pow(endRadius,3.0))/coefficient;
    // Audit 855: CREM_DEBUG_COLLAPSE_TRANSIT=1 prints one TRANSIT855 line per
    // seed (stderr): why the transit is used or dropped.  Print only.
    static const bool debug855=std::getenv("CREM_DEBUG_COLLAPSE_TRANSIT")!=nullptr;
    if(gGroundStateEmissionFloor) {
        if(debug855) std::fprintf(stderr,"TRANSIT855 seed %llu phen %d decision floor\n",
            static_cast<unsigned long long>(seed),selectedPhenomenon);
        return;
    }
    const auto wall855=std::chrono::steady_clock::now();
    const CremCollapseEstimate transit=
        gRadiationReactionModel==continuousModel
            ?sameModelRun
            :estimateCremCollapse(seed,selectedPhenomenon,
                                  wallClockBudgetSeconds,continuousModel);
    target.collapseTransitOutcome=transit.calibrationOutcome;
    target.collapseTransitCensoredSeconds=transit.calibrationSeconds;
    const bool startOk855=
        std::abs(transit.initialSemiMajorAxis/startRadius-1.0)<=1.0e-6;
    const bool outcomeOk855=
        transit.calibrationOutcome==SimulationOutcome::ReachedCutoff
        &&std::isfinite(transit.lifetimeSecondsLab);
    if(debug855) {
        const double wallSeconds=std::chrono::duration<double>(
            std::chrono::steady_clock::now()-wall855).count();
        std::fprintf(stderr,"TRANSIT855 seed %llu phen %d a0ratio %.9f outcome %d stop %d"
            " tlab %.9e aterm %.6e ref_start %.9e wall %.3f decision %s e0 %.9f eref %.9e\n",
            static_cast<unsigned long long>(seed),selectedPhenomenon,
            transit.initialSemiMajorAxis/startRadius,
            static_cast<int>(transit.calibrationOutcome),
            static_cast<int>(transit.stopCause),transit.lifetimeSecondsLab,
            transit.terminalSemiMajorAxis/startRadius,
            (std::pow(transit.initialSemiMajorAxis,3.0)-std::pow(endRadius,3.0))
                /coefficient,wallSeconds,
            !startOk855?"rejected_start":(!outcomeOk855?"rejected_outcome":"used"),
            transit.initialEccentricity,
            dipoleCircularizingInspiralSeconds(transit.initialSemiMajorAxis,
                transit.initialEccentricity,endRadius));
    }
    if(!startOk855) {
        if(!legacy856&&outcomeOk855) target.collapseTransitStartRejected=true;
        return;
    }
    if(!outcomeOk855) return;
    // The mid-orbit cutoff branch stops ON the Compton barrier and records no
    // terminal elements; everything else records the terminal semi-major axis.
    const double stopRadius=std::isfinite(transit.terminalSemiMajorAxis)
        ?transit.terminalSemiMajorAxis:collapseStopRadius();
    // The tail is a closed-form PROPER time of the drifting pair, so it
    // carries the drift's gamma like the measured part does (audit 110).
    target.collapseTransitTailSeconds=
        (std::pow(stopRadius,3.0)-std::pow(endRadius,3.0))/coefficient
        *labDriftGamma(transit.centreOfMassDriftBeta);
    target.collapseTransitDriftBeta=transit.centreOfMassDriftBeta;
    // LAB time: lifetimeSecondsLab integrates gamma of the recoil and of the
    // pair's own drift checkpoint by checkpoint.
    target.collapseTransitSeconds=
        transit.lifetimeSecondsLab+target.collapseTransitTailSeconds;
    target.collapseTransitInitialEccentricity=transit.initialEccentricity;
    target.collapseTransitEccentricReferenceSeconds=
        dipoleCircularizingInspiralSeconds(transit.initialSemiMajorAxis,
            transit.initialEccentricity,endRadius);
}

// HARMONIC-TABLE ENERGY IDENTITY, enforced once per process.
//
// This is the half of the quantized channel's energy balance that the
// per-checkpoint enforced check inside estimateCremCollapse() structurally
// CANNOT see.  There, the hazard divides by hazardReference = E_ref/S(e)
// while the count is multiplied by S(e), so S cancels and that check is
// blind to whether S(e) is right at all.
//
// S(e) is right only if it equals <1/n> under the power spectrum, because
// then -- and only then -- does the mean harmonic drawn from the COUNT
// distribution (power_n/n) satisfy
//
//     <n> = 1 / <1/n>_power = 1 / S(e),
//
// which is exactly what makes the emitted energy N*<n>*E_ref reproduce the
// classical power P no matter how that power is spread over harmonics.
// eccentricOrbitHazardSuppression and eccentricOrbitHarmonicNumber are built
// by SEPARATE numerical decompositions, so nothing but this identity ties
// them together: let them drift and the model radiates the wrong energy
// while every per-checkpoint identity still passes.
//
// It lives here, not in the validation suite, because crem_collapse.hpp sits
// inside positronium.cpp's production #ifndef and is not compiled into the
// validation executable at all -- so the validator cannot reach these two
// tables.  Running it once at the top of the experiment costs ~0.3M table
// evaluations against a run measured in seconds.
//
// Band 0.10, not tighter: both tables are interpolated, and the measured
// residual runs 0.975-1.065 across the grid, worst at e=0.95 where the count
// distribution's mean sits far out on a heavy tail that sixteen quantile
// columns resolve only coarsely.  Stopped at e=0.97 because the harmonic
// table's own eccentricity grid ends at 0.98 and its last quantile column is
// a deliberate 1.5x cap: at e=0.99, S(e)=0.000853 asks for <n>=1172, which a
// capped table cannot represent and never claimed to.
inline void verifyHarmonicEnergyIdentity() {
    constexpr int sampleCount=20001;
    constexpr double band=0.10;
    static constexpr double eccentricities[]={0.0,0.1,0.2,0.3,0.4,0.5,0.6,
        0.7,0.75,0.8,0.85,0.9,0.93,0.95,0.97};
    for(const double eccentricity:eccentricities) {
        const double suppression=
            eccentricOrbitHazardSuppression(eccentricity);
        long double harmonicSum=0.0L;
        for(int i=0;i<sampleCount;++i) {
            harmonicSum+=std::max(1,static_cast<int>(std::lround(
                eccentricOrbitHarmonicNumber(eccentricity,
                    (i+0.5)/static_cast<double>(sampleCount)))));
        }
        const double meanHarmonic=
            static_cast<double>(harmonicSum/sampleCount);
        const double residual=suppression*meanHarmonic-1.0;
        if(!std::isfinite(residual)||std::abs(residual)>band) {
            std::cerr<<"CREM ENFORCED CHECK FAILED: harmonic energy identity "
                       "broken at e="<<eccentricity<<".  S(e)="<<suppression
                     <<", <n>="<<meanHarmonic<<", S(e)*<n>-1="<<residual
                     <<" (band "<<band<<").  eccentricOrbitHazardSuppression "
                       "and eccentricOrbitHarmonicNumber no longer describe "
                       "the same harmonic decomposition, so the quantized "
                       "channel radiates the wrong energy."<<std::endl;
            throw std::runtime_error(
                "harmonic energy identity violated -- see stderr");
        }
    }
}

inline std::vector<CremCollapseEstimate> runCremCollapseExperiment(
    std::uint64_t masterSeed,int selectedPhenomenon,int runCount,
    double wallClockBudgetSeconds) {
    // Keep the safety boundary valid for non-CLI callers too.  In particular,
    // comparisons against NaN or +infinity never become true and would disable
    // every wall-clock stop inside estimateCremCollapse().
    if(!(wallClockBudgetSeconds>0.0)
       ||!std::isfinite(wallClockBudgetSeconds)) {
        throw std::invalid_argument(
            "--crem-wallclock-budget-s must be finite and positive");
    }
    // Enforced before any trajectory runs: a broken table identity would
    // silently misradiate every one of them.
    verifyHarmonicEnergyIdentity();
    std::vector<CremCollapseEstimate> estimates(static_cast<size_t>(runCount));
    std::atomic<int> nextIndex{0};
    std::atomic<int> completed{0};
    std::mutex outputMutex;
    const int workerCount=std::min(runCount,
        static_cast<int>(std::max(1u,std::thread::hardware_concurrency())));
    std::cout<<"Running "<<runCount<<" CREM collapse calibrations on "
             <<workerCount<<" worker"<<(workerCount==1?"":"s")
             <<" (per-event wall-clock budget "<<wallClockBudgetSeconds<<" s).\n";
    const auto worker=[&]() {
        while(true) {
            const int index=nextIndex.fetch_add(1);
            if(index>=runCount) break;
            const std::uint64_t trajectorySeed=
                splitMix64(masterSeed+static_cast<std::uint64_t>(index));
            CremCollapseEstimate& estimate=
                estimates[static_cast<size_t>(index)];
            estimate=estimateCremCollapse(trajectorySeed,selectedPhenomenon,
                                          wallClockBudgetSeconds);
            if(gMeasureCollapseTransit)
                measureCollapseTransit(estimate,estimate,trajectorySeed,
                                       selectedPhenomenon,
                                       wallClockBudgetSeconds);
            const int done=completed.fetch_add(1)+1;
            if(done%10==0||done==runCount) {
                std::lock_guard<std::mutex> lock(outputMutex);
                std::cout<<"CREM calibrations: "<<done<<"/"<<runCount<<'\n';
            }
        }
    };
    std::vector<std::thread> workers;
    workers.reserve(static_cast<size_t>(workerCount));
    for(int index=0;index<workerCount;++index) workers.emplace_back(worker);
    for(std::thread& thread:workers) thread.join();
    return estimates;
}
