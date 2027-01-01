#pragma once

#include <functional>

// Statistical experiment 6: annihilation of the pair in its final state.
//
// DEFAULT SINCE AUDIT 375: the pair is prepared as in experiments 1/2
// (Langer L = (l + 1/2) hbar, l = n - 1, default n = 1 -> L = hbar/2; spins
// quantized, singlet transport for p-Ps), the engine (estimateCremCollapse,
// photon cascade, action rule) runs it to its final state and returns the
// SAME rate experiments 1/2 integrate,
//     Gamma = sigma v [w + (1 - w) eps] n_QR,   sigma v = 4 pi r_e^2 c,
// with n_QR the Quigga-Rosner contact density of the final orbit (audit 361).
// Each pair decays at a time drawn from its own stream out of the survival
// the engine integrates along the cascade (piecewise-constant hazard; an s
// state above n = 1 annihilates on the way), and past the stop from
// Exp(1/Gamma) of the final state (audit 379; until then t = cascade +
// Exp(1/Gamma)); the channel is drawn with P(2 gamma) = w / (w + (1-w) eps)
// and the photons come from the generator below (audit 320).  The spin axis
// of the final state is drawn isotropically (|S| = 0 for p-Ps, hbar for
// o-Ps: the quantized states).  Output: decay-time distribution per channel,
// MLE lifetimes, their ratio, the photon summary.  The imports are those of
// section 5 of Model.md (QR density, sigma v, eps), nothing new.
//
// LEGACY (--contact-barrier, audits 314-320): everything below this point
// up to "ANNIHILATION PHOTONS" describes the old barrier-crossing mechanism,
// kept so those audits stay reproducible.
//
// Legacy: contact annihilation from near-1s starts with
// quantized spins (audits 314-317).
//
// WHAT IT IS.  The para/ortho lifetime ratio from the one place in the model
// where the two channels separate with the physical sign: the smeared Fermi
// contact term of the dipole field, which pulls parallel moments (para) in
// and pushes antiparallel ones (ortho) out at r <~ r* (audit 312b), combined
// with the model's own 2 gamma / 3 gamma selection rule read at the moment of
// contact.  Circular orbits never sample the contact term (they live at
// ~5-547 r*, audit 312c); near-radial orbits with periapsis just above r* do.
//
// THE TWO IMPORTS, named rather than hidden.
//   (1) Annihilation at the first entry into r <= r* (terminalSeparation).
//       The model has no annihilation rate of its own; this rule gives it an
//       event.
//   (2) The Ore-Powell suppression of the 3 gamma channel,
//       eps = 4 (pi^2 - 9) alpha / (9 pi) = 1/1113.9, a QED number.
// Everything else is the model: the orbit, the contact force, the moments at
// the instant of contact and the 2 gamma weight w = (|mu1+mu2|/2 mu)^2, whose
// complement is the net-spin (3 gamma) weight exactly (README, 2g/3g section).
//
// CONFIGURATION, fixed by the experiment and restored afterwards:
//   * quantized spins (cos = +-1), so ortho carries w = 0 EXACTLY at contact
//     -- an exact symmetry, not a fit (audit 317: 7 of 7 entries, w = 0.0000).
//     CREM_CONTACT_FREE_SPINS=1 keeps the free (conditioned) draw instead;
//   * conservative dynamics (radiation reaction disabled): a 1s state does not
//     radiate, and with reaction on the near-radial orbits collapse
//     classically within a fraction of an orbit (audit 301g), drowning the
//     contact mechanism;
//   * the near-1s start: Bohr level n (--level), L = J0 times circular
//     (--contact-j0, default 0.07: Kepler periapsis just above r*).
//
// WHAT THE TIMES MEAN.  Rule (1) annihilates on every entry, so absolute
// times are femtoseconds and carry no physical meaning; the observable is the
// RATIO tau_ortho / tau_para.  Per channel the estimate is
//   tau = 1 / ( nu * < w + (1 - w) eps > ),   nu = entries / exposure,
// i.e. the contact entry rate times the mean annihilation probability per
// entry; the trajectory stops at the first entry, so the weight at later
// entries is assumed equal to the first.
//
// MEASURED (audit 317, J0 = 0.07, 30 pairs): quantized, tau_o/tau_p ~ 2.1e4
// = 19.2 (contact geometry) x 1114 (selection rule); the real ratio is 1135.
// The geometric factor has no quantum counterpart -- |psi(0)|^2 does not
// depend on spin at leading order -- and is a classical overstatement: r* is
// exactly the radius at which the dipole energy equals the Coulomb energy.
// Free spins give ~7.5.  Read the output with both facts in mind.
//
// ANNIHILATION PHOTONS (audit 320).  Each contact entry also produces its
// final state, in the pair's rest frame, energies in units of W/2:
//   * the channel is drawn with P(2 gamma) = w / (w + (1-w) eps), the same
//     two rates the lifetime estimate adds;
//   * 2 gamma: back to back along an ISOTROPIC axis, x = 1 each -- a J = 0
//     state singles out no direction;
//   * 3 gamma: energies from the joint Ore-Powell density; the decay-plane
//     normal n is tied to the net spin S = mu1/g1 + mu2/g2 at the instant of
//     contact.  Under quantization ortho carries |S| = hbar along S-hat, the
//     model's version of the m = +1 state about S-hat, and tree-level QED
//     (audit 320a, computed from the six diagrams, the spin sum reproducing
//     Ore-Powell to 1e-15) gives for m = +-1
//         dN/dcos(theta_n) ~ 1 - cos^2(theta_n)/3,   theta_n = angle(n, S),
//     POINTWISE on the Dalitz plane (normal-to-in-plane ratio exactly 2), so
//     the plane orientation is independent of the energies.  This law is the
//     third import.  NOT carried: the orientation of the photon triangle
//     inside its plane, which QED correlates with the in-plane part of S
//     (anisotropy up to ~1); it is drawn uniformly here.  The law is even in
//     cos(theta_n), so the CPT-odd correlation S.(k1 x k2) averages to zero,
//     as in QED.

#include "configuration_panel.hpp"
#include "crem_collapse.hpp"
#include "crem_trajectory.hpp"
#include "physical_constants.hpp"
#include "sampling_utilities.hpp"
#include "simulation_interface.hpp"
#include "vector3.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <thread>
#include <vector>

// Default near-1s start of experiment 6 (audit 316: the separation is
// present at J0 = 0.07 and absent at 0.08).
inline double gContactInitialAngularMomentum = 0.07;
// Observation window in orbits; a trajectory without contact entry inside it
// is right-censored and contributes its full window to the exposure.
inline double gContactOrbitWindow = 40.0;
// --contact-barrier: the legacy barrier-crossing mechanism (audits 314-320)
// instead of the final-state QR rate (audit 375).
inline bool gContactBarrierMechanism = false;
// Audit 1432: experiment 7 (the barrier mechanism as its own experiment).  The barrier is the Dirac-jitter scale
// r* = |g| hbar/(4 m c) of the pair's lighter particle (1023: (g/2) hbar/(2 m c)); for e+e- the very expression of
// comptonBarrierRadius (193.30 fm), so positronium is unchanged bit for bit.  No species constant: mass and g only.
// CREM_CONTACT_BARRIER_ELECTRON=1 restores the electron's 193.30 fm for every pair (audits 314-1431).
inline double contactBarrierRadius() {
    static const bool electron=std::getenv("CREM_CONTACT_BARRIER_ELECTRON")!=nullptr;
    if(electron) return comptonBarrierRadius;
    const bool firstLight=firstMass<=secondMass;
    const double m=firstLight?firstMass:secondMass, g=std::abs(firstLight?firstGFactor:secondGFactor);
    return g*hbar/(4.0*m*speedOfLight);
}

// orePowellSuppression() and contactTwoPhotonWeight() live in
// crem_trajectory.hpp since audit 342 (shared with the cascade's
// annihilation-rate estimator).

struct ContactAnnihilationPhotons {
    int count=0;                    // 2 or 3; 0 when there was no contact
                                    // or the pair went to e+ e- (leptonPair)
    bool leptonPair=false;          // audit 1387: triplet -> e+ e- (import 28, mu+ mu-)
    int leptonFlavour=0;            // audit 1428: 0 e, 1 mu, 2 tau (drawn only if several open)
    Vec3 direction[3];              // unit momenta
    double fraction[3]={0.0,0.0,0.0};   // E_i / (W/2); sum = 2
    // 3 gamma only: cos of the angle between the plane normal and S-hat, and
    // the J-PET CPT observable S-hat.(k1 x k2)/|k1 x k2| with |k1|>|k2|>|k3|.
    double normalSpinCosine=0.0;
    double orderedSpinCorrelation=0.0;
};

struct ContactAnnihilationEvent {
    bool reachedContact=false;   // first entry into r <= r* inside the window
    double exposureSeconds=0.0;  // entry time, or the full window if censored
    double exposureOrbits=0.0;
    double startWeightTwoPhoton=0.0;
    double weightTwoPhoton=0.0;  // at the entry (or at the window end)
    double minimumSeparationOverBarrier=0.0;
    Vec3 spinAtContactOverHbar;  // S1 + S2 = mu1/g1 + mu2/g2, in hbar
    ContactAnnihilationPhotons photons;
    bool valid=false;
};

struct ContactAnnihilationPair {
    ContactAnnihilationEvent para;
    ContactAnnihilationEvent ortho;
};

inline Vec3 contactNetSpinOverHbar(const Vec3& first,const Vec3& second) {
    const double g1=firstGyromagneticRatioOf(), g2=secondGyromagneticRatioOf();
    return ((g1!=0.0?first*(1.0/g1):Vec3{})+(g2!=0.0?second*(1.0/g2):Vec3{}))
           *(1.0/hbar);
}

inline Vec3 contactIsotropicDirection(std::uint64_t& stream) {
    const double c=2.0*drawUniformUnit(stream)-1.0;
    const double phi=2.0*pi*drawUniformUnit(stream);
    const double s=std::sqrt(std::max(0.0,1.0-c*c));
    return Vec3{s*std::cos(phi),s*std::sin(phi),c};
}

// Any unit vector perpendicular to a unit axis.
inline Vec3 contactPerpendicular(const Vec3& axis) {
    const Vec3 trial=std::abs(axis.z)<0.9?Vec3{0.0,0.0,1.0}:Vec3{1.0,0.0,0.0};
    const Vec3 p=cross(axis,trial);
    return p*(1.0/p.norm());
}

// TRIPLET POLARIZATION OF TWO FREE SPINS (audit 588).  Born's rule (#5)
// projects the product state chi(s1) chi(s2) of the classical spin directions
// s_i = mu_i/g_i on the triplet; its Cartesian vector xi_k = <T_k|chi1 chi2>
// (T_x = (dd - uu)/sqrt2, T_y = i(uu + dd)/sqrt2, T_z = (ud + du)/sqrt2) sets
// the decay-plane law W(n) ~ |xi|^2 + |xi.n|^2 -- tree-level QED for ANY
// triplet polarization (six diagrams, complex tensor, 5e-15; diag588.txt):
// s1 = s2 is m = +1 about s (1 - c^2/3), s1 = -s2 is T0 (1 + c^2 about s).
struct ContactTripletPolarization { std::complex<double> xi[3]; bool valid=false; };
inline ContactTripletPolarization contactTripletPolarization(const Vec3& first,
        const Vec3& second) {
    ContactTripletPolarization r;
    const double g1=firstGyromagneticRatioOf(), g2=secondGyromagneticRatioOf();
    if(g1==0.0||g2==0.0) return r;
    const Vec3 a=first*(1.0/g1), b=second*(1.0/g2);
    if(!(a.norm()>0.0)||!(b.norm()>0.0)) return r;
    using C=std::complex<double>;
    const auto spinor=[](const Vec3& v,C& up,C& down) {
        const Vec3 h=v*(1.0/v.norm());
        const double theta=std::acos(std::clamp(h.z,-1.0,1.0)), phi=std::atan2(h.y,h.x);
        up=C(std::cos(0.5*theta),0.0); down=std::polar(std::sin(0.5*theta),phi);
    };
    C u1,d1,u2,d2; spinor(a,u1,d1); spinor(b,u2,d2);
    const C uu=u1*u2, dd=d1*d2, ud=u1*d2, du=d1*u2;
    const double r2=1.0/std::sqrt(2.0);
    r.xi[0]=(dd-uu)*r2;                    // <T_x|psi>
    r.xi[1]=C(0.0,-1.0)*(uu+dd)*r2;        // <T_y|psi> = -i(uu + dd)/sqrt2
    r.xi[2]=(ud+du)*r2;                    // <T_z|psi>
    r.valid=std::norm(r.xi[0])+std::norm(r.xi[1])+std::norm(r.xi[2])>1.0e-24;
    return r;
}
inline bool contactSpinAxisLaw() {
    static const bool on=std::getenv("CREM_CONTACT_SPIN_AXIS_LAW")!=nullptr;
    return on;
}

// Final state of one contact annihilation (see the header, audit 320).
// polarization (audit 588): if given and valid, the 3 gamma normal follows
// |xi|^2 + |xi.n|^2 instead of 1 - c^2/3 about S.
inline ContactAnnihilationPhotons drawContactAnnihilationPhotons(
        double weightTwoPhoton,const Vec3& spinOverHbar,std::uint64_t& stream,
        const ContactTripletPolarization* polarization=nullptr) {
    ContactAnnihilationPhotons out;
    const double eps=threePhotonRateRatio();   // audit 575: eps f_o/f_p
    // audit 1387: the e+ e- channel of import 28 (0 except mu+ mu-; then no
    // extra draw is made, so every other pair keeps its stream bit for bit)
    const double lepton=leptonPairRateRatio()/paraRateQedFactor();
    const double w=std::clamp(weightTwoPhoton,0.0,1.0);
    const double twoPhoton=w/(w+(1.0-w)*(eps+lepton));
    if(drawUniformUnit(stream)<twoPhoton) {
        const Vec3 axis=contactIsotropicDirection(stream);
        out.count=2;
        out.direction[0]=axis; out.direction[1]=-axis;
        out.fraction[0]=out.fraction[1]=1.0;
        return out;
    }
    if(lepton>0.0&&drawUniformUnit(stream)<lepton/(eps+lepton)) {
        out.leptonPair=true;   // no photons; l+ l- back to back (not tracked)
        if(leptonPairSeveralFlavours()) {   // audit 1428: one extra draw, only when several flavours are open
            const double re=leptonPairFlavourRatio(0),rm=leptonPairFlavourRatio(1),rt=leptonPairFlavourRatio(2);
            const double u=drawUniformUnit(stream)*(re+rm+rt);
            out.leptonFlavour=u<re?0:(u<re+rm?1:2);
        }
        return out;
    }
    out.count=3;
    drawOrePowellEnergyFractions(stream,out.fraction);
    const double spin=spinOverHbar.norm();
    Vec3 normal;
    if(polarization&&polarization->valid) {
        // audit 588: isotropic n, accepted with (|xi|^2 + |xi.n|^2)/(2|xi|^2)
        const auto& xi=polarization->xi;
        const double xi2=std::norm(xi[0])+std::norm(xi[1])+std::norm(xi[2]);
        do { normal=contactIsotropicDirection(stream); }
        while(drawUniformUnit(stream)*2.0*xi2>xi2+std::norm(
            xi[0]*normal.x+xi[1]*normal.y+xi[2]*normal.z));
    } else if(spin>1e-12) {
        // n about S-hat from 1 - c^2/3 (maximum 1 at c = 0) by rejection.
        const Vec3 sHat=spinOverHbar*(1.0/spin);
        double c=0.0;
        do { c=2.0*drawUniformUnit(stream)-1.0; }
        while(drawUniformUnit(stream)>1.0-c*c/3.0);
        const double phi=2.0*pi*drawUniformUnit(stream);
        const Vec3 e1=contactPerpendicular(sHat), e2=cross(sHat,e1);
        const double s=std::sqrt(std::max(0.0,1.0-c*c));
        normal=sHat*c+(e1*std::cos(phi)+e2*std::sin(phi))*s;
    } else {
        normal=contactIsotropicDirection(stream);   // no spin, no axis
    }
    // Close the triangle in the plane: k1 at a uniform angle psi, k2 turned
    // by the opening angle theta12 about n, k3 = -(k1 + k2).
    const double x1=out.fraction[0], x2=out.fraction[1], x3=out.fraction[2];
    const double c12=std::clamp((x3*x3-x1*x1-x2*x2)/(2.0*x1*x2),-1.0,1.0);
    const double s12=std::sqrt(std::max(0.0,1.0-c12*c12));
    const double psi=2.0*pi*drawUniformUnit(stream);
    const Vec3 u=contactPerpendicular(normal), v=cross(normal,u);
    const Vec3 d1=u*std::cos(psi)+v*std::sin(psi);
    const Vec3 d2=d1*c12+cross(normal,d1)*s12;
    const Vec3 k3=-(d1*x1+d2*x2);
    out.direction[0]=d1; out.direction[1]=d2; out.direction[2]=k3*(1.0/k3.norm());
    if(spin>1e-12) {
        const Vec3 sHat=spinOverHbar*(1.0/spin);
        out.normalSpinCosine=dot(normal,sHat);
        int order[3]={0,1,2};
        std::sort(order,order+3,[&](int a,int b){
            return out.fraction[a]>out.fraction[b];});
        const Vec3 n12=cross(out.direction[order[0]],out.direction[order[1]]);
        out.orderedSpinCorrelation=dot(sHat,n12)/n12.norm();
    }
    return out;
}

inline double contactOrbitalPeriod() {
    const double reducedMass=firstMass*secondMass/(firstMass+secondMass);
    const double level=static_cast<double>(std::max(1,gInitialPrincipalLevel));
    const double a=level*level*pairBohrRadius(activePair);
    return 2.0*pi*std::sqrt(a*a*a*reducedMass/pairCoulombStrength);
}

// One trajectory, one channel.  Expects the experiment's globals to be set
// (see runContactAnnihilationExperiment).
inline ContactAnnihilationEvent estimateContactAnnihilation(
        std::uint64_t seed,int phenomenon) {
    ContactAnnihilationEvent event;
    const double period=contactOrbitalPeriod();
    SimulationOptions options;
    options.collectFrames=true;
    options.frameCount=2;
    options.radiatedEnergyBookkeeping=false;
    options.observationTime=(gContactOrbitWindow+0.05)*period;
    options.terminalSeparation=contactBarrierRadius();   // import (1); pair's r* since audit 1432
    const SimulationResult run=simulate(seed,phenomenon,options);
    if(run.frames.empty()||run.outcome==SimulationOutcome::NumericalFailure)
        return event;
    const Frame& start=run.frames.front();
    // At ReachedCutoff the last frame is the interpolated crossing state.
    const Frame& last=run.frames.back();
    event.reachedContact=run.outcome==SimulationOutcome::ReachedCutoff;
    event.exposureSeconds=event.reachedContact
        ?run.elapsedTime:std::min(run.elapsedTime,gContactOrbitWindow*period);
    event.exposureOrbits=event.exposureSeconds/period;
    event.startWeightTwoPhoton=
        contactTwoPhotonWeight(start.firstDipole,start.secondDipole);
    event.weightTwoPhoton=
        contactTwoPhotonWeight(last.firstDipole,last.secondDipole);
    event.minimumSeparationOverBarrier=
        run.minimumSeparation/contactBarrierRadius();   // audit 1432
    event.spinAtContactOverHbar=
        contactNetSpinOverHbar(last.firstDipole,last.secondDipole);
    if(event.reachedContact) {
        std::uint64_t stream=splitMix64(seed^0xa77a1e5u)
            +static_cast<std::uint64_t>(phenomenon);
        // Audit 588: spins not parallel (free spins) -> the Born triplet
        // polarization of the two spins; parallel (quantized o-Ps, m = +1)
        // keeps the law about S bit for bit.
        const double g1=firstGyromagneticRatioOf(), g2=secondGyromagneticRatioOf();
        const Vec3 s1=g1!=0.0?last.firstDipole*(1.0/g1):Vec3{};
        const Vec3 s2=g2!=0.0?last.secondDipole*(1.0/g2):Vec3{};
        const double n1=s1.norm(), n2=s2.norm();
        // collinear spins: parallel = m = +1 (law about S), antiparallel =
        // the model's singlet; only non-collinear spins get the Born xi
        const bool collinear=n1>0.0&&n2>0.0
            &&cross(s1,s2).norm()<=1.0e-12*n1*n2;
        const ContactTripletPolarization polarization=
            (n1>0.0&&n2>0.0&&!collinear&&!contactSpinAxisLaw())
                ?contactTripletPolarization(last.firstDipole,last.secondDipole)
                :ContactTripletPolarization{};
        event.photons=drawContactAnnihilationPhotons(
            event.weightTwoPhoton,event.spinAtContactOverHbar,stream,
            polarization.valid?&polarization:nullptr);
    }
    event.valid=std::isfinite(event.exposureSeconds)
        &&event.exposureSeconds>0.0;
    return event;
}

// Paired ensemble: trajectory i uses splitMix64(masterSeed + i) in BOTH
// channels, as runCremCollapseExperiment does.  Sets and restores the
// experiment's configuration around the run.
inline std::vector<ContactAnnihilationPair> runContactAnnihilationExperiment(
        std::uint64_t masterSeed,int runCount) {
    const bool savedQuantization=gSpinQuantization;
    const ChargeRadiationReactionModel savedReaction=gRadiationReactionModel;
    const double savedFraction=gInitialAngularMomentumFraction;
    gSpinQuantization=std::getenv("CREM_CONTACT_FREE_SPINS")==nullptr;
    gRadiationReactionModel=ChargeRadiationReactionModel::disabled;
    gInitialAngularMomentumFraction=gContactInitialAngularMomentum;

    std::vector<ContactAnnihilationPair> pairs(
        static_cast<size_t>(std::max(0,runCount)));
    std::atomic<int> nextIndex{0};
    std::atomic<int> completed{0};
    std::mutex outputMutex;
    const int workerCount=std::max(1,std::min(runCount,
        static_cast<int>(std::max(1u,std::thread::hardware_concurrency()))));
    std::cout<<"Running "<<runCount<<" paired contact-annihilation trajectories"
             <<" on "<<workerCount<<" worker"<<(workerCount==1?"":"s")
             <<" (J0 = "<<gContactInitialAngularMomentum<<", window "
             <<gContactOrbitWindow<<" orbits, spins "
             <<(gSpinQuantization?"quantized":"free")<<").\n"
             <<"  Radiation reaction is DISABLED for this experiment"
               " (conservative dynamics, whatever the header above says).\n";
    const auto worker=[&]() {
        while(true) {
            const int index=nextIndex.fetch_add(1);
            if(index>=runCount) break;
            const std::uint64_t trajectorySeed=
                splitMix64(masterSeed+static_cast<std::uint64_t>(index));
            ContactAnnihilationPair& pair=pairs[static_cast<size_t>(index)];
            pair.para=estimateContactAnnihilation(trajectorySeed,1);
            pair.ortho=estimateContactAnnihilation(trajectorySeed,2);
            const int done=completed.fetch_add(1)+1;
            if(done%5==0||done==runCount) {
                std::lock_guard<std::mutex> lock(outputMutex);
                std::cout<<"contact pairs: "<<done<<"/"<<runCount<<'\n';
            }
        }
    };
    std::vector<std::thread> workers;
    workers.reserve(static_cast<size_t>(workerCount));
    for(int index=0;index<workerCount;++index) workers.emplace_back(worker);
    for(std::thread& thread:workers) thread.join();

    gSpinQuantization=savedQuantization;
    gRadiationReactionModel=savedReaction;
    gInitialAngularMomentumFraction=savedFraction;
    return pairs;
}

struct ContactChannelSummary {
    int trajectories=0;
    int entries=0;
    double exposureOrbits=0.0;
    double entryRatePerOrbit=0.0;
    double meanWeightAtEntry=0.0;
    double meanAnnihilationProbability=0.0;   // < w + (1-w) eps >
    double lifetimeOrbits=0.0;                 // 1 / (nu < p >)
};

inline ContactChannelSummary summarizeContactChannel(
        const std::vector<ContactAnnihilationPair>& pairs,bool para) {
    ContactChannelSummary summary;
    // audit 1387: + the e+ e- channel of import 28 (LO, 0 except mu+ mu-)
    const double eps=orePowellSuppression()+leptonPairRateRatio();
    double weightSum=0.0,probabilitySum=0.0;
    for(const ContactAnnihilationPair& pair:pairs) {
        const ContactAnnihilationEvent& e=para?pair.para:pair.ortho;
        if(!e.valid) continue;
        ++summary.trajectories;
        summary.exposureOrbits+=e.exposureOrbits;
        if(e.reachedContact) {
            ++summary.entries;
            weightSum+=e.weightTwoPhoton;
            probabilitySum+=e.weightTwoPhoton+(1.0-e.weightTwoPhoton)*eps;
        }
    }
    if(summary.exposureOrbits>0.0)
        summary.entryRatePerOrbit=summary.entries/summary.exposureOrbits;
    if(summary.entries>0) {
        summary.meanWeightAtEntry=weightSum/summary.entries;
        summary.meanAnnihilationProbability=probabilitySum/summary.entries;
        summary.lifetimeOrbits=1.0/(summary.entryRatePerOrbit
            *summary.meanAnnihilationProbability);
    }
    return summary;
}

struct ContactPhotonClosure { double momentum=0.0, energy=0.0; };

inline ContactPhotonClosure contactPhotonClosure(const ContactAnnihilationPhotons& p) {
    Vec3 total; double energy=0.0;
    for(int i=0;i<p.count;++i) { total+=p.direction[i]*p.fraction[i]; energy+=p.fraction[i]; }
    return {total.norm()/2.0,std::abs(energy-2.0)/2.0};   // relative to W/c, W
}

// Per-channel photon report, plus a self-test of the 3 gamma generator on a
// fixed spin axis where the expectations are exact: <P2(cos theta_n)> =
// -1/20 for 1 - c^2/3, <S.(k1 x k2)> = 0, <x> = 2/3.
inline void reportContactAnnihilationPhotons(
        const std::vector<ContactAnnihilationPair>& pairs,std::uint64_t masterSeed) {
    std::cout<<"\n  Annihilation photons (rest frame; 2 gamma axis isotropic;"
               " 3 gamma plane normal ~ 1 - cos^2/3 about S at contact, audit 320)\n";
    for(int channel=0;channel<2;++channel) {
        int two=0,three=0,lepton=0,leptonMu=0,leptonTau=0; double worstP=0.0,worstE=0.0,spin=0.0,p2=0.0,cpt=0.0;
        for(const ContactAnnihilationPair& pair:pairs) {
            const ContactAnnihilationEvent& e=channel==0?pair.para:pair.ortho;
            if(!e.valid||!e.reachedContact) continue;
            if(e.photons.leptonPair) {   // audit 1387; 1428: flavours
                ++lepton; if(e.photons.leptonFlavour==1) ++leptonMu; if(e.photons.leptonFlavour==2) ++leptonTau; continue; }
            const ContactPhotonClosure c=contactPhotonClosure(e.photons);
            worstP=std::max(worstP,c.momentum); worstE=std::max(worstE,c.energy);
            spin+=e.spinAtContactOverHbar.norm();
            if(e.photons.count==2) ++two;
            if(e.photons.count==3) {
                ++three;
                const double x=e.photons.normalSpinCosine;
                p2+=0.5*(3.0*x*x-1.0); cpt+=e.photons.orderedSpinCorrelation;
            }
        }
        std::cout<<"  "<<(channel==0?"para ":"ortho")<<": 2 gamma "<<two
                 <<", 3 gamma "<<three<<", <|S1+S2|>/hbar at contact "
                 <<(two+three>0?spin/(two+three):0.0);
        if(lepton>0&&!leptonPairSeveralFlavours()) std::cout<<", e+ e- "<<lepton<<" (import 28)";
        if(lepton>0&&leptonPairSeveralFlavours()) {   // audit 1428
            std::cout<<", e+ e- "<<lepton-leptonMu-leptonTau<<", mu+ mu- "<<leptonMu;
            if(leptonPairFlavourRatio(2)>0.0) std::cout<<", tau+ tau- "<<leptonTau;
            std::cout<<" (import 28)"; }
        if(three>0)
            std::cout<<", <P2(n.S)> "<<p2/three<<" (QED -0.05), <S.(k1 x k2)> "
                     <<cpt/three<<" (QED 0)";
        std::cout<<"\n         max |sum k|c/W "<<worstP<<", max |sum E - W|/W "<<worstE<<'\n';
    }
    std::uint64_t stream=splitMix64(masterSeed^0x5e1f7e57u);
    const int draws=200000;
    double p2=0.0,cpt=0.0,x=0.0,worst=0.0;
    int used=0,skipped=0;   // audit 1387: e+ e- draws (import 28, mu+ mu-) carry no photons -- skipped
    for(int i=0;i<draws;++i) {
        const ContactAnnihilationPhotons p=
            drawContactAnnihilationPhotons(0.0,Vec3{0.0,0.0,1.0},stream);
        if(p.leptonPair) { ++skipped; continue; }
        ++used;
        const double c=p.normalSpinCosine;
        p2+=0.5*(3.0*c*c-1.0); cpt+=p.orderedSpinCorrelation; x+=p.fraction[0];
        worst=std::max(worst,contactPhotonClosure(p).momentum);
    }
    const double n=used>0?static_cast<double>(used):1.0;
    std::cout<<"  generator self-test ("<<draws<<" draws, S = z): <P2> "<<p2/n
             <<" (exact -0.05, sd 0.001), <S.(k1 x k2)> "<<cpt/n
             <<" (0), <x1> "<<x/n<<" (2/3), max |sum k|c/W "<<worst;
    if(skipped>0) std::cout<<" [over "<<used<<" three-photon draws; "<<skipped
        <<(leptonPairSeveralFlavours()?" lepton-pair draws skipped, import 28]":" e+ e- draws skipped, import 28]");   // 1428
    std::cout<<'\n';
}

inline int reportFinalStateAnnihilationExperiment(std::uint64_t masterSeed,
        int runCount,double wallClockBudgetSeconds);

inline int reportContactAnnihilationExperiment(std::uint64_t masterSeed,
                                               int runCount,
                                               double wallClockBudgetSeconds=90.0) {
    if(!gContactBarrierMechanism)
        return reportFinalStateAnnihilationExperiment(masterSeed,runCount,
                                                      wallClockBudgetSeconds);
    const std::vector<ContactAnnihilationPair> pairs=
        runContactAnnihilationExperiment(masterSeed,runCount);
    const ContactChannelSummary para=summarizeContactChannel(pairs,true);
    const ContactChannelSummary ortho=summarizeContactChannel(pairs,false);
    const double period=contactOrbitalPeriod();
    const double eps=orePowellSuppression();
    std::cout<<std::setprecision(6)
             <<"\nContact barrier annihilation (statistical experiment 7; --phenomenon 6 --contact-barrier is an alias)\n"
             <<"  imports: annihilation at first entry into r <= r* = "
             <<contactBarrierRadius()<<" m; 3 gamma suppression eps = "   // audit 1432
             <<eps<<" = 1/"<<1.0/eps<<" (Ore-Powell)\n"
             <<"  absolute times are NOT physical (every entry annihilates);"
                " read the ratio\n\n";
    const auto line=[&](const char* name,const ContactChannelSummary& s) {
        std::cout<<"  "<<name<<": contact entries "<<s.entries<<"/"
                 <<s.trajectories<<", entry rate "<<s.entryRatePerOrbit
                 <<" /orbit, <w_2gamma> at entry "<<s.meanWeightAtEntry
                 <<", <w+(1-w)eps> "<<s.meanAnnihilationProbability;
        if(s.lifetimeOrbits>0.0)
            std::cout<<", tau = "<<s.lifetimeOrbits<<" orbits = "
                     <<s.lifetimeOrbits*period<<" s";
        std::cout<<'\n';
    };
    line("para ",para);
    line("ortho",ortho);
    if(para.lifetimeOrbits>0.0&&ortho.entries>0) {
        const double geometric=para.entryRatePerOrbit/ortho.entryRatePerOrbit;
        const double ratio=ortho.lifetimeOrbits/para.lifetimeOrbits;
        // Poisson counting error on the two entry numbers only.
        const double relative=std::sqrt(1.0/para.entries+1.0/ortho.entries);
        std::cout<<"\n  tau_ortho/tau_para = "<<ratio<<"  (+/- "
                 <<100.0*relative<<"% from entry counts)\n"
                 <<"    contact geometry alone: "<<geometric
                 <<"  (no quantum counterpart: |psi(0)|^2 is spin-independent"
                    " at leading order)\n"
                 <<"    selection rule alone:   "
                 <<para.meanAnnihilationProbability
                    /ortho.meanAnnihilationProbability
                 <<"  (eps is LO QED THEORY, 1/1113.9; the measured\n"
                    "                            lifetimes put the full rate"
                    " ratio at 1135.0, 1.9% higher)\n"
                 <<"    measured:               1135.0 (142.04 ns, Vallery et al."
                    " PRL 90, 203402 (2003) /\n"
                    "                            125.14 ps, Al-Ramadhan & Gidley"
                    " PRL 72, 1632 (1994))\n"
                 <<"    model's own prediction is the geometry factor;"
                    " experiment requires it to be ~1\n";
    } else if(ortho.entries==0&&ortho.exposureOrbits>0.0) {
        std::cout<<"\n  ortho never reached contact in "<<ortho.exposureOrbits
                 <<" orbits of exposure; tau_ortho/tau_para is only bounded"
                    " from below\n";
    }
    reportContactAnnihilationPhotons(pairs,masterSeed);
    return 0;
}

// ---------------------------------------------------------------------------
// Final-state annihilation (default since audit 375; see the header).

struct FinalStateDecay {
    bool valid=false;
    double cascadeSeconds=0.0;     // preparation -> final state
    double rate=0.0;               // Gamma at the final state, 1/s
    double weightTwoPhoton=0.0;    // w at the final state
    double contactDensity=0.0;     // n_QR at the final state, 1/m^3
    double terminalLOverHbar=0.0;
    double survivalAtStop=1.0;     // exp(-int Gamma dt) over the cascade
    double decaySeconds=0.0;       // drawn from the engine's survival
    bool duringCascade=false;      // decayed before the final state
    Vec3 spinOverHbar;
    ContactAnnihilationPhotons photons;
};

struct FinalStatePair { FinalStateDecay para, ortho; };

// Plots of experiment 6 (audit 391), set by the program that has ROOT; this
// module stays free of it.  Called with the pairs after the text report.
inline std::function<int(const std::vector<FinalStatePair>&)> gFinalStatePlots;

// Audit 379: a decay time from the survival the engine integrates along the
// cascade -- piecewise-constant hazard {start, end, Gamma} -- and past the
// stop from the final state's Gamma: the time at which the cumulative hazard
// reaches -ln u.
inline double drawDecayFromHazard(
        const std::vector<std::array<double,3>>& segments,double stopSeconds,
        double finalRate,double u,bool& duringCascade) {
    const double target=-std::log(u);
    double accumulated=0.0;
    duringCascade=false;
    for(const auto& segment: segments) {
        const double hazard=segment[2]*(segment[1]-segment[0]);
        if(segment[2]>0.0&&accumulated+hazard>=target) {
            duringCascade=true;
            return segment[0]+(target-accumulated)/segment[2];
        }
        accumulated+=std::max(0.0,hazard);
    }
    return finalRate>0.0?stopSeconds+(target-accumulated)/finalRate
                        :std::numeric_limits<double>::infinity();
}

// The decay of one trajectory from its finished estimate: time from the
// engine's survival, final-state spins and annihilation photons (audits 375,
// 379).  Split out in audit 390 so experiments 1/2 draw the same event from
// their own estimates; experiment 6 calls it unchanged.
inline FinalStateDecay finalStateDecayFromEstimate(const CremCollapseEstimate& r,
                                                   std::uint64_t seed,
                                                   int phenomenon) {
    FinalStateDecay out;
    if(r.stopCause==CollapseStopCause::None||!std::isfinite(r.lifetimeSeconds)
       ||!(r.annihilationRateAtStop>0.0)) return out;
    out.cascadeSeconds=r.lifetimeSeconds;
    out.rate=r.annihilationRateAtStop;
    out.weightTwoPhoton=r.annihilationTwoPhotonWeightAtStop;
    out.contactDensity=r.annihilationContactDensityAtStop;
    out.terminalLOverHbar=r.terminalAngularMomentum;
    out.survivalAtStop=r.annihilationSurvivalAtStop;
    std::uint64_t stream=splitMix64(seed^0xdeca7f1au)
        +static_cast<std::uint64_t>(phenomenon);
    double u=drawUniformUnit(stream);
    while(!(u>0.0)) u=drawUniformUnit(stream);
    out.decaySeconds=drawDecayFromHazard(r.annihilationHazardSegments,
        out.cascadeSeconds,out.rate,u,out.duringCascade);
    // Quantized final states: singlet |S| = 0, triplet m = +-1 |S| = hbar,
    // along an axis the isotropic preparation leaves uniform.
    out.spinOverHbar=phenomenon==1?Vec3{}:contactIsotropicDirection(stream);
    // Audit 588: free spins at the stop (not parallel, w < 1) -> the 3 gamma
    // plane follows the Born triplet polarization of the two spins; the
    // quantized states (parallel spins, or w = 1 with no 3 gamma) keep the
    // law above bit for bit.
    ContactTripletPolarization polarization;
    {
        const double g1=firstGyromagneticRatioOf(), g2=secondGyromagneticRatioOf();
        const Vec3 s1=g1!=0.0?r.firstDipoleAtStop*(1.0/g1):Vec3{};
        const Vec3 s2=g2!=0.0?r.secondDipoleAtStop*(1.0/g2):Vec3{};
        const double n1=s1.norm(), n2=s2.norm();
        const bool collinear=n1>0.0&&n2>0.0
            &&cross(s1,s2).norm()<=1.0e-12*n1*n2;
        const bool parallel=collinear&&dot(s1,s2)>0.0;
        if(n1>0.0&&n2>0.0&&!collinear&&out.weightTwoPhoton<1.0
           &&!contactSpinAxisLaw())
            polarization=contactTripletPolarization(r.firstDipoleAtStop,
                                                    r.secondDipoleAtStop);
        // the reported n.S then refers to the model's own net spin; and a
        // triplet in the para channel (free spins, w < 1, parallel spins)
        // gets its own spin axis instead of S = 0 (isotropic normal)
        if(polarization.valid
           ||(parallel&&out.weightTwoPhoton<1.0&&!(out.spinOverHbar.norm()>0.0)
              &&!contactSpinAxisLaw()))
            out.spinOverHbar=contactNetSpinOverHbar(r.firstDipoleAtStop,
                                                    r.secondDipoleAtStop);
    }
    out.photons=drawContactAnnihilationPhotons(out.weightTwoPhoton,
                                               out.spinOverHbar,stream,
                                               polarization.valid?&polarization:nullptr);
    out.valid=std::isfinite(out.decaySeconds)&&out.decaySeconds>0.0;
    return out;
}

inline FinalStateDecay estimateFinalStateDecay(std::uint64_t seed,int phenomenon,
                                               double wallClockBudgetSeconds) {
    const CremCollapseEstimate r=estimateCremCollapse(seed,phenomenon,
        wallClockBudgetSeconds,ChargeRadiationReactionModel::stochasticElectricDipole);
    return finalStateDecayFromEstimate(r,seed,phenomenon);
}

// Kolmogorov-Smirnov distance of a sample against Exp(tau) and its
// asymptotic p value (tau estimated from the same sample: the p value is
// conservative, Lilliefors).
struct ExponentialFitCheck { double d=0.0, p=1.0; };

inline ExponentialFitCheck exponentialKolmogorovSmirnov(std::vector<double> t,
                                                       double tau) {
    ExponentialFitCheck out;
    if(t.empty()||!(tau>0.0)) return out;
    std::sort(t.begin(),t.end());
    const double n=static_cast<double>(t.size());
    for(size_t i=0;i<t.size();++i) {
        const double f=1.0-std::exp(-t[i]/tau);
        out.d=std::max(out.d,std::max(f-i/n,(i+1)/n-f));
    }
    const double lambda=(std::sqrt(n)+0.12+0.11/std::sqrt(n))*out.d;
    double p=0.0;
    for(int k=1;k<=100;++k)
        p+=2.0*((k%2)?1.0:-1.0)*std::exp(-2.0*k*k*lambda*lambda);
    out.p=std::clamp(p,0.0,1.0);
    return out;
}

inline int reportFinalStateAnnihilationExperiment(std::uint64_t masterSeed,
        int runCount,double wallClockBudgetSeconds) {
    const bool savedQuantization=gSpinQuantization;
    const double savedFraction=gInitialAngularMomentumFraction;
    const bool freeSpins=std::getenv("CREM_CONTACT_FREE_SPINS")!=nullptr;
    gSpinQuantization=!freeSpins;
    const int level=std::max(1,gInitialPrincipalLevel);
    if(!(gInitialAngularMomentumFraction>0.0))
        gInitialAngularMomentumFraction=(level-0.5)/static_cast<double>(level);
    if(level>=2) wallClockBudgetSeconds=std::max(wallClockBudgetSeconds,1200.0);

    std::vector<FinalStatePair> pairs(static_cast<size_t>(std::max(0,runCount)));
    std::atomic<int> nextIndex{0}, completed{0};
    std::mutex outputMutex;
    const int workerCount=std::max(1,std::min(runCount,
        static_cast<int>(std::max(1u,std::thread::hardware_concurrency()))));
    std::cout<<"Running "<<runCount<<" paired final-state annihilations on "
             <<workerCount<<" worker"<<(workerCount==1?"":"s")<<" (n = "<<level
             <<", L = "<<gInitialAngularMomentumFraction*level
             <<" hbar, spins "<<(gSpinQuantization?"quantized":"free")
             <<", photon cascade with the action rule; audit 375).\n"
             <<"  --contact-barrier restores the legacy barrier-crossing"
               " mechanism (audits 314-320).\n";
    const auto worker=[&]() {
        while(true) {
            const int index=nextIndex.fetch_add(1);
            if(index>=runCount) break;
            const std::uint64_t seed=
                splitMix64(masterSeed+static_cast<std::uint64_t>(index));
            FinalStatePair& pair=pairs[static_cast<size_t>(index)];
            pair.para=estimateFinalStateDecay(seed,1,wallClockBudgetSeconds);
            // CREM_EXP6_PARA_ONLY (audit 381, measurement): skip the ortho
            // trajectory, e.g. from a long-lived s state where o-Ps would
            // have to be integrated to its photon (~600 ns at 3s).
            static const bool paraOnly=
                std::getenv("CREM_EXP6_PARA_ONLY")!=nullptr;
            if(!paraOnly)
                pair.ortho=estimateFinalStateDecay(seed,2,wallClockBudgetSeconds);
            const int done=completed.fetch_add(1)+1;
            if(done%50==0||done==runCount) {
                std::lock_guard<std::mutex> lock(outputMutex);
                std::cout<<"final-state pairs: "<<done<<"/"<<runCount<<'\n';
            }
        }
    };
    std::vector<std::thread> workers;
    for(int i=0;i<workerCount;++i) workers.emplace_back(worker);
    for(std::thread& thread:workers) thread.join();
    gSpinQuantization=savedQuantization;
    gInitialAngularMomentumFraction=savedFraction;

    const double eps=orePowellSuppression();
    std::cout<<std::setprecision(6)
             <<"\nFinal-state annihilation (statistical experiment 6, audit 375)\n"
             <<"  Gamma = sigma v [w + (1-w) eps] n_QR at the final state"
               " (the rate of experiments 1/2); t from the engine's survival along the cascade, then Exp(1/Gamma) (audit 379);\n"
             <<"  imports: n_QR (Quigga-Rosner), sigma v = 4 pi r_e^2 c,"
               " eps = 1/"<<1.0/eps<<" (Ore-Powell, LO QED)"
             <<(qedHigherOrder()?"; both rates to order alpha^2 (audit 575): p-Ps x ":"")
             <<(qedHigherOrder()?std::to_string(paraRateQedFactor()):std::string())
             <<(qedHigherOrder()?", o-Ps x ":"")
             <<(qedHigherOrder()?std::to_string(orthoRateQedFactor()):std::string())<<"\n\n";
    const double measured[2]={125.142e-12,142.037e-9};
    const char* reference[2]={"Al-Ramadhan & Gidley, PRL 72, 1632 (1994)",
                              "Vallery et al., PRL 90, 203402 (2003)"};
    double tauMle[2]={0.0,0.0}; int counts[2]={0,0};
    for(int channel=0;channel<2;++channel) {
        std::vector<double> times;
        double sum=0.0,sumSq=0.0,rateSum=0.0,inverseRateSum=0.0,wSum=0.0,
               lSum=0.0,cascadeSum=0.0,survivalSum=0.0;
        int failed=0,inCascade=0;
        for(const FinalStatePair& pair:pairs) {
            const FinalStateDecay& e=channel==0?pair.para:pair.ortho;
            if(!e.valid) { ++failed; continue; }
            times.push_back(e.decaySeconds);
            sum+=e.decaySeconds; sumSq+=e.decaySeconds*e.decaySeconds;
            rateSum+=e.rate; inverseRateSum+=1.0/e.rate; wSum+=e.weightTwoPhoton;
            lSum+=e.terminalLOverHbar; cascadeSum+=e.cascadeSeconds;
            survivalSum+=e.survivalAtStop;
            inCascade+=e.duringCascade?1:0;
        }
        const int n=static_cast<int>(times.size());
        counts[channel]=n;
        const char* name=channel==0?"para ":"ortho";
        if(n==0) { std::cout<<"  "<<name<<": no valid decay ("<<failed<<" failed)\n"; continue; }
        const double mean=sum/n;
        tauMle[channel]=mean;
        const double variance=n>1?(sumSq-n*mean*mean)/(n-1):0.0;
        const double cv=mean>0.0?std::sqrt(std::max(0.0,variance))/mean:0.0;
        std::vector<double> sorted=times; std::sort(sorted.begin(),sorted.end());
        const double median=n%2?sorted[n/2]:0.5*(sorted[n/2-1]+sorted[n/2]);
        const ExponentialFitCheck ks=exponentialKolmogorovSmirnov(times,mean);
        const double unit=channel==0?1e-12:1e-9;
        const char* unitName=channel==0?" ps":" ns";
        std::cout<<"  "<<name<<": "<<n<<" decays ("<<failed<<" failed); final"
                 <<" state <L>/hbar "<<lSum/n<<", <w> "<<wSum/n<<", <cascade> "
                 <<cascadeSum/n/unit<<unitName<<", <survival of the cascade> "
                 <<survivalSum/n<<", decayed during the cascade "<<inCascade
                 <<"/"<<n<<"\n"
                 <<"         engine 1/Gamma "<<inverseRateSum/n/unit<<unitName
                 <<" (1/<Gamma> "<<n/rateSum/unit<<unitName<<")\n"
                 <<"         tau (MLE = mean t) "<<mean/unit<<" +/- "
                 <<mean/std::sqrt(static_cast<double>(n))/unit<<unitName
                 <<", median/ln2 "<<median/std::log(2.0)/unit<<unitName
                 <<", sd/mean "<<cv<<" (exponential: 1)\n"
                 <<"         KS vs Exp(tau): D = "<<ks.d<<", p = "<<ks.p
                 <<" (conservative, tau fitted)\n"
                 <<"         measured "<<measured[channel]/unit<<unitName<<" ("
                 <<reference[channel]<<"), ratio "<<mean/measured[channel]<<"\n";
        // Decay-time distribution in units of tau, observed vs N(e^-a - e^-b).
        std::cout<<"         t/tau bins: ";
        const double edges[]={0.0,0.5,1.0,1.5,2.0,3.0,4.0,
                              std::numeric_limits<double>::infinity()};
        for(int b=0;b<7;++b) {
            int observed=0;
            for(double t:times) if(t/mean>=edges[b]&&t/mean<edges[b+1]) ++observed;
            const double expected=n*(std::exp(-edges[b])
                -(std::isfinite(edges[b+1])?std::exp(-edges[b+1]):0.0));
            std::cout<<"["<<edges[b]<<","<<(std::isfinite(edges[b+1])?
                std::to_string(edges[b+1]).substr(0,3):std::string("inf"))
                     <<") "<<observed<<"/"<<std::setprecision(4)<<expected
                     <<std::setprecision(6)<<(b<6?"  ":"\n");
        }
    }
    if(tauMle[0]>0.0&&tauMle[1]>0.0) {
        const double ratio=tauMle[1]/tauMle[0];
        const double relative=std::sqrt(1.0/counts[0]+1.0/counts[1]);
        std::cout<<"\n  tau_ortho/tau_para = "<<ratio<<" +/- "<<100.0*relative
                 <<"%  (selection rule 1/eps = "<<1.0/eps<<"; measured 1135.0 from"
                   " the two lifetimes above)\n";
    }
    // Photons through the reporter of audit 320.
    std::vector<ContactAnnihilationPair> photonPairs(pairs.size());
    for(size_t i=0;i<pairs.size();++i) {
        const FinalStateDecay* source[2]={&pairs[i].para,&pairs[i].ortho};
        ContactAnnihilationEvent* target[2]={&photonPairs[i].para,&photonPairs[i].ortho};
        for(int c=0;c<2;++c) {
            target[c]->valid=source[c]->valid;
            target[c]->reachedContact=source[c]->valid;
            target[c]->exposureSeconds=source[c]->decaySeconds;
            target[c]->weightTwoPhoton=source[c]->weightTwoPhoton;
            target[c]->spinAtContactOverHbar=source[c]->spinOverHbar;
            target[c]->photons=source[c]->photons;
        }
    }
    reportContactAnnihilationPhotons(photonPairs,masterSeed);
    if(gFinalStatePlots) return gFinalStatePlots(pairs);
    return 0;
}
