#pragma once

// CAPTURE OBSERVABLES OF EXPERIMENT 5 (audit 393, stage (d) of the
// distribution redesign; README, "Przebudowa rozkładów").
//
// Experiment 5 collides free e+ e- and classifies the outcome; a capture is
// the classical counterpart of radiative recombination, e+ + e- -> Ps + photon.
// No laboratory measures that process for free e+ on free e-, so the panels
// here are compared with THEORY, labelled as such:
//   * Kramers' semiclassical radiative-recombination cross section,
//         sigma_n = (32 pi / 3 sqrt 3) alpha^3 a^2 eta^4 / (n (eta^2 + n^2)),
//         eta^2 = Ry/E (Sommerfeld parameter),
//     as quoted by Kotelnikov & Milstein, Phys. Scr. (2019),
//     doi:10.1088/1402-4896/ab060a, Eq. (23) (Kramers 1923); below the exact
//     (Stobbe) result by 20 % at n = 1, 12 % at n = 2, 7.5 % at n = 4.  For
//     a pair the Bohr radius and Rydberg are those of the reduced mass
//     (a_Ps = 2 a_0, Ry_Ps = 6.8 eV): the radiating dipole is e r_rel, as in
//     the model.
//   * the statistical spin weights of the formed state, singlet : triplet =
//     1 : 3, against the model's para/ortho classification.
//
// Cross section from a Gaussian beam.  The transverse offset is
// (b_y, b_z) ~ N_2(0, sigma^2 I) truncated at R = R_match/2, i.e. b has the
// density P(b) = (b/sigma^2) exp(-b^2/(2 sigma^2)) / Z, Z = 1 - exp(-R^2/(2
// sigma^2)).  sigma_cap = int p_cap(b) 2 pi b db is estimated without
// assuming small b (Horvitz-Thompson): each event weighs
// 2 pi b / P(b) = 2 pi sigma^2 Z exp(b^2/(2 sigma^2)) and sigma_cap is the
// mean of (captured ? weight : 0); valid while captures stay inside R.

#include <TH1D.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>

// Classical radiative capture (audit 394): a near-parabolic Coulomb orbit
// with periapsis r_p radiates, as the relative electric dipole e r,
//     Delta E = e^2 k^{3/2} / (8 sqrt 2 eps0 c^3 mu^{3/2} r_p^{5/2})
// (int dt/r^4 = 3 pi mu/(4 L r_p^2) on the parabola).  The pair is captured
// when Delta E > E, i.e. r_p < r_c; Coulomb focusing gives b_c^2 = r_c^2 +
// 2 l_C r_c, l_C = k/(2E), and sigma_cl = pi b_c^2.  This is the continuous
// (classical) counterpart; Kramers counts capture by ONE photon of energy
// above E, which is why the two differ by orders of magnitude.
inline double classicalCaptureCrossSection(double energy) {
    const double k=pairCoulombStrength, mu=pairReducedMass, e2=pairDipoleCharge*pairDipoleCharge;
    const double coefficient=e2*std::pow(k,1.5)
        /(8.0*std::sqrt(2.0)*epsilon0*c*c*c*std::pow(mu,1.5));
    const double rc=std::pow(coefficient/energy,0.4);
    const double lc=k/(2.0*energy);
    return pi*(rc*rc+2.0*lc*rc);
}

inline double kramersPartialCrossSection(int n,double etaSquared,double bohr) {
    return 32.0*pi/(3.0*std::sqrt(3.0))*std::pow(fineStructureConstant,3)
        *bohr*bohr*etaSquared*etaSquared/(n*(etaSquared+double(n)*n));
}

inline double kramersTotalCrossSection(double etaSquared,double bohr) {
    double sum=0.0;
    for(int n=1;n<=200000;++n) {
        const double term=kramersPartialCrossSection(n,etaSquared,bohr);
        sum+=term;
        if(n>100&&term<1e-12*sum) break;
    }
    return sum;
}

struct CaptureSample {
    std::vector<double> energyEv, captured;      // per event: E_CM, 1 if captured
                                                 // (audit 550: P of the forced capture)
    std::vector<double> nEffective, orbitalHbar; // captures only
    std::vector<double> nWeight, orbitalWeight;  // their weights (1, or HT x P)
    std::vector<double> capturedEnergyEv, capturedWeight; // captures only
    std::vector<double> capturedImpact;          // captures only, m
    std::vector<double> weight;                  // per event: 2 pi b / P(b), m^2
    double para=0.0, ortho=0.0;                  // counts, or weights (550)
    bool forced=false;
    int residualClassical=0;                     // 550: classical captures, excluded
    std::vector<double> eventSigma;              // 1322: per-event sigma_b of the 551 beam, m (description only)
};

inline CaptureSample collectCaptures(const std::vector<InteractionEvent>& events,
                                    const InteractionConfiguration& configuration) {
    CaptureSample s;
    const double sigma=configuration.impactParameterSigma;
    const double half=0.5*configuration.matchingRadius;
    const double z=1.0-std::exp(-half*half/(2.0*sigma*sigma));
    const double rydberg=pairCoulombStrength*pairCoulombStrength*pairReducedMass
        /(2.0*hbar*hbar);
    for(const InteractionEvent& e: events) {
        if(e.outcome==InteractionOutcome::Unresolved
           ||e.outcome==InteractionOutcome::NumericalFailure
           ||!std::isfinite(e.kineticEnergyEv)) continue;
        // Audit 550: with the forced estimator a capture on the photon-free
        // pass comes from the residual continuous exchange (~6 % of Larmor,
        // audit 395f) -- an unquantized remainder, counted apart.
        const bool classicalBound=e.outcome==InteractionOutcome::ParaPositronium
                       ||e.outcome==InteractionOutcome::OrthoPositronium;
        if(classicalBound&&e.forcedCaptureRun) ++s.residualClassical;
        const bool mainBound=classicalBound&&!e.forcedCaptureRun;
        // Audit 550: with the forced estimator a photon-free pass that stays
        // free contributes its capture probability P, and the bound state of
        // the forced replay carries the weight HT x P (relative to the b = 0
        // weight), so every panel shows cross-section shares.
        const bool forcedBound=!classicalBound&&e.forcedCaptureRun&&e.forcedCapture.valid;
        if(e.forcedCaptureRun) s.forced=true;
        // Audit 551: the event's own sigma_b and R when the beam width is
        // energy-scaled.
        const double sigmaE=std::isfinite(e.impactSigma)?e.impactSigma:sigma;
        if(std::isfinite(e.impactSigma)) s.eventSigma.push_back(e.impactSigma);   // audit 1322
        const double halfE=std::isfinite(e.matchingRadiusUsed)
            ?0.5*e.matchingRadiusUsed:half;
        const double zE=(sigmaE==sigma&&halfE==half)?z
            :1.0-std::exp(-halfE*halfE/(2.0*sigmaE*sigmaE));
        const double htWeight=2.0*pi*sigmaE*sigmaE*zE*std::exp(
            e.impactParameter*e.impactParameter/(2.0*sigmaE*sigmaE));
        const double value=mainBound?1.0:forcedBound?e.forcedCapture.probability:0.0;
        s.energyEv.push_back(e.kineticEnergyEv);
        s.captured.push_back(value);
        s.weight.push_back(htWeight);
        if(!mainBound&&!forcedBound) continue;
        // Audit 551: weights HT x P / sigma_Kramers(K) -- the ratio to Kramers
        // event by event, so the 1/K spread of the energy sample does not
        // carry the shares (the Kramers curve of the panel gets the same).
        const double kramersHere=std::isfinite(e.kineticEnergyEv)&&e.kineticEnergyEv>0.0
            ?kramersTotalCrossSection(rydberg/(e.kineticEnergyEv*eCharge),
                pairBohrRadius(activePair)):0.0;
        const double w=e.forcedCaptureRun
            ?(kramersHere>0.0?value*htWeight/kramersHere:0.0):1.0;
        const InteractionOutcome outcome=mainBound?e.outcome:e.forcedCapture.outcome;
        const double energy=mainBound?e.finalRelativeEnergyEv
            :e.forcedCapture.finalRelativeEnergyEv;
        const double angular=mainBound?e.finalOrbitalAngularMomentumHbar
            :e.forcedCapture.finalOrbitalAngularMomentumHbar;
        if(outcome==InteractionOutcome::ParaPositronium) s.para+=w; else s.ortho+=w;
        if(std::isfinite(energy)&&energy<0.0) {
            s.nEffective.push_back(std::sqrt(rydberg/(-energy*eCharge)));
            s.nWeight.push_back(w);
        }
        if(std::isfinite(angular)) {
            s.orbitalHbar.push_back(angular);
            s.orbitalWeight.push_back(w);
        }
        s.capturedEnergyEv.push_back(e.kineticEnergyEv);
        s.capturedWeight.push_back(w);
        s.capturedImpact.push_back(e.impactParameter);
    }
    return s;
}

// Pad 1: capture cross section against E_CM with Kramers' total.
inline void drawCaptureCrossSection(TVirtualPad* pad,LabPlotKeepAlive& keep,
        const CaptureSample& s,const InteractionConfiguration& configuration) {
    pad->cd();
    pad->SetGrid();
    pad->SetLogx();
    pad->SetLogy();
    double lo=1e300,hi=0.0;
    for(double e: s.energyEv) { lo=std::min(lo,e); hi=std::max(hi,e); }
    if(!(hi>lo)) { lo=0.1; hi=10.0; }
    const int bins=8;
    const double barnUnit=1.0e-28;
    std::vector<double> x,y,exl,exh,eyl,eyh;
    for(int b=0;b<bins;++b) {
        const double e0=lo*std::pow(hi/lo,double(b)/bins), e1=lo*std::pow(hi/lo,double(b+1)/bins);
        double n=0,sum=0,sum2=0;
        for(size_t i=0;i<s.energyEv.size();++i)
            if(s.energyEv[i]>=e0&&(s.energyEv[i]<e1||(b==bins-1&&s.energyEv[i]<=e1))) {
                const double v=s.captured[i]*s.weight[i];
                n+=1; sum+=v; sum2+=v*v; }
        if(n<5) continue;
        const double centre=std::sqrt(e0*e1), mean=sum/n;
        const double sd=std::sqrt(std::max(0.0,sum2/n-mean*mean)/n);
        // An empty bin is drawn at an upper bound of one capture of the
        // bin's mean weight rather than at zero on a log axis.
        double meanWeight=0.0;
        for(size_t i=0;i<s.energyEv.size();++i)
            if(s.energyEv[i]>=e0&&s.energyEv[i]<=e1) meanWeight+=s.weight[i];
        meanWeight/=n;
        const double value=mean>0.0?mean:meanWeight/n;
        x.push_back(centre); exl.push_back(centre-e0); exh.push_back(e1-centre);
        y.push_back(value/barnUnit);
        eyl.push_back((mean>0.0?std::min(sd,0.9*mean):0.9*value)/barnUnit);
        eyh.push_back((mean>0.0?sd:0.0)/barnUnit);
    }
    TGraphAsymmErrors* model=keep.keep(new TGraphAsymmErrors(static_cast<int>(x.size()),
        x.data(),y.data(),exl.data(),exh.data(),eyl.data(),eyh.data()));
    model->SetTitle("Capture cross section e^{+}e^{-} #rightarrow Ps (classical radiative capture);"
                    "E_{CM} [eV];#sigma_{capture} [barn]");
    model->SetMarkerStyle(20);
    model->SetMarkerColor(plot_style::crem());
    model->SetLineColor(plot_style::crem());
    std::vector<double> tx,ty;
    const double rydberg=pairCoulombStrength*pairCoulombStrength*pairReducedMass/(2.0*hbar*hbar);
    const double bohr=pairBohrRadius(activePair);
    for(int i=0;i<=60;++i) {
        const double e=0.5*lo*std::pow(4.0*hi/lo,i/60.0);
        tx.push_back(e);
        ty.push_back(kramersTotalCrossSection(rydberg/(e*eCharge),bohr)/barnUnit);
    }
    double ymin=*std::min_element(ty.begin(),ty.end()), ymax=*std::max_element(ty.begin(),ty.end());
    TGraph* kramers=keep.keep(new TGraph(static_cast<int>(tx.size()),tx.data(),ty.data()));
    std::vector<double> cy;
    for(double e: tx) cy.push_back(classicalCaptureCrossSection(e*eCharge)/barnUnit);
    TGraph* classical=keep.keep(new TGraph(static_cast<int>(tx.size()),tx.data(),cy.data()));
    classical->SetLineColor(plot_style::qed());
    classical->SetLineStyle(1);
    classical->SetLineWidth(2);
    for(double v: cy) ymax=std::max(ymax,v);
    kramers->SetLineColor(plot_style::theory());
    kramers->SetLineStyle(2);
    kramers->SetLineWidth(2);
    for(double v: y) { ymin=std::min(ymin,v); ymax=std::max(ymax,v); }
    model->SetMinimum(0.1*ymin);
    model->SetMaximum(3000.0*ymax);   // room for the note above the points
    model->Draw("AP");
    model->GetXaxis()->SetLimits(0.5*lo,2.0*hi);
    kramers->Draw("L SAME");
    classical->Draw("L SAME");
    double bmax=0.0;
    for(double b: s.capturedImpact) bmax=std::max(bmax,b);
    char buffer[200];
    if(s.eventSigma.empty()) {
        std::snprintf(buffer,sizeof buffer,"captures %zu of %zu; max captured b %.3g pm; #sigma_{b} %.3g pm",
                      s.capturedImpact.size(),s.energyEv.size(),bmax*1e12,
                      configuration.impactParameterSigma*1e12);
    } else {   // audit 1322: the 551 beam has a per-event width; name it instead of the unused configured one
        std::vector<double> sorted=s.eventSigma;
        std::sort(sorted.begin(),sorted.end());
        const std::size_t m=sorted.size()/2;
        const double median=sorted.size()%2?sorted[m]:0.5*(sorted[m-1]+sorted[m]);
        std::snprintf(buffer,sizeof buffer,"captures %zu of %zu; max captured b %.3g pm; #sigma_{b} = b_{max}(K)/2, median %.3g pm",
                      s.capturedImpact.size(),s.energyEv.size(),bmax*1e12,median*1e12);
    }
    labNote(keep,0.14,0.66,0.98,0.90,{buffer,
        "solid: classical radiative capture #DeltaE_{dipole} > E (audit 394)",
        "dashed: Kramers, one photon above E (a_{Ps}, Ry_{Ps})",
        "Kotelnikov & Milstein, Phys. Scr. 94, 055403 (2019)",
        "no measurement of free e^{+} on free e^{-}"});
}

// Pad 2: effective principal number of the captured state against Kramers'
// partial cross sections at the same energies.
inline void drawCapturedLevels(TVirtualPad* pad,LabPlotKeepAlive& keep,
        const CaptureSample& s,const std::vector<InteractionEvent>& events) {
    pad->cd();
    pad->SetGrid();
    double top=10.0;
    for(double n: s.nEffective) top=std::max(top,n);
    const int bins=std::min(60,static_cast<int>(std::ceil(top))+1);
    TH1D* h=keep.keep(new TH1D("captured_level_distribution",
        "Captured state: n_{eff} = (Ry/|E|)^{1/2};n_{eff};captures / bin",bins,0.5,bins+0.5));
    h->SetDirectory(nullptr);
    h->SetStats(false);
    for(size_t i=0;i<s.nEffective.size();++i) h->Fill(s.nEffective[i],s.nWeight[i]);
    h->SetLineColor(plot_style::crem());
    h->SetLineWidth(2);
    // Kramers expectation: per captured event at its energy, the share of
    // level n in the total; summed and drawn as a histogram.
    TH1D* expect=keep.keep(new TH1D("captured_level_kramers","Kramers",bins,0.5,bins+0.5));
    expect->SetDirectory(nullptr);
    const double rydberg=pairCoulombStrength*pairCoulombStrength*pairReducedMass/(2.0*hbar*hbar);
    const double bohr=pairBohrRadius(activePair);
    (void)events;
    for(size_t i=0;i<s.capturedEnergyEv.size();++i) {
        const double eta2=rydberg/(s.capturedEnergyEv[i]*eCharge);
        const double total=kramersTotalCrossSection(eta2,bohr);
        for(int n=1;n<=bins;++n)
            expect->Fill(n,kramersPartialCrossSection(n,eta2,bohr)/total
                *s.capturedWeight[i]);
    }
    expect->SetLineColor(plot_style::theory());
    expect->SetLineStyle(2);
    expect->SetLineWidth(2);
    h->SetMaximum(1.4*std::max(h->GetMaximum(),expect->GetMaximum()));
    h->Draw("HIST");
    expect->Draw("HIST SAME");
    labNote(keep,0.35,0.80,0.98,0.90,{"dashed: Kramers #sigma_{n} shares (theory)"});
}

// Pad 3: orbital angular momentum of the captured state, with the Langer
// grid (l + 1/2) hbar marked.
inline void drawCapturedAngularMomentum(TVirtualPad* pad,LabPlotKeepAlive& keep,
        const CaptureSample& s) {
    pad->cd();
    pad->SetGrid();
    double top=5.0;
    for(double l: s.orbitalHbar) top=std::max(top,l);
    TH1D* h=keep.keep(new TH1D("captured_angular_momentum",
        "Captured state: orbital L;L/#hbar;captures / bin",
        std::min(80,static_cast<int>(4*std::ceil(top))),0.0,std::ceil(top)));
    h->SetDirectory(nullptr);
    h->SetStats(false);
    for(size_t i=0;i<s.orbitalHbar.size();++i) h->Fill(s.orbitalHbar[i],s.orbitalWeight[i]);
    h->SetLineColor(plot_style::crem());
    h->SetLineWidth(2);
    h->SetMaximum(1.4*std::max(1.0,h->GetMaximum()));
    h->Draw("HIST");
    labNote(keep,0.35,0.82,0.98,0.90,{"classical L is continuous; Langer grid (l+1/2)#hbar for reference"});
}

// Pad 4: para/ortho split against the statistical weights 1 : 3.
inline void drawSpinChannelSplit(TVirtualPad* pad,LabPlotKeepAlive& keep,
        const CaptureSample& s) {
    pad->cd();
    pad->SetGrid();
    TH1D* h=keep.keep(new TH1D("capture_spin_channels",
        "Captured spin channel;;captures",2,0.0,2.0));
    h->SetDirectory(nullptr);
    h->SetStats(false);
    h->GetXaxis()->SetBinLabel(1,"para (singlet)");
    h->GetXaxis()->SetBinLabel(2,"ortho (triplet)");
    h->SetBinContent(1,s.para);
    h->SetBinContent(2,s.ortho);
    h->SetFillColor(plot_style::crem());
    TH1D* weights=keep.keep(new TH1D("capture_spin_weights","1:3",2,0.0,2.0));
    weights->SetDirectory(nullptr);
    const double total=s.para+s.ortho;
    weights->SetBinContent(1,0.25*total);
    weights->SetBinContent(2,0.75*total);
    weights->SetLineColor(plot_style::theory());
    weights->SetLineStyle(2);
    weights->SetLineWidth(3);
    h->SetMaximum(1.5*std::max(1.0,std::max(h->GetMaximum(),weights->GetMaximum())));
    h->Draw("HIST");
    weights->Draw("HIST SAME");
    char buffer[160];
    std::snprintf(buffer,sizeof buffer,s.forced
                  ?"model para:ortho = %.3g:%.3g (weights HT x P); statistical weights 1:3 (dashed)"
                  :"model para:ortho = %.0f:%.0f; statistical weights 1:3 (dashed)",
                  s.para,s.ortho);
    labNote(keep,0.14,0.80,0.98,0.90,{buffer});
}
