// Audit 1428 probe: leptonPairFlavourRatio (e, mu, tau) and the sum from the engine header, per pair.
#include "../../../modules/pair_configuration.hpp"
#include <cstdio>
int main() {
    const ParticleSpecies* P[][2] = {{&positron, &electron}, {&antimuon, &muon}, {&proton, &antiproton}, {&antitau, &tau},
                                     {&proton, &electron}, {&antimuon, &electron}};
    const char* N[] = {"Ps", "mumu", "ppbar", "tautau", "H", "Mu"};
    for (int i = 0; i < 6; ++i) {
        applyPair({*P[i][0], *P[i][1]});
        std::printf("%-7s r_e %.15f r_mu %.15f r_tau %.15f sum %.15f several %d\n", N[i], leptonPairFlavourRatio(0), leptonPairFlavourRatio(1),
                    leptonPairFlavourRatio(2), leptonPairRateRatio(), (int)leptonPairSeveralFlavours());
    }
}
