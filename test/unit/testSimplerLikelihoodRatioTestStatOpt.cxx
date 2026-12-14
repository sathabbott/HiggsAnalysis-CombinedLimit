#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>
#include <vector>
#include <TFile.h>
#include <TStopwatch.h>
#include <RooWorkspace.h>
#include <RooRealVar.h>
#include <RooDataSet.h>
#include <RooAbsPdf.h>
#include <RooRandom.h>
#include <RooMsgService.h>
#include <RooStats/ModelConfig.h>
#include <RooStats/SimpleLikelihoodRatioTestStat.h>
#include "HiggsAnalysis/CombinedLimit/interface/SimplerLikelihoodRatioTestStat.h"
#include "HiggsAnalysis/CombinedLimit/interface/SimplerLikelihoodRatioTestStatExt.h"

int main(int argc, char **argv) {
    RooRandom::randomGenerator()->SetSeed(42);
    RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
    const bool compare = argc >= 2 && std::strstr(argv[1], "root");
    if (!compare && argc < 4) {
        std::printf("Usage: %s file.root [N [workspace [data [model]]]]\n"
                    "       %s (opt|plain) N file.root [workspace [data [model]]]\n", argv[0], argv[0]);
        return 1;
    }
    int tries = argc >= 3 ? std::atoi(argv[2]) : 10;
    int opt = compare ? 3 : 4;
    TFile file(argv[compare ? 1 : 3]);
    auto *w = file.Get<RooWorkspace>(argc > opt ? argv[opt] : "w");
    auto *data = w ? w->data(argc > opt+1 ? argv[opt+1] : "data_obs") : nullptr;
    auto *mc = w ? dynamic_cast<RooStats::ModelConfig *>(w->genobj(argc > opt+2 ? argv[opt+2] : "ModelConfig")) : nullptr;
    if (!mc || !data || !mc->GetPdf() || !mc->GetObservables() || !mc->GetParametersOfInterest()) return 1;
    auto &pdf = *mc->GetPdf();
    auto &obs = *mc->GetObservables();
    auto &poi = *mc->GetParametersOfInterest();
    auto *r = dynamic_cast<RooRealVar *>(poi.first());
    if (!r) return 1;
    r->setConstant(true);
    auto snapshot = [&](RooArgSet &target, double value) {
        r->setVal(value);
        target.addClone(poi);
        if (compare && mc->GetNuisanceParameters()) target.addClone(*mc->GetNuisanceParameters());
    };
    RooArgSet snapB, snapS;
    snapshot(snapB, 0.);
    snapshot(snapS, 1.);
    if (compare) {
        pdf.graphVizTree("model.dot", "\\n");
        w->saveSnapshot("start", w->allVars());
    }

    // Use the same choice as the LEP test statistic in HybridNew.
    bool extended = pdf.canBeExtended();
    std::unique_ptr<RooStats::TestStatistic> plain, fast;
    if (compare || !std::strstr(argv[1], "opt"))
        plain = std::make_unique<RooStats::SimpleLikelihoodRatioTestStat>(pdf, pdf, snapB, snapS);
    if (compare || !plain) {
        if (extended) fast = std::make_unique<SimplerLikelihoodRatioTestStatOpt>(obs, pdf, pdf, snapB, snapS);
        else fast = std::make_unique<SimplerLikelihoodRatioTestStat>(pdf, pdf, snapB, snapS);
    }

    std::vector<double> reference, optimized, plainTimes, optTimes;
    TStopwatch timer;
    timer.Stop();
    timer.Reset();
    for (int i = 0; i <= tries; ++i) {
        if (!compare) std::cout << "iter " << i << std::endl;
        std::unique_ptr<RooDataSet> toy;
        if (i) {
            r->setVal(0.);
            toy.reset(pdf.generate(obs, extended ? RooFit::Extended() : RooFit::NumEvents(1)));
            r->setVal(1.);
        }
        auto &sample = i ? *toy : *data;
        if (!compare) {
            timer.Start(false);
            (plain ? plain : fast)->Evaluate(sample, snapB);
            timer.Stop();
            continue;
        }
        w->loadSnapshot("start");
        timer.Start();
        reference.push_back(plain->Evaluate(sample, snapB));
        plainTimes.push_back(timer.RealTime());
        w->loadSnapshot("start");
        timer.Start();
        optimized.push_back(fast->Evaluate(sample, snapB));
        optTimes.push_back(timer.RealTime());
    }
    if (!compare) {
        std::cout << " total: time = " << timer.RealTime() << std::endl;
        return 0;
    }
    std::cout << "Run " << tries << " times with pdf = " << pdf.GetName() << std::endl;
    for (int i = 0; i <= tries; ++i) {
        std::printf("try %4d: plain %+10.5f    opt %+10.5f  (diff %+.17g)\n",
                    i, reference[i], optimized[i], optimized[i] - reference[i]);
    }
    for (int i = 0; i <= tries; ++i) {
        std::cout << " time " << i << ": plain = " << plainTimes[i]
                  << ", opt = " << optTimes[i] << ", ratio = " << plainTimes[i]/optTimes[i] << std::endl;
    }
}
