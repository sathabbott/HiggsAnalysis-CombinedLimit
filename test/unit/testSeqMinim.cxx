#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <TFile.h>
#include <RooWorkspace.h>
#include <RooRealVar.h>
#include <RooRandom.h>
#include <RooMinimizer.h>
#include <RooStats/ModelConfig.h>

#include "HiggsAnalysis/CombinedLimit/interface/Significance.h"
#include "HiggsAnalysis/CombinedLimit/interface/ProfiledLikelihoodRatioTestStatExt.h"

// Each minimizer starts from the same nuisance values, errors and constant flags.
void profile(const char *file, double mass, const char *algo, double tolerance, const char *label) {
    Significance::MinimizerSentry cfg(algo, tolerance);
    TFile input(file);
    auto *w = input.Get<RooWorkspace>("w");
    auto *mc = w ? dynamic_cast<RooStats::ModelConfig *>(w->genobj("ModelConfig")) : nullptr;
    auto *pdf = mc ? dynamic_cast<RooSimultaneous *>(mc->GetPdf()) : nullptr;
    if (!pdf || !w->data("data_obs") || !mc->GetParametersOfInterest())
        throw std::runtime_error("Expected a simultaneous model, data_obs and a parameter of interest");
    auto *poi = dynamic_cast<RooRealVar *>(mc->GetParametersOfInterest()->first());
    if (!poi) throw std::runtime_error("Expected a real parameter of interest");
    if (auto *mh = w->var("MH")) mh->setVal(mass);
    cacheutils::CachingSimNLL nll(pdf, w->data("data_obs"), mc->GetNuisanceParameters());
    nll.setZeroPoint();

    auto minimize = [&](double x, bool fixed) {
        poi->setConstant(fixed);
        poi->setVal(x);
        RooMinimizer minim(nll);
        minim.setEps(tolerance);
        if (!nllutils::robustMinimize(nll, minim)) throw std::runtime_error("Minimization failed");
        return nll.getVal();
    };
    const double ymin = minimize(1., false);
    const double xmin = poi->getVal();
    const double y0 = minimize(0., true);
    printf("%s minimizer: minimum at r = %.6f, NLL(min) = %+16.8f, NLL(0) = %+16.8f, q0 = %8.5f\n",
           label, xmin, ymin, y0, 2 * (y0 - ymin));
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::fprintf(stderr, "Usage: %s file.root [mass [minimizer [tolerance]]]\n", argv[0]);
        return 1;
    }
    RooRandom::randomGenerator()->SetSeed(42);
    double mass = argc >= 3 ? std::atof(argv[2]) : 120.;
    double tol = argc >= 5 ? std::atof(argv[4]) : 0.0001;
    profile(argv[1], mass, argc >= 4 ? argv[3] : "Minuit2", tol, "RooFit    ");
    profile(argv[1], mass, "SeqMinimizer", tol, "Sequential");
}
