#include "HiggsAnalysis/CombinedLimit/interface/CMSHistFunc.h"
#include "HiggsAnalysis/CombinedLimit/interface/CMSHistSum.h"
#include "RooRealVar.h"
#include "TH1D.h"
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

int main() {
    constexpr int bins = 32, count = 19;
    RooRealVar x("x", "", 0.5, 0., bins), rate("rate", "", 1., 0., 5.);
    x.setBins(bins);
    std::vector<std::unique_ptr<RooRealVar>> params;
    RooArgList nuisances;
    for (int i = 0; i < count; ++i) {
        params.emplace_back(new RooRealVar(("p" + std::to_string(i)).c_str(), "", 0., -5., 5.));
        nuisances.add(*params.back());
    }

    TH1D h("h", "", bins, 0, bins);
    for (int b = 1; b <= bins; ++b) h.SetBinContent(b, 10. + b);
    CMSHistFunc shape("shape", "", x, h);
    shape.setVerticalMorphs(nuisances);
    shape.prepareStorage();
    shape.setShape(0, 0, 0, 0, h);
    for (int v = 1; v <= count; ++v) {
        for (int side : {0, 1}) {
            for (int b = 1; b <= bins; ++b)
                h.SetBinContent(b, 10. + b + (side ? 0.05 : -0.03) * ((b + v) % 7));
            shape.setShape(0, 0, v, side, h);
        }
    }
    CMSHistSum sum("sum", "", x, RooArgList(shape), RooArgList(rate));

    // Compare each update with a fresh evaluation, including changes on
    // either side of a saved partial sum and changes to the rate alone.
    auto check = [&]() {
        shape.updateCache();
        sum.evaluate();
        CMSHistFunc freshShape(shape, "freshShape");
        CMSHistSum freshSum(sum, "freshSum");
        freshShape.updateCache();
        freshSum.evaluate();
        for (int b = 0; b < bins; ++b) {
            if (shape.cache()[b] != freshShape.cache()[b] || sum.cache()[b] != freshSum.cache()[b])
                throw std::runtime_error("Stale histogram at bin " + std::to_string(b));
        }
    };
    check();
    for (int v : {0, 7, 8, 16, 15, 18, 1, 8}) {
        params[v]->setVal(0.71 - params[v]->getVal() - v * 0.09);
        check();
        rate.setVal(0.4 + v * 0.1);
        check();
    }
}
