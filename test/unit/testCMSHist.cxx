#include "HiggsAnalysis/CombinedLimit/interface/CMSHistFunc.h"
#include "HiggsAnalysis/CombinedLimit/interface/CMSHistSum.h"
#include "HiggsAnalysis/CombinedLimit/interface/VerticalInterpHistPdf.h"
#include "HiggsAnalysis/CombinedLimit/src/vectorized.h"
#include "RooDataHist.h"
#include "RooDataSet.h"
#include "RooHistPdf.h"
#include "RooRealVar.h"
#include "TH1D.h"
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

int main() {
    // Compare the last odd bin and the rounding of each variance update.
    double valuesIn[] = {3., 5., 7.}, errors[] = {0.3, 0., 0.3};
    double totals[3] = {}, variances[3] = {}, ref[3] = {}, refVar[3] = {};
    for (double coeff : {0.1, -0.7}) {
        vectorized::mul_add(3, coeff, valuesIn, ref);
        vectorized::mul_add_sqr(3, coeff, errors, refVar);
        vectorized::mul_add_with_errors(3, coeff, valuesIn, errors, totals, variances);
        for (int i = 0; i < 3; ++i)
            if (totals[i] != ref[i] || variances[i] != refVar[i])
                throw std::runtime_error("Changed histogram sum or variance");
    }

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
    // Select a continuous range, gaps, repeated bins and an empty selection.
    RooRealVar w("weight", "", 1.);
    RooArgSet obs(x, w);
    RooDataSet data("data", "", obs, RooFit::WeightVar(w));
    std::vector<double> values{1.};
    CMSHistV<CMSHistFunc>(shape, data).fill(values);
    if (!values.empty()) throw std::runtime_error("Empty selection retained bins");
    RooDataHist dh("dh", "", RooArgList(x), &h);
    RooHistPdf pdf("pdf", "", RooArgSet(x), dh);
    FastVerticalInterpHistPdf first("first", "", x, RooArgList(pdf), RooArgList());
    FastVerticalInterpHistPdf2 second(first, "second");
    FastVerticalInterpHistPdfV(first, data).fill(values);
    if (!values.empty()) throw std::runtime_error("Empty selection for first PDF");
    FastVerticalInterpHistPdf2V(second, data).fill(values);
    if (!values.empty()) throw std::runtime_error("Empty selection for second PDF");
    std::vector<double> expected;
    for (int bin : {2, 3, 4, 9, 2, 2, 3}) {
        x.setVal(bin + 0.5);
        data.add(obs, bin == 3 ? 0. : 1.);
        if (bin != 3) expected.push_back(first.getVal());
    }
    FastVerticalInterpHistPdfV(first, data).fill(values);
    if (values != expected) throw std::runtime_error("Wrong bin order for first PDF");
    FastVerticalInterpHistPdf2V(second, data).fill(values);
    if (values != expected) throw std::runtime_error("Wrong bin order for second PDF");
    CMSHistV<CMSHistFunc>(shape, data, true).fill(values);
    if (values != std::vector<double>{13., 14., 15., 20., 13., 13., 14.})
        throw std::runtime_error("Wrong histogram order");
    CMSHistV<CMSHistFunc>(shape, data).fill(values);
    if (values != std::vector<double>{13., 15., 20., 13., 13.})
        throw std::runtime_error("Wrong bins after dropping zero weights");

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
