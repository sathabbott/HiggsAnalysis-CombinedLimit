"""Compare changes to a rate with a fresh evaluation of the same factors."""

import math

import ROOT

ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")


def test_process_normalization():
    x = ROOT.RooRealVar("x", "", 1., -3., 3.)
    y = ROOT.RooRealVar("y", "", -1., -3., 3.)
    rate = ROOT.ProcessNormalization("rate", "", 2.)
    total = ROOT.RooProduct("total", "", ROOT.RooArgList(rate))
    rate.addAsymmLogNormal(.95, 1.08, x)
    assert math.isclose(total.getVal(), 2. * 1.08)
    rate.addAsymmLogNormal(.72, 1.40, y)
    assert math.isclose(total.getVal(), 2. * 1.08 * .72)
    y.setVal(1.)
    assert math.isclose(total.getVal(), 2. * 1.08 * 1.40)
    rate.setNominalValue(3.)
    assert math.isclose(total.getVal(), 3. * 1.08 * 1.40)
    rate.addLogNormal(1.07, x)
    assert math.isclose(total.getVal(), 3. * 1.08 * 1.40 * 1.07)
    scale = ROOT.RooRealVar("scale", "", 1.5)
    rate.addOtherFactor(scale)
    assert math.isclose(total.getVal(), 3. * 1.08 * 1.40 * 1.07 * 1.5)


if __name__ == "__main__":
    test_process_normalization()
