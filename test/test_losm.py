"""Check that RooFit can import each loop function with its original name."""

import ROOT

ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")


def test_loop_imports():
    mass = ROOT.RooRealVar("MH", "MH", 125)
    mb = ROOT.RooRealVar("mb", "mb", 2.78)
    cf = ROOT.RooRealVar("CF", "CF", 1, -2, 2)
    cv = ROOT.RooRealVar("CV", "CV", 1)
    x = ROOT.RooRealVar("XG", "XG", 0.2)
    for mode, args in (("GamGam", [mass, cf, cv, mb, cf]), ("GluGlu", [mass, cf, mb, cf])):
        for suffix, extra in (("", []), ("PlusX", [x])):
            name = "RooScaleH" + mode + "LOSM" + suffix
            cf.setVal(1)
            loop = getattr(ROOT, name)("scale", name, *args, *extra)
            workspace = ROOT.RooWorkspace("w")
            assert not getattr(workspace, "import")(loop)
            for value in (1.0, -0.3, 0.6):
                cf.setVal(value)
                workspace.var("CF").setVal(value)
                assert workspace.function("scale").getVal() == loop.getVal()


if __name__ == "__main__":
    test_loop_imports()
