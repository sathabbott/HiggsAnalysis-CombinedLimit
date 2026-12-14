"""Check that two cards can use the same shape names in one Python process."""

from optparse import OptionParser
from pathlib import Path
from tempfile import TemporaryDirectory

import ROOT

from HiggsAnalysis.CombinedLimit.DatacardParser import addDatacardParserOptions, parseCard
from HiggsAnalysis.CombinedLimit.PhysicsModel import PhysicsModel
from HiggsAnalysis.CombinedLimit.ShapeTools import ShapeBuilder


def build(directory, value):
    with ROOT.TFile.Open(str(directory / "shapes.root"), "RECREATE") as output:
        for name in ("data_obs", "sig", "bkg", "sig_varUp", "sig_varDown"):
            h = ROOT.TH1D(name, name, 2, 0, 2)
            h.SetDirectory(0)
            h.SetBinContent(1, value)
            h.SetBinContent(2, 1)
            output.WriteObject(h, name)

    card = directory / "card.txt"
    card.write_text("""imax 1
jmax 1
kmax *
shapes * * shapes.root $PROCESS $PROCESS_$SYSTEMATIC
bin test
observation -1
bin test test
process sig bkg
process 0 1
rate -1 -1
var shape 1 -
""")
    parser = OptionParser()
    addDatacardParserOptions(parser)
    options, _ = parser.parse_args(["-o", str(directory / "out.root")])
    options.fileName = str(card)
    with card.open() as f:
        builder = ShapeBuilder(parseCard(f, options), options)
    builder.setPhysics(PhysicsModel())
    builder.doObservables()
    builder.doVar("var[0,-5,5]")
    return builder


def test_shape_builder():
    with TemporaryDirectory() as first, TemporaryDirectory() as second:
        a = build(Path(first), 6)
        b = build(Path(second), 26)
        for builder, value in ((a, 6), (b, 26), (a, 6)):
            shape = builder.getShape("test", "sig")
            assert shape is builder.getShape("test", "sig")
            assert shape.GetBinContent(1) == value
            assert builder.getData("test", "data_obs").sumEntries() == value + 1
            builder.DC.systematicsShapeMap["renamed", "test", "sig"] = "var"
            assert builder.isShapeSystematic("test", "sig", "renamed")
            for process in ("sig", "bkg"):
                assert builder.getPdf("test", process) is builder.getPdf("test", process)
        for process in ("sig", "bkg"):
            assert a.getPdf("test", process) != b.getPdf("test", process)


if __name__ == "__main__":
    test_shape_builder()
