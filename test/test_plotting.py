"""Regression checks for likelihood scans with ROOT graphs."""

import ROOT

from HiggsAnalysis.CombinedLimit.util import plotting


def test_scan():
    graph = ROOT.TGraphAsymmErrors(7)
    for i, (x, y) in enumerate([(0, 2), (1, 1), (1, 3), (2, 0), (3, 1), (4, 2), (5, 3)]):
        graph.SetPoint(i, x, y)
        graph.SetPointError(i, 0, 0, i, i + 1)

    plotting.RemoveGraphXDuplicates(graph)
    plotting.RemoveNearMin(graph, 10)
    assert graph.GetN() == 4
    assert [graph.GetPointX(i) for i in range(4)] == [2, 3, 4, 5]
    assert [graph.GetErrorYhigh(i) for i in range(4)] == [4, 5, 6, 7]

    canvas = ROOT.TCanvas()
    try:
        axis_hist = plotting.CreateAxisHist(graph)
        axis = axis_hist.GetXaxis()
        assert (axis.GetXmin(), axis.GetXmax()) == (2, 5)
    finally:
        canvas.Close()


def test_long_scan():
    graph = ROOT.TGraph(3000)
    plotting.RemoveGraphYAbove(graph, -1)
    assert graph.GetN() == 0


if __name__ == "__main__":
    ROOT.gROOT.SetBatch(True)
    test_scan()
    test_long_scan()
