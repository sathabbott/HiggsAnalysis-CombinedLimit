"""Check the expected CLs limit for a counting experiment with no nuisances."""

import math
from pathlib import Path
from statistics import NormalDist
import subprocess
from tempfile import TemporaryDirectory

import ROOT


def test_no_nuisances():
    with TemporaryDirectory() as tmp:
        card = Path(tmp) / "card.txt"
        card.write_text("""imax 1
jmax 1
kmax 0
bin channel
observation 5
bin channel channel
process sig bkg
process 0 1
rate 1 5
""")
        subprocess.run(["combine", "-M", "AsymptoticLimits", card.name], cwd=tmp, check=True)
        output, = Path(tmp).glob("higgsCombine*.root")
        with ROOT.TFile.Open(str(output)) as f:
            rows = [(entry.quantileExpected, entry.limit) for entry in f.Get("limit")]

    assert len(rows) == 6 and rows[-1][0] == -1
    expected = [value for quantile, value in rows if quantile > 0]
    assert len(expected) == 5 and all(0 < a < b for a, b in zip(expected, expected[1:]))
    # For the background-only Asimov point, q_mu = -2 log L(mu)/L(0).
    # At the median 95% CLs limit, sqrt(q_mu) is the 97.5% Gaussian quantile.
    median = expected[2]
    q_mu = 2 * (median - 5 * math.log1p(median / 5))
    assert math.isclose(math.sqrt(q_mu), NormalDist().inv_cdf(0.975), rel_tol=0.005)


if __name__ == "__main__":
    test_no_nuisances()
