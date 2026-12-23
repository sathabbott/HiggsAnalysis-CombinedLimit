HiggsAnalysis-CombinedLimit
===========================

### Performance branch

This branch starts from v10.1.0. Use the usual installation and command
line. The reference build uses CMSSW_14_1_0_pre4 and ROOT 6.30/07.

Build Combine and its C++ clients together in a fresh area. The
temporary state of `CMSHistSum`, `CMSHistErrorPropagator` and
`ProcessNormalization` is smaller, so binaries compiled against the
original headers need rebuilding. The ROOT class versions and stored
fields are unchanged.
The analytic Barlow–Beeston calculation reads the data, yields and bin
errors directly and stores only the fitted shifts before updating RooFit.

`ProcessNormalization` reads each factor and its coefficients directly.
If you change the nominal yield or add a factor after evaluating the
rate, the next call uses the updated values. Run
`python3 test/test_process_normalization.py` to check this inside a product.

The datacard parser checks active signal and background processes in
one pass. It expands wildcard rate parameters in process and channel
order. External arguments and rate parameters share the workspace
import code, with the usual rules for recycling existing objects.

`text2workspace.py` indexes workspace objects by name. For `autoMCStats`,
the converter connects each process wrapper to its inputs in the workspace.
It uses the usual recursive import when an input is missing, a name is
already in use or detailed import tracing is enabled. The wrappers remain
available for prefit and postfit shapes.

If you used `text2workspace.py --no-wrappers`, `FitDiagnostics` can
recreate the missing process wrappers from `CMSHistErrorPropagator`
when you request shapes, normalizations or per-toy predictions. This
applies to workspaces that retain the individual process histograms.

When estimating shape uncertainties with toys, `FitDiagnostics` reads
the bin values that `autoMCStats` computed for each process. It does this
for fixed unit-width bins whose contents are independent of the observable.
It keeps the RooFit projection for other shapes, external morphs and
`FAST_VERTICAL_MORPH`. The central histogram still comes from RooFit.
The [CombineHarvester performance branch](https://github.com/sathabbott/CombineHarvester/tree/codex/combine-performance)
uses the same eligibility check in `GetShape` and `GetShapeWithUncertainty`.

Use `--saveShapes --saveWithUncertainties` for per-channel covariance
matrices. Only `--saveOverallShapes --saveWithUncertainties` allocates
the two matrices spanning all channels. Their memory cost grows with
the square of the total number of bins. If a process filter selects
only signals, the overall background histogram is empty.

If you build several datacards in one Python process, create a
`ShapeBuilder` for each card. Each builder now keeps its own shapes,
datasets and PDFs, even when multiple cards use the same names.
Run `python3 test/test_shape_builder.py` in the Combine environment
to check this with two small cards.

The `HiggsCouplings_ICHEP12` and `HiggsCouplingsLOSM` entry points keep
their original names and instances. Five ICHEP12 models and the two
LOSM models with the `XG` parameter share implementations with
`HiggsBenchmarkModels`. Wheels built with `setup.py` now include this
subpackage, `tool_base` and `util`.

The photon and gluon loop functions in `RooScaleLOSM` keep their names
when RooFit clones them for import into a workspace. Run
`python3 test/test_losm.py` to check all four functions.

The five high-mass Higgs models in `HZZ4LRooPdfs.cc` use the same
bilinear interpolation for each table. Each evaluation locates the
mass and coupling interval once. In the last half-bin above coupling
1, the lookup now reuses the last column. Earlier versions could read
past the five coupling values. Run `test/unit/testHighMass.exe` after
building the native tests below to check the interior and edges.

For a counting experiment without nuisance parameters, `AsymptoticLimits`
now computes the expected bands without a constraint term. Run
`python3 test/test_asymptotic_limits.py` to compare the median limit to
the Poisson likelihood for one bin.

If the expected background is nearly zero, please check the upper
97.5% band separately. The default search can stop below the crossing
in the `B0` counting examples. Compare with `--minosAlgo minos` on
the same workspace. The default search range is unchanged.

`AsymptoticLimits`, `Significance`, `MultiDimFit`, `FitDiagnostics` and
`GoodnessOfFit` evaluate the `autoMCStats` process wrappers and products
of bin constraints on demand during a fit. Combine keeps the usual
RooFit notifications if it finds a custom function or an external
client along the affected paths. It restores the original evaluation
modes after each fit, including a fit used to provide a hint.
`FitDiagnostics --plots` keeps the original modes throughout the fit
because it stores the model inside each `RooPlot` while the fit runs.

`CMSHistFunc` keeps a partial sum every eight variations for vertical
`QuadLinear` interpolation with at least 16 nuisances and 32 bins. When a
nuisance changes, it resumes at the preceding boundary and adds terms in
the same order. Horizontal and external morphs and `FAST_VERTICAL_MORPH`
keep their existing evaluation paths.

With `--use-histsum`, changing only a process rate reuses the shapes
from the last complete interpolation. External morphs and
`FAST_VERTICAL_MORPH` still use their own update logic.

`CMSHistSum` and `CMSHistErrorPropagator` add the bin contents and
variances in one pass per process. They keep the order of the processes
and the multiplications. `CMSHistV`, `FastVerticalInterpHistPdfV` and
`FastVerticalInterpHistPdf2V` read consecutive bins together, preserving
data order and repeated bins. If no entries remain after skipping zero
weights, all three return an empty vector. Use data coordinates inside
the histogram bins, such as the bin centers.

To check bin selection, sums, variances and the comparison with a fresh
evaluation, run these commands in a built CMSSW environment.

    make -C test/unit testCMSHist.exe
    test/unit/testCMSHist.exe

With all nuisances frozen, `FitDiagnostics --saveWithUncertainties`
uses the fixed prefit point for every toy. The nuisance contribution
to the prefit uncertainty is zero. ROOT may still report that the
prefit function has no free parameters.

`--savePredictionsPerToy` uses the same cached bins for eligible
histograms. The three diagnostic trees keep their branch names and
order. The initial signal-strength error in the background-only
tree now starts at zero, like the lower and upper error fields.

`MultiDimFit` records the scan coordinates and `deltaNLL` in the
`limit` tree. Its unused `limit` field now starts at zero. The same
applies to `limit` and `limitErr` for `GenerateOnly`, which generates
toys without computing a limit. Older executables could write
uninitialized values there.

The plotting helpers filter long likelihood scans without recursion.
`CreateAxisHist` sets the axis limits from the graph's x coordinates
on Python 3. Run `python3 test/test_plotting.py` to check the limits,
the retained point errors and a 3,000-point scan.

Build the native test programs with `make -C test/unit` under CMSSW.
`testSeqMinim.exe` starts each minimizer from a fresh copy of the
workspace and uses the requested tolerance for both. The two solvers
can converge to different minima. Compare each one to its own reference.
The legacy `robustMinimize` retry now checks the estimated distance to
the minimum with debugging off as well as on.

`testDiago.exe` writes both plots in the current directory.

`testSimplerLikelihoodRatioTestStatOpt.exe file.root N` compares the observed
data (try 0) and N toys with RooStats. It follows the choice in `HybridNew`
between an extended likelihood and a single event for counting models.

### Official documentation

All documentation, including installation instructions, is hosted at
http://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/latest

The source code of this documentation can be found in the `docs/` folder in this repository.

### Publication 

The `Combine` tool publication can be found [here](https://arxiv.org/abs/2404.06614). Please consider citing this reference if you use the `Combine` tool. 
