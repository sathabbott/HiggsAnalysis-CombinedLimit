#ifndef HiggsAnalysis_CombinedLimit_AutoMCStats_h
#define HiggsAnalysis_CombinedLimit_AutoMCStats_h

#include "../interface/CMSHistFunc.h"
#include "Math/ProbFuncMathCore.h"
#include "Math/QuantFuncMathCore.h"
#include "RooAbsData.h"
#include "RooConstVar.h"
#include "RooGaussian.h"
#include "RooProduct.h"
#include "RooRealVar.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <type_traits>
#include <vector>

class CMSHistSum;

// The two histogram classes keep their own ROOT data layouts. Both use the
// same bin constraints, parameter order and analytic Barlow-Beeston solution.
struct AutoMCStats {
  template <class Hist>
  static void linkBinPars(Hist const& hist, unsigned bins) {
    hist.vbinpars_.resize(bins);
    if (hist.bintypes_.empty()) return;
    unsigned pos = 0;
    for (unsigned j = 0; j < bins; ++j) {
      auto const& types = hist.bintypes_[j];
      auto& vars = hist.vbinpars_[j];
      vars.resize(types.size(), nullptr);
      for (unsigned i = 0; i < types.size(); ++i) {
        if (types[i] >= 1 && types[i] < 4)
          vars[i] = dynamic_cast<RooAbsReal*>(hist.binpars_.at(pos++));
      }
    }
  }

  template <class Hist>
  static void setData(Hist const& hist, RooAbsData const& data) {
    hist.updateCache();
    // The dataset can include inactive bins.
    hist.data_.assign(hist.cache_.fullsize(), 0.);
    RooArgSet obs(hist.x_.arg());
    auto const& x = static_cast<RooRealVar const&>(*obs.first());
    for (int i = 0, n = data.numEntries(); i < n; ++i) {
      obs = *data.get(i);
      hist.data_[hist.cache_.FindBin(x.getVal())] = data.weight();
    }
  }

  template <class Hist>
  static void run(Hist const& hist) {
    auto& bb = hist.bb_;
    if (!bb.init) return;
    RooAbsArg::setDirtyInhibit(true);
    const unsigned n = bb.use.size();
    for (unsigned j = 0; j < n; ++j) {
      unsigned i = bb.use[j];
      bb.dat[j] = hist.data_[i];
      bb.valsum[j] = hist.valsum_[i] * hist.cache_.GetWidth(i);
      bb.toterr[j] = hist.toterr_[i] * hist.cache_.GetWidth(i);
    }
    #pragma GCC ivdep
    for (unsigned j = 0; j < n; ++j) {
      double b = bb.toterr[j] + bb.valsum[j] / bb.toterr[j] - bb.gobs[j];
      double c = bb.valsum[j] - bb.dat[j] - (bb.valsum[j] / bb.toterr[j]) * bb.gobs[j];
      double root = -0.5 * (b + std::copysign(1.0, b) * std::sqrt(b * b - 4. * c));
      bb.res[j] = std::max(root, c / root);
    }
    for (unsigned j = 0; j < n; ++j) {
      if (hist.toterr_[bb.use[j]] > 0.) bb.push_res[j]->setVal(bb.res[j]);
    }
    RooAbsArg::setDirtyInhibit(false);
    for (auto* arg : bb.dirty_prop) arg->setValueDirty();
  }

  // The error propagator also exposes per-process shapes. The sum only
  // needs the total, so it can discard each shift after applying it.
  template <class Hist>
  static void applyShifts(Hist const& hist, bool wrappers = false) {
    constexpr bool sum = std::is_same_v<Hist, CMSHistSum>;
    for (unsigned j = 0; j < hist.bintypes_.size(); ++j) {
      auto const& types = hist.bintypes_[j];
      auto const& params = hist.vbinpars_[j];
      double& value = hist.cache_[j];
      value = hist.valsum_[j];
      if (types[0] == 0) continue;
      if (types[0] == 1) {
        double x = params[0]->getVal();
        value += hist.toterr_[j] * x;
        if constexpr (!sum) {
          if (wrappers) {
            for (unsigned i = 0; i < hist.vfuncs_.size(); ++i)
              hist.scaledbinmods_[i][j] = hist.binmods_[i][j] * x;
          }
        }
        continue;
      }
      for (unsigned i = 0; i < types.size(); ++i) {
        double shift;
        if (types[i] == 2) {
          // Poisson multiplier on the process yield
          double factor = params[i]->getVal() - 1.;
          if constexpr (sum) shift = factor * hist.compcache_[i][j];
          else shift = factor * hist.vfuncs_[i]->cache()[j];
        } else if (types[i] == 3) {
          // Gaussian addition to the yield
          double x = params[i]->getVal();
          if constexpr (sum) shift = x * hist.binerrors_[i][j];
          else shift = x * hist.vfuncs_[i]->errors()[j];
        } else {
          continue;
        }
        if constexpr (!sum) hist.scaledbinmods_[i][j] = shift;
        value += shift * hist.coeffvals_[i];
      }
    }
    hist.cache_.CropUnderflows();
    hist.binsentry_.reset();
  }

  template <class Hist>
  static void setAnalytic(Hist const& hist, bool enabled) {
    auto& bb = hist.bb_;
    if (bb.init == enabled) return;
    if (!enabled) {
      for (auto* var : bb.push_res) var->setConstant(false);
      bb.use.clear();
      bb.gobs.clear();
      bb.dirty_prop.clear();
      bb.push_res.clear();
    } else {
      if (hist.data_.empty()) return;
      for (unsigned j = 0; j < hist.bintypes_.size(); ++j) {
        if (hist.bintypes_[j][0] != 1) continue;
        auto* var = static_cast<RooRealVar*>(hist.vbinpars_[j][0]);
        if (var->isConstant()) continue;
        double observed = 0.;
        for (auto* arg : var->valueClients()) {
          if (arg == &hist || arg == &hist.binsentry_) continue;
          bb.dirty_prop.push_back(arg);
          if (auto* gauss = dynamic_cast<RooGaussian*>(arg)) {
            auto* gobs = dynamic_cast<RooAbsReal*>(gauss->findServer(TString(var->GetName()) + "_In"));
            if (gobs) observed = gobs->getVal();
          }
        }
        bb.use.push_back(j);
        bb.gobs.push_back(observed);
        bb.push_res.push_back(var);
        var->setConstant(true);
      }
      // Keep the set's pointer order and visit each client once. The
      // same list is traversed on every evaluation until the fit ends.
      auto& clients = bb.dirty_prop;
      std::sort(clients.begin(), clients.end(), std::less<RooAbsArg*>{});
      clients.erase(std::unique(clients.begin(), clients.end()), clients.end());
    }
    for (auto* v : {&bb.dat, &bb.valsum, &bb.toterr, &bb.res}) v->resize(bb.use.size());
    bb.init = enabled;
  }

  template <class Hist>
  static RooArgList* setupBinPars(Hist& hist, std::vector<CMSHistFunc const*> const& funcs, double poissonThreshold) {
    auto result = std::make_unique<RooArgList>();
    if (!hist.bintypes_.empty()) {
      std::cout << "setupBinPars() already called for " << hist.GetName() << "\n";
      return result.release();
    }
    hist.initialize();
    hist.updateCache();
    hist.bintypes_.resize(hist.valsum_.size(), std::vector<unsigned>(1, 0));

    // Preserve the rounding used by each class for the effective event count.
    auto roundCount = [](double x) -> double {
      if constexpr (std::is_same_v<Hist, CMSHistSum>) return static_cast<int>(x);
      return std::floor(x);
    };
    auto gaussian = [&](TString const& name, char const* label) {
      auto* var = new RooRealVar(name, "", 0., -7., 7.);
      std::cout << TString::Format("%s%s[%.2f,%.2f,%.2f] to be Gaussian constrained\n",
                                  label, var->GetName(), var->getVal(), var->getMin(), var->getMax());
      var->setAttribute("createGaussianConstraint");
      result->addOwned(*var);
      hist.binpars_.add(*var);
      return var;
    };

    std::cout << std::string(60, '=') << "\n";
    std::cout << "Analyzing bin errors for: " << hist.GetName() << "\n";
    std::cout << "Poisson cut-off: " << poissonThreshold << "\n";
    std::vector<unsigned> included;
    std::vector<std::string> skipped_procs;
    for (unsigned i = 0; i < funcs.size(); ++i) {
      if constexpr (std::is_same_v<Hist, CMSHistSum>) funcs[i]->updateCache();
      if (funcs[i]->attributes().count("skipForErrorSum")) {
        skipped_procs.push_back(funcs[i]->getStringAttribute("combine.process"));
      } else {
        included.push_back(i);
      }
    }
    if (!skipped_procs.empty()) {
      std::cout << "Processes excluded for sums:";
      for (auto &s: skipped_procs) std::cout << " " << s;
      std::cout << "\n";
    }
    std::cout << std::string(60, '=') << "\n";
    std::cout << TString::Format("%-10s %-15s %-15s %-30s\n", "Bin", "Contents", "Error", "Notes");

    for (unsigned j = 0; j < hist.valsum_.size(); ++j) {
      std::cout << TString::Format("%-10i %-15f %-15f %-30s\n", j, hist.valsum_[j], hist.toterr_[j], "total sum");
      double sub_sum = 0.;
      double sub_err = 0.;
      for (auto i : included) {
        sub_sum += funcs[i]->cache()[j] * hist.coeffvals_[i];
        sub_err += std::pow(funcs[i]->errors()[j] * hist.coeffvals_[i], 2.);
      }
      sub_err = std::sqrt(sub_err);
      if (!skipped_procs.empty()) {
        std::cout << TString::Format("%-10i %-15f %-15f %-30s\n", j, sub_sum, sub_err, "excluding marked processes");
      }

      if (sub_err <= 0.) {
        std::cout << TString::Format("  %-30s\n", "=> Error is zero, ignore");
        std::cout << std::string(60, '-') << "\n";
        continue;
      }

      double n = roundCount(0.5 + ((sub_sum * sub_sum) / (sub_err * sub_err)));
      double alpha = hist.valsum_[j] / n;
      std::cout << TString::Format(
          "%-10i %-15f %-15f %-30s\n", j, n, std::sqrt(n),
          TString::Format("Unweighted events, alpha=%f", alpha).Data());

      if (n <= poissonThreshold) {
        std::cout << TString::Format("  %-30s\n", "=> Number of weighted events is below Poisson threshold");

        hist.bintypes_[j].resize(funcs.size(), 4);

        for (unsigned i = 0; i < funcs.size(); ++i) {
          std::string proc =
              funcs[i]->stringAttributes().count("combine.process")
                  ? funcs[i]->getStringAttribute("combine.process")
                  : funcs[i]->GetName();
          double v_p = funcs[i]->cache()[j];
          double e_p = funcs[i]->errors()[j];
          std::cout << TString::Format("    %-20s %-15f %-15f %-30s\n", proc.c_str(), v_p, e_p, "");
          // relax the condition of v_p >= e_p slightly due to numerical rounding...
          // Possibilities:
          //    v_p = any   e_p <= 0       : skip
          //    v_p < 0     e_p > 0        : for now, skip but technically we should be able to handle this in the future
          //    v_p >= 0    e_p > v_p      : Create an additive gaussian constraint for this bin
          //    v_p > 0     0 < e_p <= v_p : do the poisson
          if (e_p <= 0.) {
            std::cout << TString::Format("      %-30s\n", "=> Error is zero, ignore");
            hist.bintypes_[j][i] = 4;
          } else if (v_p < 0. && e_p > 0.) {
            std::cout << TString::Format("      %-30s\n", "=> Cannot handle negative content, ignore");
            hist.bintypes_[j][i] = 4;
          } else if (v_p > 0. && e_p > 0. && v_p >= (e_p*0.999)) {
            double n_p_r = roundCount(0.5 + ((v_p * v_p) / (e_p * e_p)));
            double alpha_p_r = v_p / n_p_r;
            std::cout << TString::Format(
                "    %-20s %-15f %-15f %-30s\n", "", n_p_r, std::sqrt(n_p_r),
                TString::Format("Unweighted events, alpha=%f", alpha_p_r).Data());
            if (n_p_r <= poissonThreshold) {
              double sigma = 7.;
              double rmin = 0.5*ROOT::Math::chisquared_quantile(ROOT::Math::normal_cdf_c(sigma), n_p_r * 2.);
              double rmax = 0.5*ROOT::Math::chisquared_quantile(1. - ROOT::Math::normal_cdf_c(sigma), n_p_r * 2. + 2.);
              RooRealVar *var = new RooRealVar(TString::Format("%s_bin%i_%s", hist.GetName(), j, proc.c_str()), "", n_p_r, rmin, rmax);
              RooConstVar *cvar = new RooConstVar(TString::Format("%g", 1. / n_p_r), "", 1. / n_p_r);
              RooProduct *prod = new RooProduct(TString::Format("%s_prod", var->GetName()), "", RooArgList(*var, *cvar));
              RooArgSet ownedComps;
              ownedComps.add(*prod);
              ownedComps.add(*cvar);
              var->addOwnedComponents(ownedComps);
              var->setAttribute("createPoissonConstraint");
              result->addOwned(*var);
              hist.binpars_.add(*prod);

              std::cout << TString::Format(
                  "      => Product of %s[%.2f,%.2f,%.2f] and const [%.4f] to be Poisson constrained\n",
                  var->GetName(), var->getVal(), var->getMin(), var->getMax(), cvar->getVal());
              hist.bintypes_[j][i] = 2;
            } else {
              gaussian(TString::Format("%s_bin%i_%s", hist.GetName(), j, proc.c_str()), "      => Parameter ");
              hist.bintypes_[j][i] = 3;
            }
          } else if (v_p >= 0 && e_p > v_p) {
            gaussian(TString::Format("%s_bin%i_%s", hist.GetName(), j, proc.c_str()), "      => Poisson not viable, ");
            hist.bintypes_[j][i] = 3;
          } else {
            std::cout << "      => ERROR: shouldn't be here\n";
          }
          std::cout << "  " << std::string(58, '-') << "\n";

        }
      } else if (hist.toterr_[j] > 0.) {
        hist.bintypes_[j][0] = 1;
        auto* var = gaussian(TString::Format("%s_bin%i", hist.GetName(), j), "  => Total parameter ");
        var->setAttribute("forBarlowBeeston");
      }
      std::cout << std::string(60, '-') << "\n";
    }

    hist.binsentry_.addVars(hist.binpars_);
    hist.binsentry_.setValueDirty();
    linkBinPars(hist, hist.valsum_.size());
    return result.release();
  }
};

#endif
