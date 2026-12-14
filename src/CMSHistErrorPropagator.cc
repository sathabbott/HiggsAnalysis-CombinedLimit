#include "../interface/CMSHistErrorPropagator.h"
#include "../interface/CMSHistFuncWrapper.h"
#include <stdexcept>
#include <vector>
#include <ostream>
#include <memory>
#include "AutoMCStats.h"
#include "RooRealProxy.h"
#include "RooArgSet.h"
#include "RooAbsReal.h"
#include "RooAbsData.h"
#include "RooProduct.h"
#include "vectorized.h"

#define HFVERBOSE 0

CMSHistErrorPropagator::CMSHistErrorPropagator() : initialized_(false) {}

CMSHistErrorPropagator::CMSHistErrorPropagator(const char* name,
                                               const char* title,
                                               RooRealVar& x,
                                               RooArgList const& funcs,
                                               RooArgList const& coeffs)
    : RooAbsReal(name, title),
      x_("x", "", this, x),
      funcs_("funcs", "", this),
      coeffs_("coeffs", "", this),
      binpars_("binpars", "", this),
      sentry_(TString(name) + "_sentry", ""),
      binsentry_(TString(name) + "_binsentry", ""),
      initialized_(false),
      last_eval_(-1) {
  funcs_.add(funcs);
  coeffs_.add(coeffs);
}

CMSHistErrorPropagator::CMSHistErrorPropagator(
    CMSHistErrorPropagator const& other, const char* name)
    : RooAbsReal(other, name),
      x_("x", this, other.x_),
      funcs_("funcs", this, other.funcs_),
      coeffs_("coeffs", this, other.coeffs_),
      binpars_("binpars", this, other.binpars_),
      bintypes_(other.bintypes_),
      sentry_(name ? TString(name) + "_sentry" : TString(other.GetName())+"_sentry", ""),
      binsentry_(name ? TString(name) + "_binsentry" : TString(other.GetName())+"_binsentry", ""),
      initialized_(false),
      last_eval_(-1) {
}

void CMSHistErrorPropagator::initialize() const {
  if (initialized_) return;
  sentry_.SetName(TString(this->GetName()) + "_sentry");
  binsentry_.SetName(TString(this->GetName()) + "_binsentry");
#if HFVERBOSE > 0
  std::cout << "Initializing vectors\n";
#endif
  unsigned nf = funcs_.getSize();
  vfuncs_.resize(nf);
  vcoeffs_.resize(nf);
  for (unsigned i = 0; i < nf; ++i) {
    vfuncs_[i] = dynamic_cast<CMSHistFunc const*>(funcs_.at(i));
    vcoeffs_[i] = dynamic_cast<RooAbsReal const*>(coeffs_.at(i));
    auto sargs = vfuncs_[i]->getSentryArgs();
    sentry_.addVars(*sargs);
  }
  unsigned nb = vfuncs_[0]->cache().size();
  AutoMCStats::linkBinPars(*this, nb);
  valsum_ = vfuncs_[0]->cache();
  valsum_.Clear();
  cache_ = vfuncs_[0]->cache();
  cache_.Clear();
  err2sum_.resize(nb, 0.);
  toterr_.resize(nb, 0.);
  binmods_.resize(nf, std::vector<double>(nb, 0.));
  scaledbinmods_.resize(nf, std::vector<double>(nb, 0.));
  coeffvals_.resize(nf, 0.);

  sentry_.addVars(coeffs_);
  binsentry_.addVars(binpars_);

  sentry_.setValueDirty();
  binsentry_.setValueDirty();

  initialized_ = true;
}


void CMSHistErrorPropagator::updateCache(int eval) const {
  initialize();

#if HFVERBOSE > 0
  std::cout << "Sentry: " << sentry_.good() << "\n";
#endif
  if (!sentry_.good() || eval != last_eval_) {
    for (unsigned i = 0; i < vfuncs_.size(); ++i) {
      vfuncs_[i]->updateCache();
      coeffvals_[i] = vcoeffs_[i]->getVal();
    }

    valsum_.Clear();
    std::fill(err2sum_.begin(), err2sum_.end(), 0.);
    for (unsigned i = 0; i < vfuncs_.size(); ++i) {
      vectorized::mul_add(valsum_.size(), coeffvals_[i], &(vfuncs_[i]->cache()[0]), &valsum_[0]);
      vectorized::mul_add_sqr(valsum_.size(), coeffvals_[i], &(vfuncs_[i]->errors()[0]), &err2sum_[0]);
    }
    vectorized::sqrt(valsum_.size(), &err2sum_[0], &toterr_[0]);
    cache_ = valsum_;

    if (eval == 0 && bintypes_.size()) {
      for (unsigned j = 0; j < valsum_.size(); ++j) {
        if (bintypes_[j][0] == 1) {
#if HFVERBOSE > 1
          std::cout << "Bin " << j << "\n";
          printf(" | %.6f/%.6f/%.6f\n", valsum_[j], err2sum_[j], toterr_[j]);
#endif
          for (unsigned i = 0; i < vfuncs_.size(); ++i) {
            if (err2sum_[j] > 0. && coeffvals_[i] > 0.) {
              double e =  vfuncs_[i]->errors()[j] * coeffvals_[i];
              binmods_[i][j] = (toterr_[j] *  e * e) / (err2sum_[j] * coeffvals_[i]);
            } else {
              binmods_[i][j] = 0.;
            }
#if HFVERBOSE > 1
            printf("%.6f   ", binmods_[i][j]);
#endif
          }
#if HFVERBOSE > 1
          printf("\n");
#endif
        }
      }
    }


    sentry_.reset();
    binsentry_.setValueDirty();
  }


  if (!binsentry_.good() || eval != last_eval_) {
    runBarlowBeeston();
    // bintypes might have size == 0 if we never ran setupBinPars()
    for (unsigned j = 0; j < bintypes_.size(); ++j) {
      cache_[j] = valsum_[j];
      if (bintypes_[j][0] == 0) {
        continue;
      } else if (bintypes_[j][0] == 1) {
        double x = vbinpars_[j][0]->getVal();
        cache_[j] += toterr_[j] * x;
        // Only fill the scaledbinmods if we're in eval == 0 mode (i.e. need to
        // propagate to wrappers)
        if (eval == 0) {
          for (unsigned i = 0; i < vfuncs_.size(); ++i) {
            scaledbinmods_[i][j] = binmods_[i][j] * x;
          }
        }
      } else {
        for (unsigned i = 0; i < bintypes_[j].size(); ++i) {
          if (bintypes_[j][i] == 2) {
            // Poisson: this is a multiplier on the process yield
            scaledbinmods_[i][j] = ((vbinpars_[j][i]->getVal() - 1.) *
                 vfuncs_[i]->cache()[j]);
            cache_[j] += (scaledbinmods_[i][j] * coeffvals_[i]);
          } else if (bintypes_[j][i] == 3) {
            // Gaussian This is the addition of the scaled error
            scaledbinmods_[i][j] = vbinpars_[j][i]->getVal() * vfuncs_[i]->errors()[j];
            cache_[j] += (scaledbinmods_[i][j] * coeffvals_[i]);
          }
        }
      }
    }
    cache_.CropUnderflows();
    binsentry_.reset();
  }

  last_eval_ = eval;
}

void CMSHistErrorPropagator::runBarlowBeeston() const {
  AutoMCStats::run(*this);
}

void CMSHistErrorPropagator::setAnalyticBarlowBeeston(bool flag) const {
  AutoMCStats::setAnalytic(*this, flag);
}

RooArgList* CMSHistErrorPropagator::setupBinPars(double poissonThreshold) {
  return AutoMCStats::setupBinPars(*this, vfuncs_, poissonThreshold);
}


void CMSHistErrorPropagator::applyErrorShifts(unsigned idx,
                                              FastHisto const& nominal,
                                              FastHisto& result) {
  // We can skip the whole evaluation if there's nothing to evaluate
  // if (bintypes_.size() == 0) return;
  // std::cout << "Start of function\n";
  updateCache(0);
  for (unsigned i = 0; i < result.size(); ++i) {
    result[i] = nominal[i] + scaledbinmods_[idx][i];
  }
}

std::unique_ptr<RooArgSet> CMSHistErrorPropagator::getSentryArgs() const {
  // We can do this without initialising because we're going to hand over
  // the sentry directly
  sentry_.SetName(TString(this->GetName()) + "_sentry");
  binsentry_.SetName(TString(this->GetName()) + "_binsentry");
  std::unique_ptr<RooArgSet> args(new RooArgSet(sentry_, binsentry_));
  return args;
}

Double_t CMSHistErrorPropagator::evaluate() const {
  updateCache(1);
  return cache().GetAt(x_);
}


void CMSHistErrorPropagator::printMultiline(std::ostream& os, Int_t contents, Bool_t verbose,
                    TString indent) const {
  RooAbsReal::printMultiline(os, contents, verbose, indent);
  updateCache();
  if (bintypes_.size()) {
    std::cout << ">> Bin types are:\n";
    for (unsigned j = 0; j < bintypes_.size(); ++j) {
      std::cout << ">> " << j << ":";
      for (unsigned i = 0; i < bintypes_[j].size(); ++i) {
        std::cout << " " << bintypes_[j][i];
      }
      std::cout << "\n";
    }
  }
  std::cout << ">> Current cache:\n";
  valsum_.Dump();
  std::cout << ">> Current cache (bin scaled):\n";
  cache_.Dump();
  std::cout << ">> Sentry: " << sentry_.good() << "\n";
  sentry_.Print("v");

}

Int_t CMSHistErrorPropagator::getAnalyticalIntegral(RooArgSet& allVars,
                                         RooArgSet& analVars,
                                         const char* /*rangeName*/) const {
  if (matchArgs(allVars, analVars, x_)) return 1;
  return 0;
}

Double_t CMSHistErrorPropagator::analyticalIntegral(Int_t code,
                                         const char* rangeName) const {
  // TODO: check how RooHistFunc handles ranges that splice bins
  switch (code) {
    case 1: {
      updateCache(1);
      return cache().IntegralWidth();
    }
  }

  assert(0);
  return 0;
}

void CMSHistErrorPropagator::setData(RooAbsData const& data) const {
  AutoMCStats::setData(*this, data);
}

RooArgList CMSHistErrorPropagator::wrapperList() const {
  RooArgList result;
  for (int i = 0; i < funcs_.getSize(); ++i) {
    CMSHistFunc const* hf = dynamic_cast<CMSHistFunc const*>(funcs_.at(i));
    if (hf) {
      CMSHistFuncWrapper const* wrapper = hf->wrapper();
      if (wrapper) result.add(*wrapper);
    }
  }
  return result;
}

std::map<std::string, Double_t> CMSHistErrorPropagator::getProcessNorms() const {

      std::map<std::string, Double_t> vals_;
      RooArgList clist(coefList());
      RooArgList plist(funcList());
      /*if (plist.getSize() == 1) {
         CMSHistErrorPropagator *err = dynamic_cast<CMSHistErrorPropagator*>(plist.at(0));
         if (err) {
           clist.removeAll();
           plist.removeAll();
           clist.add(err->coefList());
           plist.add(err->wrapperList());
         }
      }
      */
      for (int i = 0, n = clist.getSize(); i < n; ++i) {
        RooAbsReal *coeff = (RooAbsReal *) clist.at(i);
        std::string coeffName = coeff->GetName();
        RooAbsReal* shape = (RooAbsReal*)plist.at(i);
        std::unique_ptr<RooArgSet> myobs(shape->getObservables(*x_));
        TString normProdName = TString::Format("%s", coeff->GetName());
        RooAbsReal * normProd = nullptr;
        if (coeff->ownedComponents()) {
          normProd = dynamic_cast<RooAbsReal*>(coeff->ownedComponents()->find(normProdName));
        }
        if (!normProd) {
          RooAbsReal* integral = shape->createIntegral(*myobs);
      	  RooArgList normProdInputs;
      	  normProdInputs.add(*integral);
      	  normProdInputs.add(*coeff);
          normProd = new RooProduct(normProdName, "", normProdInputs);
          normProd->addOwnedComponents(normProdInputs);
        }
        vals_[normProdName.Data()] = normProd->getVal();
      }
      return vals_;
}
#undef HFVERBOSE

