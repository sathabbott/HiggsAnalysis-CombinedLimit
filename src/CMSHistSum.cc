#include "../interface/CMSHistSum.h"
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

bool CMSHistSum::enable_fast_vertical_ = false;

CMSHistSum::CMSHistSum() : initialized_(false), fast_mode_(0) {}

CMSHistSum::CMSHistSum(const char* name,
                                               const char* title,
                                               RooRealVar& x,
                                               RooArgList const& funcs,
                                               RooArgList const& coeffs)
    : RooAbsReal(name, title),
      x_("x", "", this, x),
      morphpars_("morphpars", "", this),
      coeffpars_("coeffpars", "", this),
      binpars_("binpars", "", this),
      n_procs_(0),
      n_morphs_(0),
      sentry_(TString(name) + "_sentry", ""),
      binsentry_(TString(name) + "_binsentry", ""),
      initialized_(false),
      analytic_bb_(false),
      fast_mode_(0),
      external_morphs_("external_morphs", "", this) {

  n_procs_ = funcs.getSize();
  assert(n_procs_ == coeffs.getSize());

  coeffpars_.add(coeffs);

  // Resize vectors
  binerrors_.resize(n_procs_);
  vtype_.resize(n_procs_);
  vsmooth_par_.resize(n_procs_);

  // First pass through the list of processes - we don't know the number of
  // vertical morphing parameters yet.
  std::map<std::string, RooRealVar const*> all_vmorphs;
  std::vector<std::map<std::string, int>> vmorph_idx_mapping(n_procs_);
  int n_storage = 0;
  for (int ip = 0; ip < n_procs_; ++ip) {
    CMSHistFunc const* func = dynamic_cast<CMSHistFunc const*>(funcs.at(ip));

    // Verify that each func does not use horizontal morphing or rebinning
    if (func->hmorphs_.getSize() > 0 || func->rebin_) {
      throw std::runtime_error("CMSHistSum does not support horizontal morphing or on-the-fly rebinning");
    }

    // Add this CMSHistFunc to vfuncstmp_ - this is not persisted but will be used to create bbb
    // parameters
    vfuncstmp_.push_back(func);

    // Need to initialize our cache_ with the correct binning
    if (ip == 0) {
      cache_ = func->cache();
      cache_.Clear();
    }

    // Determine the size we'll need for storage_
    n_storage += func->storage_.size();

    // Construct a list of the unique vertical morphing parameters and
    // make a per-process index of the local list positions of each vmorph
    for (int iv = 0; iv < func->vmorphs_.getSize(); ++iv) {
      RooRealVar const* rrv = static_cast<RooRealVar const*>(func->vmorphs_.at(iv));
      all_vmorphs[rrv->GetName()] = rrv;
      vmorph_idx_mapping[ip][rrv->GetName()] = iv;
    }

    // Copy bin errors, vtype and vsmooth_par
    binerrors_[ip] = func->binerrors_;
    vtype_[ip] = func->vtype_;
    vsmooth_par_[ip] = func->vsmooth_par_;
  }

  // Populate a list of the morphing parameter names,
  // and add each parameter to the RooListProxy
  std::vector<std::string> morph_names;
  for (auto const& it : all_vmorphs) {
    morph_names.push_back(it.first);
    morphpars_.add(*it.second);
  }

  // Now we know the number of morphing parameters
  n_morphs_ = morph_names.size();


  // Now we populate storage_, by stealing from each CMSHistFunc in turn
  storage_.clear();
  storage_.resize(n_storage);
  auto copy_it = storage_.begin();
  for (int ip = 0; ip < n_procs_; ++ip) {
    CMSHistFunc const* func = dynamic_cast<CMSHistFunc const*>(funcs.at(ip));
#if HFVERBOSE > 0
    std::cout << "Before copy: size = " << storage_.size() << ", distance = " << std::distance(storage_.begin(), copy_it) << "\n";
#endif
    copy_it = std::copy(func->storage_.begin(), func->storage_.end(), copy_it);
#if HFVERBOSE > 0
    std::cout << "After copy: size = " << storage_.size() << ", distance = " << std::distance(storage_.begin(), copy_it) << "\n";
#endif
  }

  // Next populate the storage_ index positions for fast lookup later
  process_fields_ = std::vector<int>(n_procs_, 0);
  vmorph_fields_ = std::vector<int>(n_procs_ * n_morphs_, -1);
  int current_proc = 0;
  for (int ip = 0; ip < n_procs_; ++ip) {
    process_fields_[ip] = current_proc;
    // current_proc += 1;
    for (int iv = 0; iv < n_morphs_; ++iv) {
      auto it = vmorph_idx_mapping[ip].find(morph_names[iv]);
      if (it != vmorph_idx_mapping[ip].end()) {
        // Position for this vmorph
        morphField(ip, iv) = current_proc + 1 + it->second * 2;
        // Convert to sum/diff
        unsigned idx = process_fields_[ip];
        unsigned idxLo = morphField(ip, iv) + 0;
        unsigned idxHi = morphField(ip, iv) + 1;
        FastTemplate lo = storage_[idxLo];
        FastTemplate hi = storage_[idxHi];
        if (vtype_[ip] == CMSHistFunc::VerticalSetting::QuadLinear) {
          hi.Subtract(storage_[idx]);
          lo.Subtract(storage_[idx]);
        } else if (vtype_[ip] == CMSHistFunc::VerticalSetting::LogQuadLinear) {
          hi.LogRatio(storage_[idx]);
          lo.LogRatio(storage_[idx]);
        }
        FastTemplate::SumDiff(hi, lo, storage_[idxLo], storage_[idxHi]);
      }
    }
    current_proc += (1 +vmorph_idx_mapping[ip].size() * 2);
  }

#if HFVERBOSE > 0
  std::cout << "FUNCTIONS\n";
  for (int ip = 0; ip < n_procs_; ++ip) {
    std::cout << ip << ": " << funcs.at(ip)->GetName() << std::endl;
  }
  std::cout << "MORPHS\n";
  for (int imorph = 0; imorph < n_morphs_; ++imorph) {
    std::cout << imorph << ": " << morph_names[imorph] << std::endl;
  }
  for (int ip = 0; ip < n_procs_; ++ip) {
    std::cout << TString::Format("%4i: %6i |", ip, process_fields_[ip]);
    for (int iv = 0; iv < n_morphs_; ++iv) {
      std::cout << TString::Format("%6i", morphField(ip, iv));
    }
    std::cout << std::endl;
  }
#endif

  // exit(0);
}

CMSHistSum::CMSHistSum(
    CMSHistSum const& other, const char* name)
    : RooAbsReal(other, name),
      x_("x", this, other.x_),
      morphpars_("morphpars", this, other.morphpars_),
      coeffpars_("coeffpars", this, other.coeffpars_),
      binpars_("binpars", this, other.binpars_),
      n_procs_(other.n_procs_),
      n_morphs_(other.n_morphs_),
      storage_(other.storage_),
      process_fields_(other.process_fields_),
      vmorph_fields_(other.vmorph_fields_),
      binerrors_(other.binerrors_),
      vtype_(other.vtype_),
      vsmooth_par_(other.vsmooth_par_),
      bintypes_(other.bintypes_),
      cache_(other.cache_),
      sentry_(name ? TString(name) + "_sentry" : TString(other.GetName())+"_sentry", ""),
      binsentry_(name ? TString(name) + "_binsentry" : TString(other.GetName())+"_binsentry", ""),
      initialized_(false),
      fast_mode_(0),
      external_morphs_("external_morphs", this, other.external_morphs_),
      external_morph_indices_(other.external_morph_indices_)
{
      initialize();
}

void CMSHistSum::initialize() const {
  if (initialized_) return;
  sentry_.SetName(TString(this->GetName()) + "_sentry");
  binsentry_.SetName(TString(this->GetName()) + "_binsentry");

#if HFVERBOSE > 0
  std::cout << "Initializing vectors\n";
#endif

  vmorphpars_.resize(n_morphs_);
  vcoeffpars_.resize(n_procs_);
  compcache_.resize(n_procs_);

  for (int ip = 0; ip < n_procs_; ++ip) {
    vcoeffpars_[ip] = dynamic_cast<RooAbsReal const*>(coeffpars_.at(ip));
    compcache_[ip] = cache_;
    compcache_[ip].Clear();
  }
  for (int iv = 0; iv < n_morphs_; ++iv) {
    vmorphpars_[iv] = dynamic_cast<RooAbsReal const*>(morphpars_.at(iv));
  }

  unsigned nb = cache_.size();
  AutoMCStats::linkBinPars(*this, nb);

  valsum_ = cache_;
  staging_ = cache_;
  valsum_.Clear();
  cache_.Clear();
  staging_.Clear();
  err2sum_.resize(nb, 0.);
  toterr_.resize(nb, 0.);
  binmods_.resize(n_procs_, std::vector<double>(nb, 0.));
  scaledbinmods_.resize(n_procs_, std::vector<double>(nb, 0.));
  coeffvals_.resize(n_procs_, 0.);

  sentry_.addVars(morphpars_);
  sentry_.addVars(coeffpars_);
  binsentry_.addVars(binpars_);

  for (const auto* morph : external_morphs_) {
    RooArgSet* deps = morph->getParameters({*x_});
    sentry_.addVars(*deps);
    delete deps;
  }

  sentry_.setValueDirty();
  binsentry_.setValueDirty();

  initialized_ = true;
}

void CMSHistSum::updateMorphs() const {
  // set up pointers ahead of time for quick loop
  std::vector<CMSExternalMorph*> process_morphs(compcache_.size(), nullptr);
  // if any external morphs are dirty, disable fast_mode_
  for(size_t i=0; i < external_morph_indices_.size(); ++i) {
    auto* morph = static_cast<CMSExternalMorph*>(external_morphs_.at(i));
    process_morphs[external_morph_indices_[i]] = morph;
    if (morph->hasChanged()) {
      fast_mode_ = 0;
    }
  }
  // If we're not in fast mode, need to reset all the compcache_
  #if HFVERBOSE > 0
  std::cout << "fast_mode_ = " << fast_mode_ << std::endl;
  #endif
  for (unsigned ip = 0; ip < compcache_.size(); ++ip) {
    if (fast_mode_ == 0) {
      compcache_[ip].CopyValues(storage_[process_fields_[ip]]);
      if ( process_morphs[ip] != nullptr ) {
        auto& extdata = process_morphs[ip]->batchGetBinValues();
        for(size_t ibin=0; ibin<extdata.size(); ++ibin) {
          compcache_[ip][ibin] *= extdata[ibin];
        }
      }
      if (vtype_[ip] == CMSHistFunc::VerticalSetting::LogQuadLinear) {
        compcache_[ip].Log();
      }
    }
  }
  int n_morphs = vmorphpars_.size();

  if (vertical_prev_vals_.size() == 0) {
    vertical_prev_vals_.resize(n_morphs);
  }
  // Loop through vmorphs
  for (unsigned iv = 0; iv < vmorphpars_.size(); ++iv) {
    double x = vmorphpars_[iv]->getVal();
    if (fast_mode_ == 1 && (x == vertical_prev_vals_[iv])) {
      #if HFVERBOSE > 0
      std::cout << "Skipping " << vmorphpars_[iv]->GetName() << ", prev = now = " << x << std::endl;
      #endif
      continue;
    }
    #if HFVERBOSE > 0
    if (fast_mode_ == 1) {
      std::cout << "Updating " << vmorphpars_[iv]->GetName() << ", prev =  " << vertical_prev_vals_[iv] << ", now = " << x << std::endl;
    }
    #endif


    // If in fast made, check if the value has changed since the last eval,
    // and if it hasn't, skip it

    // For each vmorph need to know the list of processes we apply to
    for (unsigned ip = 0; ip < compcache_.size(); ++ip) {
      int code = vmorph_fields_[ip * n_morphs + iv];
      if (code == -1) continue;
      if (fast_mode_ == 1) {
        double xold = vertical_prev_vals_[iv];
        compcache_[ip].DiffMeld(storage_[code + 1], storage_[code + 0], 0.5*x, smoothStepFunc(x, ip), 0.5*xold, smoothStepFunc(xold, ip));
      } else {
        compcache_[ip].Meld(storage_[code + 1], storage_[code + 0], 0.5*x, smoothStepFunc(x, ip));
      }
    }
    vertical_prev_vals_[iv] = x;
  }

  if (enable_fast_vertical_) fast_mode_ = 1;
}

inline double CMSHistSum::smoothStepFunc(double x, int const& ip) const {
  if (fabs(x) >= vsmooth_par_[ip]) return x > 0 ? +1 : -1;
  double xnorm = x / vsmooth_par_[ip];
  double xnorm2 = xnorm * xnorm;
  return 0.125 * xnorm * (xnorm2 * (3. * xnorm2 - 10.) + 15);
}


void CMSHistSum::updateCache() const {
  initialize();

#if HFVERBOSE > 0
  std::cout << "Sentry: " << sentry_.good() << "\n";
#endif
  if (!sentry_.good()) {
    #if HFVERBOSE > 0
      std::cout << "Calling updateMorphs\n";
    #endif
    updateMorphs();
    for (unsigned i = 0; i < vcoeffpars_.size(); ++i) {
      // vfuncs_[i]->updateCache();
      coeffvals_[i] = vcoeffpars_[i]->getVal();
    }
    #if HFVERBOSE > 0
      std::cout << "Updated coeffs\n";
    #endif

    valsum_.Clear();
    std::fill(err2sum_.begin(), err2sum_.end(), 0.);
    for (unsigned i = 0; i < vcoeffpars_.size(); ++i) {
      staging_ = compcache_[i];
      if (vtype_[i] == CMSHistFunc::VerticalSetting::LogQuadLinear) {
        staging_.Exp();
        staging_.Scale(storage_[process_fields_[i]].Integral() / staging_.Integral());
      }
      staging_.CropUnderflows();
      vectorized::mul_add(valsum_.size(), coeffvals_[i], &(staging_[0]), &valsum_[0]);
      vectorized::mul_add_sqr(valsum_.size(), coeffvals_[i], &(binerrors_[i][0]), &err2sum_[0]);
    }
    vectorized::sqrt(valsum_.size(), &err2sum_[0], &toterr_[0]);
    cache_ = valsum_;
    #if HFVERBOSE > 0
      std::cout << "Updated cache\n";
    #endif
    sentry_.reset();
    binsentry_.setValueDirty();
  }


  if (!binsentry_.good()) {
    #if HFVERBOSE > 0
      std::cout << "Calling runBarlowBeeston\n";
    #endif
    runBarlowBeeston();
    // bintypes might have size == 0 if we never ran setupBinPars()
    #if HFVERBOSE > 0
      std::cout << "Assigning bin shifts\n";
    #endif
    for (unsigned j = 0; j < bintypes_.size(); ++j) {
      cache_[j] = valsum_[j];
      if (bintypes_[j][0] == 0) {
        continue;
      } else if (bintypes_[j][0] == 1) {
        double x = vbinpars_[j][0]->getVal();
        cache_[j] += toterr_[j] * x;
      } else {
        for (unsigned i = 0; i < bintypes_[j].size(); ++i) {
          if (bintypes_[j][i] == 2) {
            // Poisson: this is a multiplier on the process yield
            scaledbinmods_[i][j] = ((vbinpars_[j][i]->getVal() - 1.) *
                 compcache_[i][j]);
            cache_[j] += (scaledbinmods_[i][j] * coeffvals_[i]);
          } else if (bintypes_[j][i] == 3) {
            // Gaussian This is the addition of the scaled error
            scaledbinmods_[i][j] = vbinpars_[j][i]->getVal() * binerrors_[i][j];
            cache_[j] += (scaledbinmods_[i][j] * coeffvals_[i]);
          }
        }
      }
    }
    #if HFVERBOSE > 0
      std::cout << "Done assigning bin shifts\n";
    #endif
    cache_.CropUnderflows();
    binsentry_.reset();
  }
}

void CMSHistSum::runBarlowBeeston() const {
  AutoMCStats::run(*this);
}

void CMSHistSum::setAnalyticBarlowBeeston(bool flag) const {
  AutoMCStats::setAnalytic(*this, flag);
}

RooArgList* CMSHistSum::setupBinPars(double poissonThreshold) {
  return AutoMCStats::setupBinPars(*this, vfuncstmp_, poissonThreshold);
}


std::unique_ptr<RooArgSet> CMSHistSum::getSentryArgs() const {
  // We can do this without initialising because we're going to hand over
  // the sentry directly
  sentry_.SetName(TString(this->GetName()) + "_sentry");
  binsentry_.SetName(TString(this->GetName()) + "_binsentry");
  std::unique_ptr<RooArgSet> args(new RooArgSet(sentry_, binsentry_));
  return args;
}

Double_t CMSHistSum::evaluate() const {
  updateCache();
  return cache().GetAt(x_);
}

std::map<std::string, Double_t> CMSHistSum::getProcessNorms() const {
  std::map<std::string, Double_t> vals_;
  initialize();
  if (!sentry_.good()) {
    updateMorphs();

    for (unsigned i = 0; i < vcoeffpars_.size(); ++i) {
      Double_t coeffval = vcoeffpars_[i]->getVal();    

      staging_ = compcache_[i];
      if (vtype_[i] == CMSHistFunc::VerticalSetting::LogQuadLinear) {
        staging_.Exp();
      }
      staging_.CropUnderflows();

      double const * valarray = &(staging_[0]);
      Double_t valsum = 0;
      for(unsigned j=0; j < valsum_.size(); ++j ){
        valsum += coeffval * valarray[j];
      }

      vals_[vcoeffpars_[i]->GetName()] = valsum;
    }
  }
  return vals_;
}

void CMSHistSum::printMultiline(std::ostream& os, Int_t contents, Bool_t verbose,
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

Int_t CMSHistSum::getAnalyticalIntegral(RooArgSet& allVars,
                                         RooArgSet& analVars,
                                         const char* /*rangeName*/) const {
  if (matchArgs(allVars, analVars, x_)) return 1;
  return 0;
}

Double_t CMSHistSum::analyticalIntegral(Int_t code,
                                         const char* rangeName) const {
  // TODO: check how RooHistFunc handles ranges that splice bins
  switch (code) {
    case 1: {
      updateCache();
      return cache().IntegralWidth();
    }
  }

  assert(0);
  return 0;
}

void CMSHistSum::setData(RooAbsData const& data) const {
  AutoMCStats::setData(*this, data);
}

void CMSHistSum::EnableFastVertical() {
  enable_fast_vertical_ = true;
}

void CMSHistSum::injectExternalMorph(int idx, CMSExternalMorph& morph) {
  if ( idx >= coeffpars_.getSize() ) {
    throw std::runtime_error("Process index larger than number of processes in CMSHistSum");
  }
  if ( morph.batchGetBinValues().size() != cache_.size() ) {
    throw std::runtime_error("Mismatched binning between external morph and CMSHistSum");
    // equal edges are user responsibility for now
  }

  for (auto other_idx : external_morph_indices_) {
    if ( idx == other_idx ) {
      external_morphs_.replace(external_morphs_[idx], morph);
      return;
    }
  }
  external_morph_indices_.push_back(idx);
  external_morphs_.add(morph);
}

#undef HFVERBOSE

