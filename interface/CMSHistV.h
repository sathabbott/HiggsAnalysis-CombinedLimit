#ifndef CMSHistV_h
#define CMSHistV_h
#include <algorithm>
#include <vector>
#include "RooAbsData.h"
#include "RooArgSet.h"
#include "RooRealVar.h"

// Read the selected bins in data order, keeping gaps and repeated bins.
class CMSHistBins {
 public:
  template <class Histogram>
  void select(const RooAbsReal& observable, const RooAbsData& data,
              const Histogram& hist, bool includeZeroWeights) {
    blocks_.clear();
    nbins_ = 0;
    RooArgSet obs(observable);
    const RooRealVar& x = static_cast<const RooRealVar&>(*obs.first());
    for (int i = 0, n = data.numEntries(); i < n; ++i) {
      obs = *data.get(i);
      if (data.weight() == 0 && !includeZeroWeights) continue;
      const int idx = hist.FindBin(x.getVal());
      if (blocks_.empty() || idx != blocks_.back().first + blocks_.back().size)
        blocks_.push_back({idx, 1});
      else
        ++blocks_.back().size;
      ++nbins_;
    }
  }

  template <class Histogram>
  void fill(const Histogram& hist, std::vector<double>& out) const {
    out.resize(nbins_);
    if (blocks_.size() == 1) {
      std::copy_n(&hist.GetBinContent(blocks_.front().first), nbins_, out.begin());
      return;
    }
    auto dest = out.begin();
    for (const auto& block : blocks_) {
      // For short runs it costs more to call the bulk copy routine.
      if (block.size < 6) {
        for (int i = 0; i < block.size; ++i)
          *dest++ = hist.GetBinContent(block.first + i);
      } else {
        dest = std::copy_n(&hist.GetBinContent(block.first), block.size, dest);
      }
    }
  }

 private:
  struct Block {
    int first, size;
  };
  int nbins_ = 0;
  std::vector<Block> blocks_;
};

template <class T>
class CMSHistV {
 public:
  CMSHistV(const T& hpdf, const RooAbsData& data, bool includeZeroWeights = false)
      : hpdf_(hpdf) {
    hpdf.updateCache();
    bins_.select(hpdf.x_.arg(), data, hpdf.cache(), includeZeroWeights);
  }

  void fill(std::vector<double>& out) const {
    hpdf_.updateCache();
    bins_.fill(hpdf_.cache(), out);
  }

 private:
  const T& hpdf_;
  CMSHistBins bins_;
};

#endif
