#include "../interface/FitDiagnostics.h"
#include "RooMinimizer.h"
#include "RooRealVar.h"
#include "RooArgSet.h"
#include "RooRandom.h"
#include "RooDataSet.h"
#include "RooDataHist.h"
#include "RooFitResult.h"
#include "RooFit.h"
#include "RooSimultaneous.h"
#include "RooCategory.h"
#include "RooAddPdf.h"
#include "RooRealSumPdf.h"
#include "RooProdPdf.h"
#include "RooConstVar.h"
#include "RooPlot.h"
#include "RooTrace.h"
#include <RooMinimizer.h>
#include "TCanvas.h"
#include "TStyle.h"
#include "TH2.h"
#include "TFile.h"
#include <RooStats/ModelConfig.h>
#include "../interface/CMSHistErrorPropagator.h"
#include "../interface/CMSHistFuncWrapper.h"
#include "../interface/Combine.h"
#include "../interface/Significance.h"
#include "../interface/ProfiledLikelihoodRatioTestStatExt.h"
#include "../interface/CloseCoutSentry.h"
#include "../interface/CascadeMinimizer.h"
#include "../interface/utils.h"
#include "../interface/CombineLogger.h"
#include "../interface/RobustHesse.h"
#include "../interface/ProfilingTools.h"

#include <Math/MinimizerOptions.h>

#include <iomanip>
using namespace RooStats;

std::string FitDiagnostics::name_ = "";
std::string FitDiagnostics::massName_ = "";
std::string FitDiagnostics::toyName_ = "";
std::string FitDiagnostics::minos_ = "poi";
std::string FitDiagnostics::out_ = ".";
bool        FitDiagnostics::makePlots_ = false;
float       FitDiagnostics::rebinFactor_ = 1.0;
int         FitDiagnostics::numToysForShapes_ = 200;
std::string FitDiagnostics::signalPdfNames_     = "shapeSig*";
std::string FitDiagnostics::filterString_     = "";
std::string FitDiagnostics::backgroundPdfNames_ = "shapeBkg*";
bool        FitDiagnostics::saveNormalizations_ = false;
bool        FitDiagnostics::savePredictionsPerToy_ = false;
bool        FitDiagnostics::oldNormNames_ = false;
bool        FitDiagnostics::saveShapes_ = false;
bool        FitDiagnostics::saveOverallShapes_ = false;
bool        FitDiagnostics::saveWithUncertainties_ = false;
bool        FitDiagnostics::justFit_ = false;
bool        FitDiagnostics::skipBOnlyFit_ = false;
bool        FitDiagnostics::skipSBFit_ = false;
bool        FitDiagnostics::noErrors_ = false;
bool        FitDiagnostics::reuseParams_ = false;
bool        FitDiagnostics::customStartingPoint_ = false;
bool        FitDiagnostics::robustHesse_ = false;
bool        FitDiagnostics::saveWithUncertsRequested_=false;
bool        FitDiagnostics::ignoreCovWarning_=false;


FitDiagnostics::FitDiagnostics() : FitterAlgoBase("FitDiagnostics specific options")
{
    options_.add_options()
        ("minos",              	boost::program_options::value<std::string>(&minos_)->default_value(minos_), "Compute MINOS errors for: 'none', 'poi', 'all'")
        ("noErrors",  	       	"Don't compute uncertainties on the best fit value. Best if using toys (-t N) to evaluate distributions of results")
        ("out",                	boost::program_options::value<std::string>(&out_)->default_value(out_), "Directory to put the diagnostics output file in")
        ("plots",              	"Make pre/post-fit RooPlots of 1D distributions of observables and fitted models")
        ("rebinFactor",        	boost::program_options::value<float>(&rebinFactor_)->default_value(rebinFactor_), "Rebin by this factor before plotting (does not affect fitting!)")
        ("signalPdfNames",     	boost::program_options::value<std::string>(&signalPdfNames_)->default_value(signalPdfNames_), "Names of signal pdfs in plots (separated by ',')")
        ("backgroundPdfNames", 	boost::program_options::value<std::string>(&backgroundPdfNames_)->default_value(backgroundPdfNames_), "Names of background pdfs in plots (separated by ',')")
        ("saveNormalizations",  "Save post-fit normalizations RooArgSet (single toy only)")
        ("savePredictionsPerToy",  "Save post-fit normalizations and shapes per toy")
        ("oldNormNames",  	"Name the normalizations as in the workspace, and not as channel/process")
        ("saveShapes",  	"Save pre and post-fit distributions as TH1 in fitDiagnostics.root")
        ("saveWithUncertainties",  "Save also pre/post-fit uncertainties on the shapes and normalizations (from resampling the covariance matrix)")
        ("saveOverallShapes",  "Save total shapes (and covariance if used with --saveWithUncertainties), ie will produce TH1 (TH2) merging bins across all channels")
        ("numToysForShapes", 	boost::program_options::value<int>(&numToysForShapes_)->default_value(numToysForShapes_),  "Choose number of toys for re-sampling of the covariance (for shapes with uncertainties)")
        ("filterString",	boost::program_options::value<std::string>(&filterString_)->default_value(filterString_), "Filter to search for when making covariance and shapes")
        ("justFit",  		"Just do the S+B fit, don't do the B-only one, don't save output file")
        ("robustHesse",  boost::program_options::value<bool>(&robustHesse_)->default_value(robustHesse_),  "Use a more robust calculation of the hessian/covariance matrix")
        ("skipBOnlyFit",  	"Skip the B-only fit (do only the S+B fit)")
        ("skipSBFit",  	"Skip the S+B fit (do only the B-only fit)")
        ("initFromBonly",  	"Use the values of the nuisance parameters from the background only fit as the starting point for the s+b fit. Can help fit convergence")
        ("customStartingPoint", "Don't set the first POI to 0 for the background-only fit. Instead if using this option, the parameter will be fixed to its default value, which can be set with the --setParameters option.")
        ("ignoreCovWarning",    "Override the default behaviour of saveWithUncertainties being ignored if the covariance matrix is not accurate.")
   ;

    // setup a few defaults
    currentToy_=0; nToys=0; fitStatus_=0; mu_=0; muLoErr_=0; muHiErr_=0; numbadnll_=-1; nll_nll0_=-1; nll_bonly_=-1; nll_sb_=-1;
    overallBins_=0; overallNorms_=0,overallNuis_=0,overallCons_=0;
}

FitDiagnostics::~FitDiagnostics(){
   // delete the Arrays used to fill the trees;
   delete globalObservables_;
   delete nuisanceParameters_;
   delete processNormalizations_;
   delete processNormalizationsShapes_;
}

void FitDiagnostics::setToyNumber(const int iToy){
	currentToy_ = iToy;
}
void FitDiagnostics::setNToys(const int iToy){
	nToys = iToy;
}
void FitDiagnostics::applyOptions(const boost::program_options::variables_map &vm) 
{
    applyOptionsBase(vm);
    makePlots_ = vm.count("plots");
    name_ = vm["name"].as<std::string>();
    massName_ = vm["massName"].as<std::string>();
    toyName_ = vm["toyName"].as<std::string>();
    saveOverallShapes_  = vm.count("saveOverallShapes");
    saveShapes_  = saveOverallShapes_ || vm.count("saveShapes");
    saveNormalizations_  = saveShapes_ || vm.count("saveNormalizations");
    savePredictionsPerToy_ = vm.count("savePredictionsPerToy");
    oldNormNames_  = vm.count("oldNormNames");
    saveWithUncertainties_  = vm.count("saveWithUncertainties");
    saveWithUncertsRequested_ = saveWithUncertainties_;
    justFit_  = vm.count("justFit");
    skipBOnlyFit_ = vm.count("skipBOnlyFit");
    skipSBFit_ = vm.count("skipSBFit");
    noErrors_ = vm.count("noErrors");
    reuseParams_ = vm.count("initFromBonly");
    customStartingPoint_ = vm.count("customStartingPoint");
    ignoreCovWarning_ = vm.count("ignoreCovWarning");
     
    if (justFit_) { out_ = "none"; makePlots_ = false; savePredictionsPerToy_ = false; saveNormalizations_ = false; reuseParams_ = false, skipBOnlyFit_ = true; skipSBFit_ = false; }
}

bool FitDiagnostics::runSpecific(RooWorkspace *w, RooStats::ModelConfig *mc_s, RooStats::ModelConfig *mc_b, RooAbsData &data, double &limit, double &limitErr, const double *hint) {

  if (reuseParams_ && minos_!="none"){
	std::cout << "Cannot re-use b-only fit parameters when running minos. Parameters will be reset when running S+B fit"<<std::endl;
	reuseParams_=false;
  }

  if (!justFit_ && out_ != "none"){
	if (currentToy_ < 1){
		const bool longName = runtimedef::get(std::string("longName"));
		std::string fdname(out_+"/fitDiagnostics"+name_);
		if (longName)
			fdname += "."+massName_+toyName_+"root";
		else
			fdname += ".root";
		fitOut.reset(TFile::Open(fdname.c_str(), "RECREATE")); 
		createFitResultTrees(*mc_s,withSystematics,savePredictionsPerToy_);
	}
  }

  RooRealVar *r = dynamic_cast<RooRealVar *>(mc_s->GetParametersOfInterest()->first());
  TCanvas *c1 = 0;
  if (makePlots_) {
      utils::tdrStyle();
      c1 = new TCanvas("c1","c1");
  }


  if ( currentToy_ > 1 && (saveShapes_) ) {
      //std::cerr << " ERROR, cannot use saveShapes  with > 1 toy dataset, \n you should run multiple times with -t 1 using random seeds (-s -1) or remove those options." << std::endl;
      CombineLogger::instance().log("FitDiagnostics.cc",__LINE__,"[ERROR] cannot use saveShapes with > 1 toy dataset, \n you should run multiple times with -t 1 using random seeds (-s -1) or remove the saveShapes option",__func__);
      assert(0);
  }

  // Determine pre-fit values of nuisance parameters
  // if (currentToy_ < 1){
    const RooArgSet *nuis      = mc_s->GetNuisanceParameters();
    const RooArgSet *globalObs = mc_s->GetGlobalObservables();
    if (!justFit_ && nuis && globalObs ) {
      std::unique_ptr<RooAbsPdf> nuisancePdf(utils::makeNuisancePdf(*mc_s));
      w->loadSnapshot("toyGenSnapshot");
      r->setVal(preFitValue_);
      if (saveNormalizations_) {
          RooArgSet *norms = new RooArgSet();
          norms->setName("norm_prefit");
          ToySampler sampler(&*nuisancePdf, nuis);
          getNormalizations(mc_s->GetPdf(), *mc_s->GetObservables(), *norms, sampler, currentToy_<1 ? fitOut.get() : 0, "_prefit",data);
          delete norms;
      }
      if (withSystematics)	{
	  setFitResultTrees(mc_s->GetNuisanceParameters(),nuisanceParameters_);
	  setFitResultTrees(mc_s->GetGlobalObservables(),globalObservables_);
      }
      if (savePredictionsPerToy_){
	   RooArgSet *norms = new RooArgSet();
	   norms->setName("norm_prefit");
	   getNormalizationsSimple(mc_s->GetPdf(), *mc_s->GetObservables(), *norms);
	   setNormsFitResultTrees(norms,processNormalizations_);
	   std::map<std::string,ShapeAndNorm> snm;
	   getShapesAndNorms(mc_s->GetPdf(),*mc_s->GetObservables(), snm, "");
	   setShapesFitResultTrees(snm,processNormalizationsShapes_);
	   delete norms;
      }
      w->loadSnapshot("clean");
      r->setVal(preFitValue_);
      RooCategory dummyCat("dummyCat", "");
      RooSimultaneousOpt simNuisancePdf("simNuisancePdf", "", dummyCat);
      simNuisancePdf.addExtraConstraints(((RooProdPdf*)(nuisancePdf.get()))->pdfList());
      std::unique_ptr<RooDataSet> globalData(new RooDataSet("globalData","globalData", RooArgSet(dummyCat)));
      std::unique_ptr<RooAbsReal> nuisanceNLL(simNuisancePdf.RooAbsPdf::createNLL(*globalData, RooFit::Constrain(*nuis)));
      RooFitResult *res_prefit = 0;
       // Fit to nuisance pdf to get fitRes for sampling
      {
            CloseCoutSentry sentry(verbose < 2);
            CascadeMinimizer minim(*nuisanceNLL, CascadeMinimizer::Constrained);
            minim.minimize();
            minim.hesse();
            if (minos_ == "all") minim.minos(*nuis);
            res_prefit = minim.save();
      }
      if (fitOut.get() && currentToy_ < 1) fitOut->WriteTObject(res_prefit, "nuisances_prefit_res");
      if (fitOut.get() && currentToy_ < 1) fitOut->WriteTObject(nuis->snapshot(), "nuisances_prefit");

      nuisancePdf.reset();
      globalData.reset();

      if (makePlots_ && currentToy_ < 1) {
	std::vector<RooPlot *> plots = utils::makePlots(*mc_s->GetPdf(), data, signalPdfNames_.c_str(), backgroundPdfNames_.c_str(), rebinFactor_,res_prefit);
	for (std::vector<RooPlot *>::iterator it = plots.begin(), ed = plots.end(); it != ed; ++it) {
	    (*it)->Draw(); 
	    c1->Print((out_+"/"+(*it)->GetName()+"_prefit.png").c_str());
	    c1->SetLogy();c1->Print((out_+"/"+(*it)->GetName()+"_prefit_logy.png").c_str()); c1->SetLogy(false);
	    if (fitOut.get() && currentToy_< 1) fitOut->WriteTObject(*it, (std::string((*it)->GetName())+"_prefit").c_str());
	}
      }
      delete res_prefit;
    } else if (nuis) {
      if (fitOut.get() ) fitOut->WriteTObject(nuis->snapshot(), "nuisances_prefit");
    }
  // }
  if (t_prefit_) {
      t_prefit_->Fill();
      resetFitResultTrees(withSystematics);
  }
 
  RooFitResult *res_b = 0, *res_s = 0;
  const RooCmdArg &constCmdArg_s = withSystematics  ? RooFit::Constrain(*mc_s->GetNuisanceParameters()) : RooFit::NumCPU(1); // use something dummy 
  //const RooCmdArg &minosCmdArg = minos_ == "poi" ?  RooFit::Minos(*mc_s->GetParametersOfInterest())   : RooFit::Minos(minos_ != "none");  //--> dont use fitTo!
  w->loadSnapshot("clean");


  /* Background only fit (first POI set to customStartingPoint or 0) ****************************************************************/

  if (!customStartingPoint_) r->setVal(0.0);
  else std::cout << "customStartingPoint set to true, background-only fit will correspond to " << r->GetName() << " = " << r->getVal() << std::endl;
  r->setConstant(true);

  // Setup Nll before calling fits;
  if (currentToy_<1) nll.reset(mc_s->GetPdf()->createNLL(data,constCmdArg_s,RooFit::Extended(mc_s->GetPdf()->canBeExtended())));
  // Get the nll value on the prefit
  double nll0 = nll->getVal();

  if (justFit_ || skipBOnlyFit_ ) { 
    // skip b-only fit
  } else if (minos_ != "all") {
    RooArgList minos; 
    res_b = doFit(*mc_s->GetPdf(), data, minos, constCmdArg_s, /*hesse=*/true,/*ndim*/1,/*reuseNLL*/ true); 
    nll_bonly_=nll->getVal()-nll0;   
  } else {
    CloseCoutSentry sentry(verbose < 2);
    RooArgList minos = (*mc_s->GetNuisanceParameters()); 
    res_b = doFit(*mc_s->GetPdf(), data, minos, constCmdArg_s, /*hesse=*/true,/*ndim*/1,/*reuseNLL*/ true); 

    if (res_b) nll_bonly_ = nll->getVal() - nll0;

  }

  if (res_b && robustHesse_) {
    RobustHesse robustHesse(*nll, verbose - 1);
    robustHesse.ProtectArgSet(*mc_s->GetParametersOfInterest());
    robustHesse.hesse();
    auto res_b_new = robustHesse.GetRooFitResult(res_b);
    delete res_b;
    res_b = res_b_new;
  }

  if (res_b) { 
      if (verbose > 1) res_b->Print("V");
      if (fitOut.get()) {
        if (currentToy_< 1)	fitOut->WriteTObject(res_b,"fit_b");
        if (withSystematics)	{
          setFitResultTrees(mc_s->GetNuisanceParameters(),nuisanceParameters_);
          setFitResultTrees(mc_s->GetGlobalObservables(),globalObservables_);
        }
        fitStatus_ = res_b->status();
      }
      numbadnll_=res_b->numInvalidNLL();

      if (!robustHesse_ && res_b->covQual() < 3){
          if(!saveWithUncertainties_){
              //std::cerr<<"[WARNING]: Unable to determine uncertainties on all fit parameters in b-only fit. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."<<std::endl;
              CombineLogger::instance().log("FitDiagnostics.cc",__LINE__,std::string("[WARNING]: Unable to determine uncertainties on all fit parameters in b-only fit. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."),__func__);
          } else if (ignoreCovWarning_) {
              //std::cerr<<"[WARNING]: Unable to determine uncertainties on all fit parameters in b-only fit. Caution: by passing --ignoreCovWarning the shapes and uncertainties will be stored as configured via the command line despite this issue. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."<<std::endl;
              CombineLogger::instance().log("FitDiagnostics.cc",__LINE__,std::string("[WARNING]: Unable to determine uncertainties on all fit parameters in b-only fit. Caution: by passing --ignoreCovWarning the shapes and uncertainties will be stored as configured via the command line despite this issue. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."),__func__);
          } else {
              saveWithUncertainties_=false;
              //std::cerr<<"[WARNING]: Unable to determine uncertainties on all fit parameters in b-only fit. The option --saveWithUncertainties will be ignored as it would lead to incorrect results. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."<<std::endl;
              CombineLogger::instance().log("FitDiagnostics.cc",__LINE__,std::string("[WARNING]: Unable to determine uncertainties on all fit parameters in b-only fit. The option --saveWithUncertainties will be ignored as it would lead to incorrect results. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."),__func__);
          }
      }
      if ( verbose > 0 ) CombineLogger::instance().log("FitDiagnostics.cc",__LINE__,std::string(Form(" Fit B-only, status = %d, numBadNLL = %d, covariance quality = %d",fitStatus_,numbadnll_,res_b->covQual())),__func__);

      if (makePlots_ && currentToy_<1) {
          std::vector<RooPlot *> plots = utils::makePlots(*mc_b->GetPdf(), data, signalPdfNames_.c_str(), backgroundPdfNames_.c_str(), rebinFactor_,res_b);
          for (std::vector<RooPlot *>::iterator it = plots.begin(), ed = plots.end(); it != ed; ++it) {
              c1->cd(); (*it)->Draw(); 
              c1->Print((out_+"/"+(*it)->GetName()+"_fit_b.png").c_str());
              c1->SetLogy(); c1->Print((out_+"/"+(*it)->GetName()+"_fit_b_logy.png").c_str()); c1->SetLogy(false);
              if (fitOut.get() && currentToy_< 1) fitOut->WriteTObject(*it, (std::string((*it)->GetName())+"_fit_b").c_str());
          }
      }
      if (savePredictionsPerToy_){
          RooArgSet *norms = new RooArgSet();
          norms->setName("norm_fit_b");
          getNormalizationsSimple(mc_s->GetPdf(), *mc_s->GetObservables(), *norms);
          setNormsFitResultTrees(norms,processNormalizations_);
          std::map<std::string,ShapeAndNorm> snm;
          getShapesAndNorms(mc_s->GetPdf(),*mc_s->GetObservables(), snm, "");
          setShapesFitResultTrees(snm,processNormalizationsShapes_);
          delete norms;
      }
      if (saveNormalizations_) {
          RooArgSet *norms = new RooArgSet();
          norms->setName("norm_fit_b");
          CovarianceReSampler sampler(res_b);
          getNormalizations(mc_s->GetPdf(), *mc_s->GetObservables(), *norms, sampler, currentToy_<1 ? fitOut.get() : 0, "_fit_b",data);
          delete norms;
      }

      if (makePlots_ && currentToy_<1)  {
          TH2 *corr = res_b->correlationHist();
          c1->SetLeftMargin(0.25);  c1->SetBottomMargin(0.25);
          corr->SetTitle("Correlation matrix of fit parameters");
          gStyle->SetPaintTextFormat(res_b->floatParsFinal().getSize() > 10 ? ".1f" : ".2f");
          gStyle->SetOptStat(0);
          corr->SetMarkerSize(res_b->floatParsFinal().getSize() > 10 ? 2 : 1);
          corr->Draw("COLZ TEXT");
          c1->Print((out_+"/covariance_fit_b.png").c_str());
          c1->SetLeftMargin(0.16);  c1->SetBottomMargin(0.13);
          if (fitOut.get()) fitOut->WriteTObject(corr, "covariance_fit_b");
      }

      //take the limit value from "b-only" when skipping s+b
      if (skipSBFit_) {
        Combine::toggleGlobalFillTree(true);
        limit    = r->getVal();
        limitErr = r->getError();
        Combine::commitPoint(/*expected=*/false, /*quantile=*/-1.);
        Combine::toggleGlobalFillTree(false);
      }
  }
  else {
    fitStatus_=-1;
    numbadnll_=-1;
    //if just doing b-only fit, we care if it failed
    if(!justFit_ and !skipBOnlyFit_ and skipSBFit_){
      std::cout << "\n --- FitDiagnostics ---" << std::endl;
      std::cout << "Fit failed."  << std::endl;
    }
  }
  mu_=r->getVal();
  if (t_fit_b_) {
      t_fit_b_->Fill();
      resetFitResultTrees(withSystematics);}
  // no longer need res_b
  delete res_b;

  /**********************************************************************************************************************************/
  /* S+B fit (Signal parameters free to float ) *************************************************************************************/

  if (!reuseParams_) w->loadSnapshot("clean"); // Reset, also ensures nll_prefit is same in call to doFit for b and s+b
  r->setVal(preFitValue_); r->setConstant(false); 
  if (skipSBFit_) {
    // skip s+b fit
  }
  else if (minos_ != "all") {
    RooArgList minos; if (minos_ == "poi") minos.add(*r);
    res_s = doFit(*mc_s->GetPdf(), data, minos, constCmdArg_s, /*hesse=*/!noErrors_,/*ndim*/1,/*reuseNLL*/ true); 
    nll_sb_ = nll->getVal()-nll0;
  } else {
    CloseCoutSentry sentry(verbose < 2);
    RooArgList minos = (*mc_s->GetNuisanceParameters()); 
    minos.add((*mc_s->GetParametersOfInterest()));  // Add POI this time 
    res_s = doFit(*mc_s->GetPdf(), data, minos, constCmdArg_s, /*hesse=*/true,/*ndim*/1,/*reuseNLL*/ true); 
    if (res_s) nll_sb_= nll->getVal()-nll0;

  }

  if (res_s && robustHesse_) {
    RobustHesse robustHesse(*nll, verbose - 1);
    robustHesse.ProtectArgSet(*mc_s->GetParametersOfInterest());
    robustHesse.hesse();
    auto res_s_new = robustHesse.GetRooFitResult(res_s);
    delete res_s;
    res_s = res_s_new;
  }
  /**********************************************************************************************************************************/
  if (res_s) { 
      limit    = r->getVal();
      limitErr = r->getError();
      if (verbose > 1) res_s->Print("V");
      if (fitOut.get()){
	 if (currentToy_<1) fitOut->WriteTObject(res_s, "fit_s");

	 if (withSystematics)	{
	   setFitResultTrees(mc_s->GetNuisanceParameters(),nuisanceParameters_);
	   setFitResultTrees(mc_s->GetGlobalObservables(),globalObservables_);
	 }
	 fitStatus_ = res_s->status();
         numbadnll_ = res_s->numInvalidNLL();

         saveWithUncertainties_=saveWithUncertsRequested_; //Reset saveWithUncertainties flag to original value in case it has been set to false due to covariance matrix issues in the b-only fit.
         if (!robustHesse_ && res_s->covQual() < 3){
             if(!saveWithUncertainties_){
                 //std::cerr<<"[WARNING]: Unable to determine uncertainties on all fit parameters in s+b fit. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."<<std::endl;
                 CombineLogger::instance().log("FitDiagnostics.cc",__LINE__,std::string("[WARNING]: Unable to determine uncertainties on all fit parameters in s+b fit. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."),__func__);
             } else if (ignoreCovWarning_) {
                  //std::cerr<<"[WARNING]: Unable to determine uncertainties on all fit parameters in s+b fit. Caution: by passing --ignoreCovWarning the shapes and uncertainties will be stored as configured via the command line despite this issue. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."<<std::endl;
                  CombineLogger::instance().log("FitDiagnostics.cc",__LINE__,std::string("[WARNING]: Unable to determine uncertainties on all fit parameters in s+b fit. Caution: by passing --ignoreCovWarning the shapes and uncertainties will be stored as configured via the command line despite this issue. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."),__func__);
             } else {
                  saveWithUncertainties_=false;
                  //std::cerr<<"[WARNING]: Unable to determine uncertainties on all fit parameters in s+b fit. The option --saveWithUncertainties will be ignored as it would lead to incorrect results. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."<<std::endl;
                  CombineLogger::instance().log("FitDiagnostics.cc",__LINE__,std::string("[WARNING]: Unable to determine uncertainties on all fit parameters in s+b fit. The option --saveWithUncertainties will be ignored as it would lead to incorrect results. Have a look at https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part3/nonstandard/#fit-parameter-uncertainties for more information."),__func__);
             }
         }
         if ( verbose > 0 ) CombineLogger::instance().log("FitDiagnostics.cc",__LINE__,std::string(Form("Fit S+B, status = %d, numBadNLL = %d, covariance quality = %d",fitStatus_,numbadnll_,res_s->covQual())),__func__);
	 // Additionally store the nll_sb - nll_bonly (=0.5*q0)
	 nll_nll0_ =  nll_sb_ -  nll_bonly_;
      }

      if (makePlots_ && currentToy_<1) {
          std::vector<RooPlot *> plots = utils::makePlots(*mc_s->GetPdf(), data, signalPdfNames_.c_str(), backgroundPdfNames_.c_str(), rebinFactor_,res_s);
          for (std::vector<RooPlot *>::iterator it = plots.begin(), ed = plots.end(); it != ed; ++it) {
              c1->cd(); (*it)->Draw(); 
              c1->Print((out_+"/"+(*it)->GetName()+"_fit_s.png").c_str());
              c1->SetLogy(); c1->Print((out_+"/"+(*it)->GetName()+"_fit_s_logy.png").c_str()); c1->SetLogy(false);
              if (fitOut.get() && currentToy_< 1) fitOut->WriteTObject(*it, (std::string((*it)->GetName())+"_fit_s").c_str());
          }
      }

      if (savePredictionsPerToy_) {
          RooArgSet *norms = new RooArgSet();
          norms->setName("norm_fit_s");
          getNormalizationsSimple(mc_s->GetPdf(), *mc_s->GetObservables(), *norms);
          setNormsFitResultTrees(norms,processNormalizations_);
	  std::map<std::string,ShapeAndNorm> snm;
	  getShapesAndNorms(mc_s->GetPdf(),*mc_s->GetObservables(), snm, "");
          setShapesFitResultTrees(snm,processNormalizationsShapes_);
	  delete norms;
      }
      if (saveNormalizations_) {
          RooArgSet *norms = new RooArgSet();
          norms->setName("norm_fit_s");
          CovarianceReSampler sampler(res_s);
          getNormalizations(mc_s->GetPdf(), *mc_s->GetObservables(), *norms, sampler, currentToy_<1 ? fitOut.get() : 0, "_fit_s",data);
	  delete norms;
      }

      if (makePlots_&& currentToy_< 1)  {
          TH2 *corr = res_s->correlationHist();
          c1->SetLeftMargin(0.25);  c1->SetBottomMargin(0.25);
          corr->SetTitle("Correlation matrix of fit parameters");
          gStyle->SetPaintTextFormat(res_s->floatParsFinal().getSize() > 10 ? ".1f" : ".2f");
          gStyle->SetOptStat(0);
          corr->SetMarkerSize(res_s->floatParsFinal().getSize() > 10 ? 2 : 1);
          corr->Draw("COLZ TEXT");
          c1->Print((out_+"/covariance_fit_s.png").c_str());
          c1->SetLeftMargin(0.16);  c1->SetBottomMargin(0.13);
          if (fitOut.get() ) fitOut->WriteTObject(corr, "covariance_fit_s");
      }
  }  else {
	fitStatus_=-1;
	numbadnll_=-1;
  	nll_nll0_ = -1;
  }
  mu_=r->getVal();

  if (res_s) {
      RooRealVar *rf = dynamic_cast<RooRealVar*>(res_s->floatParsFinal().find(r->GetName()));
      if (rf){
	double bestFitVal = rf->getVal();

	double hiErr = +(rf->hasRange("err68") ? rf->getMax("err68") - bestFitVal : rf->getAsymErrorHi());
	double loErr = -(rf->hasRange("err68") ? rf->getMin("err68") - bestFitVal : rf->getAsymErrorLo());
	double maxError = std::max<double>(std::max<double>(hiErr, loErr), rf->getError());

	if (fabs(hiErr) < 0.001*maxError) hiErr = -bestFitVal + rf->getMax();
	if (fabs(loErr) < 0.001*maxError) loErr = +bestFitVal - rf->getMin();

	muLoErr_=loErr;
	muHiErr_=hiErr;
	muErr_  =rf->getError();

	double hiErr95 = +(do95_ && rf->hasRange("err95") ? rf->getMax("err95") - bestFitVal : 0);
	double loErr95 = -(do95_ && rf->hasRange("err95") ? rf->getMin("err95") - bestFitVal : 0);

	limit = bestFitVal;  limitErr = 0;
	if (!noErrors_) Combine::commitPoint(/*expected=*/true, /*quantile=*/0.5);
	limit = bestFitVal - loErr; limitErr = 0;
	if (!noErrors_) Combine::commitPoint(/*expected=*/true, /*quantile=*/0.16);
	limit = bestFitVal + hiErr; limitErr = 0;
	if (!noErrors_) Combine::commitPoint(/*expected=*/true, /*quantile=*/0.84);
	if (do95_ && rf->hasRange("err95") && !noErrors_) {
	  limit = rf->getMax("err95"); Combine::commitPoint(/*expected=*/true, /*quantile=*/0.975);
	  limit = rf->getMin("err95"); Combine::commitPoint(/*expected=*/true, /*quantile=*/0.025);
	}

	limit = bestFitVal;
	limitErr = maxError;
	std::cout << "\n --- FitDiagnostics ---" << std::endl;
	std::cout << "Best fit " << r->GetName() << ": " << rf->getVal() << "  "<<  -loErr << "/+" << +hiErr << "  (68% CL)" << std::endl;
	if (do95_) {
	  std::cout << "         " << r->GetName() << ": " << rf->getVal() << "  "<<  -loErr95 << "/+" << +hiErr95 << "  (95% CL)" << std::endl;
	}
      } else {
      	std::cout << "\n --- FitDiagnostics ---" << std::endl;
      	std::cout << "Done! s+b fit and b-only fit should be identical" << std::endl;
      }
  } else if (!skipSBFit_) {
      std::cout << "\n --- FitDiagnostics ---" << std::endl;
      std::cout << "Fit failed."  << std::endl;
  }
  if (t_fit_sb_) {
      t_fit_sb_->Fill();
      resetFitResultTrees(withSystematics);}

  if (currentToy_==nToys-1 || nToys==0 ) {
        
        if (fitOut.get()) {	
		fitOut->cd();
		t_fit_sb_->Write(); t_fit_b_->Write(); t_prefit_->Write();
		fitOut.release()->Close();
	}

  } 
  bool fitreturn = (res_s!=0);
  delete res_s;

  /*
  if(saveWorkspace_){
	  RooWorkspace *ws = new RooWorkspace("FitDiagnosticsResult");
	  ws->import(*mc_s->GetPdf());
	  ws->import(data);
	  std::cout << "Saving pdfs and data to FitDiagnosticsResult.root" << std::endl;
	  ws->writeToFile("FitDiagnosticsResult.root");
  }
  */

  return fitreturn;
}

void FitDiagnostics::getNormalizationsSimple(RooAbsPdf *pdf, const RooArgSet &obs, RooArgSet &out) {
    std::map<std::string,ShapeAndNorm> snm;
    getShapesAndNorms(pdf,obs, snm, "");
    std::map<std::string,ShapeAndNorm>::const_iterator bg = snm.begin(), ed = snm.end(), pair; int i;
    for (pair = bg, i = 0; pair != ed; ++pair, ++i) {
        RooRealVar *val = new RooRealVar((oldNormNames_ ? pair->first : pair->second.channel+"/"+pair->second.process).c_str(), "",pair->second.norm->getVal());
        // val->setError(sumx2[i]);
        out.addOwned(*val); 
    }
    return;
}
void FitDiagnostics::getShapesAndNorms(RooAbsPdf *pdf, const RooArgSet &obs, std::map<std::string,ShapeAndNorm> &out, const std::string &channel) {
    RooSimultaneous *sim = dynamic_cast<RooSimultaneous *>(pdf);
    if (sim != 0) {
        RooAbsCategoryLValue &cat = const_cast<RooAbsCategoryLValue &>(sim->indexCat());
        for (int i = 0, n = cat.numBins((const char *)0); i < n; ++i) {
            cat.setBin(i);
            RooAbsPdf *pdfi = sim->getPdf(cat.getLabel());
            if (pdfi) getShapesAndNorms(pdfi, obs, out, cat.getLabel());
        }        
        return;
    }
    RooProdPdf *prod = dynamic_cast<RooProdPdf *>(pdf);
    if (prod != 0) {
        RooArgList list(prod->pdfList());
        for (int i = 0, n = list.getSize(); i < n; ++i) {
            RooAbsPdf *pdfi = (RooAbsPdf *) list.at(i);
            if (pdfi->dependsOn(obs)) getShapesAndNorms(pdfi, obs, out, channel);
        }
        return;
    }
    RooAddPdf *add = dynamic_cast<RooAddPdf *>(pdf);
    if (add != 0) {
        RooArgList clist(add->coefList());
        RooArgList plist(add->pdfList());
        for (int i = 0, n = clist.getSize(); i < n; ++i) {
            RooAbsReal *coeff = (RooAbsReal *) clist.at(i);
	    std::string coeffName = coeff->GetName();
	    if (coeffName.find(filterString_) == std::string::npos) continue; 
            ShapeAndNorm &ns = out[coeffName];
            ns.norm = coeff;
            ns.pdf = (RooAbsPdf*) plist.at(i);
            ns.channel = (coeff->getStringAttribute("combine.channel") ? coeff->getStringAttribute("combine.channel") : channel.c_str());
            ns.process = (coeff->getStringAttribute("combine.process") ? coeff->getStringAttribute("combine.process") : ns.norm->GetName());
            ns.signal  = (coeff->getStringAttribute("combine.process") ? coeff->getAttribute("combine.signal") : (strstr(ns.norm->GetName(),"shapeSig") != 0));
            std::unique_ptr<RooArgSet> myobs(ns.pdf->getObservables(obs));
            ns.obs.add(*myobs);
            ns.isfunc = false;
        }
        return;
    }
    RooRealSumPdf *sum = dynamic_cast<RooRealSumPdf *>(pdf);
    if (sum != 0) {
      RooArgList clist(sum->coefList());
      RooArgList plist(sum->funcList());
      if (plist.getSize() == 1) {
         CMSHistErrorPropagator *err = dynamic_cast<CMSHistErrorPropagator*>(plist.at(0));
         if (err) {
           clist.removeAll();
           plist.removeAll();
           clist.add(err->coefList());
           plist.add(err->wrapperList());
           // --no-wrappers omits the per-process views. Restore them only
           // when a diagnostic asks for them, in the original process order.
           if (plist.empty()) {
             for (auto *arg : err->funcList()) {
               auto& func = dynamic_cast<CMSHistFunc&>(*arg);
               auto *x = dynamic_cast<RooRealVar*>(obs.find(func.getXVar().GetName()));
               if (!x || x != &func.getXVar())
                 throw std::runtime_error("Missing autoMCStats observable for " + std::string(func.GetName()));
               auto wrapper = std::make_unique<CMSHistFuncWrapper>(
                   (std::string(func.GetName()) + "_wrapper").c_str(), "", *x, func, *err, plist.getSize());
               plist.add(*wrapper);
               err->addOwnedComponents(std::move(wrapper));
             }
           }
           if (plist.getSize() != clist.getSize())
             throw std::runtime_error("Incomplete autoMCStats process list for " + std::string(err->GetName()));
         }
      }
      for (int i = 0, n = clist.getSize(); i < n; ++i) {
        RooAbsReal *coeff = (RooAbsReal *) clist.at(i);
        std::string coeffName = coeff->GetName();
        if (coeffName.find(filterString_) == std::string::npos) continue;
        ShapeAndNorm &ns = out[coeffName];
        RooAbsReal* shape = (RooAbsReal*)plist.at(i);
        std::unique_ptr<RooArgSet> myobs(shape->getObservables(obs));
        ns.pdf = shape;
        TString normProdName = TString::Format("%s_mlf_fullnorm", coeff->GetName());
        RooAbsReal * normProd = nullptr;
        if (coeff->ownedComponents()) {
          normProd = dynamic_cast<RooAbsReal*>(coeff->ownedComponents()->find(normProdName));
        }
        if (!normProd) {
          RooAbsReal* integral = shape->createIntegral(*myobs);
          normProd = new RooProduct(normProdName, "", RooArgList(*integral, *coeff));
          normProd->addOwnedComponents(*integral);
          coeff->addOwnedComponents(*normProd);
        }

        ns.norm = normProd;
        ns.channel = (coeff->getStringAttribute("combine.channel") ? coeff->getStringAttribute("combine.channel") : channel.c_str());
        ns.process = (coeff->getStringAttribute("combine.process") ? coeff->getStringAttribute("combine.process") : ns.norm->GetName());
        ns.signal  = (coeff->getStringAttribute("combine.process") ? coeff->getAttribute("combine.signal") : (strstr(ns.norm->GetName(),"shapeSig") != 0));
        ns.obs.add(*myobs);
        ns.isfunc = true;
      }
    }
}

void FitDiagnostics::getNormalizations(RooAbsPdf *pdf, const RooArgSet &obs, RooArgSet &out, NuisanceSampler &sampler, TDirectory *fOut, const std::string &postfix, RooAbsData &data)
{
    std::map<std::string, ShapeAndNorm> snm;
    getShapesAndNorms(pdf, obs, snm, "");
    TDirectory *shapeDir = fOut && saveShapes_ ? fOut->mkdir(("shapes" + postfix).c_str()) : nullptr;

    // ROOT owns the nominal shapes in the output directories. Temporary
    // histograms are detached and live only through this call.
    auto emptyCopy = [](TH1 *hist) {
        std::unique_ptr<TH1> copy(static_cast<TH1 *>(hist->Clone()));
        copy->SetDirectory(nullptr);
        copy->Reset();
        return copy;
    };
    struct Sum {
        double norm = 0, delta = 0, sum2 = 0;
        bool filled = false;
        TH1 *shape = nullptr;
        std::unique_ptr<TH1> toy, squared;
    };
    struct Channel {
        TDirectory *dir = nullptr;
        std::unique_ptr<TGraphAsymmErrors> data;
        Sum total, signal, background;
        std::unique_ptr<TH2F> covariance;
        std::vector<double> values, deltas;
        int offset = 0;
    };
    struct Process {
        double norm = 0, sum2 = 0;
        TH1 *shape = nullptr;
        std::unique_ptr<TH1> squared;
        CMSHistFuncWrapper const *wrapper = nullptr;
    };
    std::map<std::string, Channel> channels;
    std::vector<Process> processes(snm.size());

    if (shapeDir) {
        for (auto const& [key, info] : snm) {
            auto& ch = channels[info.channel];
            if (ch.dir) continue;
            ch.dir = shapeDir->mkdir(info.channel.c_str());
            auto& x = static_cast<RooRealVar&>(*info.obs.at(0));
            std::unique_ptr<RooAbsData> cut(data.reduce(RooFit::Cut(TString("CMS_channel==CMS_channel::" + info.channel))));
            std::unique_ptr<TH1> hist(cut->createHistogram("data", x));
            ch.data.reset(utils::makeDataGraph(hist.get(), /*asDensity=*/true));
            ch.data->SetNameTitle("data", (info.process + " in " + info.channel).c_str());
        }
    }

    // Central values and per-channel totals.
    size_t i = 0;
    for (auto const& [key, info] : snm) {
        auto& proc = processes[i++];
        auto& ch = channels[info.channel];
        proc.norm = info.norm->getVal();
        if (shapeDir && info.obs.getSize() == 1) {
            auto& x = static_cast<RooRealVar&>(*info.obs.at(0));
            auto const& shape = *info.pdf;
            if (saveWithUncertainties_ && typeid(shape) == typeid(CMSHistFuncWrapper) &&
                x.getBinning().isUniform() && !x.getBinning().isParameterized() &&
                x.getMax() - x.getMin() == x.getBins() && !runtimedef::get("FAST_VERTICAL_MORPH")) {
                auto const& wrapper = static_cast<CMSHistFuncWrapper const&>(shape);
                if (wrapper.canUseBinCache(x)) proc.wrapper = &wrapper;
            }
            TH1 *hist = shape.createHistogram("", x, info.isfunc ? RooFit::Extended(false) : RooCmdArg::none());
            int const bins = hist->GetNbinsX();
            for (int b = 1; b <= bins; ++b) hist->SetBinError(b, 0);
            hist->SetNameTitle(info.process.c_str(), (info.process + " in " + info.channel).c_str());
            hist->Scale(proc.norm / hist->Integral("width"));
            hist->SetDirectory(ch.dir);
            proc.shape = hist;
            if (saveWithUncertainties_) proc.squared = emptyCopy(hist);
            if (!ch.covariance) {
                ch.covariance = std::make_unique<TH2F>("total_covar", "Covariance signal+background", bins, 0, bins, bins, 0, bins);
                ch.covariance->SetDirectory(nullptr);
                ch.covariance->GetXaxis()->SetTitle("Bin number");
                ch.covariance->GetYaxis()->SetTitle("Bin number");
                ch.covariance->GetZaxis()->SetTitle(Form("covar (%s)", hist->GetYaxis()->GetTitle()));
            }
        }
        auto add = [&](Sum& sum, const char *name, const char *title) {
            sum.norm = sum.filled ? sum.norm + proc.norm : proc.norm;
            sum.filled = true;
            if (!proc.shape) return;
            if (sum.shape) {
                sum.shape->Add(proc.shape);
            } else {
                sum.shape = static_cast<TH1 *>(proc.shape->Clone());
                sum.shape->SetNameTitle(name, Form(title, info.channel.c_str()));
                sum.shape->SetDirectory(ch.dir);
                if (saveWithUncertainties_) sum.squared = emptyCopy(proc.shape);
            }
        };
        add(ch.total, "total", "Total signal+background in %s");
        if (info.signal) add(ch.signal, "total_signal", "Total signal in %s");
        else add(ch.background, "total_background", "Total background in %s");
    }

    // Only --saveOverallShapes needs a concatenated histogram. Its two
    // square matrices can be much larger than all channel matrices together.
    std::unique_ptr<TH1D> total, signal, background, widths, m1, m3;
    std::unique_ptr<TH2D> covariance, m2;
    std::unique_ptr<TGraphAsymmErrors> observed;
    std::vector<TString> labels;
    int nbins = 0;
    if (shapeDir && saveOverallShapes_) {
        for (auto& [name, ch] : channels) {
            ch.offset = nbins;
            if (ch.total.shape) nbins += ch.total.shape->GetNbinsX();
        }
        if (!nbins) nbins = 1; // counting experiment
        auto makeHist = [nbins](const char *name, const char *title) {
            auto hist = std::make_unique<TH1D>(name, title, nbins, 0, nbins);
            hist->SetDirectory(nullptr);
            return hist;
        };
        total = makeHist("total_overall", "signal+background");
        widths = makeHist("total_bin_width", "Bin widths");
        background = makeHist("total_background", "Total background");
        signal = makeHist("total_signal", "Total signal");
        auto observedHist = makeHist("total_data", "Total data");
        if (saveWithUncertainties_) {
            auto makeMatrix = [nbins](const char *name, const char *title) {
                auto hist = std::make_unique<TH2D>(name, title, nbins, 0, nbins, nbins, 0, nbins);
                hist->SetDirectory(nullptr);
                hist->GetXaxis()->SetTitle("Bin number");
                hist->GetYaxis()->SetTitle("Bin number");
                return hist;
            };
            covariance = makeMatrix("overall_total_covar", "Covariance signal+background");
            m1 = makeHist("overall_total_M1", "total M1 = 1/N sum(xi)");
            m3 = makeHist("overall_total_M3", "total M3 = 1/N sum((xi-E[x])^3)");
            m1->GetXaxis()->SetTitle("Bin number");
            m3->GetXaxis()->SetTitle("Bin number");
            m2 = makeMatrix("overall_total_M2", "total M2 = 1/N sum( (xi-E[xi])(xj-E[xj])");
        }
        labels.resize(nbins + 1);
        for (auto const& [name, ch] : channels) {
            if (!ch.total.shape) continue;
            for (int b = 1; b <= ch.total.shape->GetNbinsX(); ++b) {
                int k = ch.offset + b;
                labels[k] = Form("%s_%d", name.c_str(), b - 1);
                for (auto *hist : {total.get(), widths.get(), signal.get(), background.get(), observedHist.get()})
                    hist->GetXaxis()->SetBinLabel(k, labels[k]);
                total->SetBinContent(k, ch.total.shape->GetBinContent(b));
                widths->SetBinContent(k, static_cast<float>(ch.total.shape->GetBinWidth(b)));
                double x, y;
                ch.data->GetPoint(b - 1, x, y);
                observedHist->SetBinContent(k, y);
                if (ch.signal.shape) signal->SetBinContent(k, ch.signal.shape->GetBinContent(b));
                if (ch.background.shape) background->SetBinContent(k, ch.background.shape->GetBinContent(b));
                if (covariance) {
                    for (auto *matrix : {covariance.get(), m2.get()}) {
                        matrix->GetXaxis()->SetBinLabel(k, labels[k]);
                        matrix->GetYaxis()->SetBinLabel(k, labels[k]);
                    }
                    m1->GetXaxis()->SetBinLabel(k, labels[k]);
                    m3->GetXaxis()->SetBinLabel(k, labels[k]);
                }
            }
        }
        observed.reset(utils::makeDataGraph(observedHist.get()));
        observed->SetNameTitle("total_data", "Total data");
    }

    if (saveWithUncertainties_) {
        int const ntoys = numToysForShapes_;
        if (verbose > 0) CombineLogger::instance().log("FitDiagnostics.cc", __LINE__, std::string(Form("Generating toy data for evaluating per-bin uncertainties and covariances with post-fit nuisance parameters with %d toys", ntoys)), __func__);
        sampler.generate(ntoys);
        std::unique_ptr<RooArgSet> params(pdf->getParameters(obs));
        for (auto& [name, ch] : channels) {
            if (!ch.total.shape) continue;
            for (auto *sum : {&ch.total, &ch.signal, &ch.background})
                if (sum->shape) sum->toy = emptyCopy(sum->shape);
            ch.values.resize(ch.total.shape->GetNbinsX() + 1);
            ch.deltas.resize(ch.values.size());
        }

        // Both matrices are symmetric. One measures deviations from the
        // nominal histogram, the other from the sample mean.
        auto fillPair = [&](int b, int j, double cov, double product) {
            covariance->Fill(labels[b], labels[j], cov);
            m2->Fill(labels[b], labels[j], product);
            if (b != j) {
                covariance->Fill(labels[j], labels[b], cov);
                m2->Fill(labels[j], labels[b], product);
            }
        };
        for (int t = 0; t < ntoys; ++t) {
            for (auto& [name, ch] : channels) {
                for (auto *sum : {&ch.total, &ch.signal, &ch.background}) {
                    sum->delta = 0;
                    if (sum->toy) sum->toy->Reset();
                }
            }
            params->assignValueOnly(sampler.get(t));
            i = 0;
            for (auto const& [key, info] : snm) {
                auto& proc = processes[i++];
                auto& ch = channels.at(info.channel);
                auto& part = info.signal ? ch.signal : ch.background;
                double norm = info.norm->getVal();
                double delta = norm - proc.norm;
                proc.sum2 += std::pow(delta, 2);
                ch.total.delta += delta;
                part.delta += delta;
                if (!proc.shape) continue;

                auto& x = static_cast<RooRealVar&>(*info.obs.at(0));
                auto const& shape = *info.pdf;
                std::unique_ptr<TH1> hist;
                // For fixed unit bins the autoMCStats wrapper already holds
                // the values at the bin centers, including the bin shifts.
                if (auto wrapper = proc.wrapper) {
                    wrapper->updateCache();
                    hist.reset(x.createHistogram(shape.GetName()));
                    for (int b = 1; b <= hist->GetNbinsX(); ++b) {
                        double value = wrapper->cache().GetAt(hist->GetBinCenter(b));
                        if (!std::isfinite(value) || RooAbsReal::numEvalErrors()) {
                            hist.reset();
                            break;
                        }
                        hist->SetBinContent(b, value);
                    }
                }
                if (!hist)
                    hist.reset(shape.createHistogram(shape.GetName(), x, info.isfunc ? RooFit::Extended(false) : RooCmdArg::none()));
                hist->Scale(norm / hist->Integral("width"));
                for (int b = 1; b <= proc.shape->GetNbinsX(); ++b)
                    proc.squared->AddBinContent(b, std::pow(hist->GetBinContent(b) - proc.shape->GetBinContent(b), 2));
                ch.total.toy->Add(hist.get());
                part.toy->Add(hist.get());
            }

            for (auto& [name, ch] : channels) {
                for (auto *sum : {&ch.total, &ch.signal, &ch.background}) {
                    sum->sum2 += std::pow(sum->delta, 2);
                    if (!sum->shape) continue;
                    for (int b = 1; b <= sum->shape->GetNbinsX(); ++b) {
                        double value = sum->toy->GetBinContent(b);
                        double delta = value - sum->shape->GetBinContent(b);
                        sum->squared->AddBinContent(b, std::pow(delta, 2));
                        if (sum == &ch.total) {
                            ch.values[b] = value;
                            ch.deltas[b] = delta;
                        }
                    }
                }
                for (int b = 1; b < int(ch.values.size()); ++b) {
                    if (covariance) {
                        m1->Fill(labels[ch.offset + b], ch.values[b]);
                        m3->Fill(labels[ch.offset + b], std::pow(ch.values[b], 3));
                    }
                    for (int j = 1; j <= b; ++j) {
                        double cov = ch.deltas[j] * ch.deltas[b];
                        auto& mat = *ch.covariance;
                        mat.AddBinContent(mat.GetBin(b, j), cov);
                        if (b != j) mat.AddBinContent(mat.GetBin(j, b), cov);
                        if (covariance) fillPair(ch.offset + b, ch.offset + j, cov, ch.values[j] * ch.values[b]);
                    }
                }
            }
            if (!covariance) continue;
            // Cross-channel terms, in channel and bin order.
            for (auto h = channels.begin(); h != channels.end(); ++h) {
                auto const& a = h->second;
                for (auto k = channels.begin(); k != h; ++k) {
                    auto const& z = k->second;
                    for (int b = 1; b < int(a.values.size()); ++b)
                        for (int j = 1; j < int(z.values.size()); ++j)
                            fillPair(a.offset + b, z.offset + j, z.deltas[j] * a.deltas[b], a.values[b] * z.values[j]);
                }
            }
        }

        auto errors = [ntoys](TH1 *hist, TH1 *squared, TH1 *overall, int offset) {
            for (int b = 1; b <= hist->GetNbinsX(); ++b) {
                double error = std::sqrt(squared->GetBinContent(b) / ntoys);
                hist->SetBinError(b, error);
                if (overall) overall->SetBinError(offset + b, error);
            }
        };
        for (auto& proc : processes) {
            proc.sum2 = std::sqrt(proc.sum2 / ntoys);
            if (proc.shape) errors(proc.shape, proc.squared.get(), nullptr, 0);
        }
        for (auto& [name, ch] : channels) {
            auto finish = [&](Sum& sum, TH1 *overall) {
                sum.sum2 = std::sqrt(sum.sum2 / ntoys);
                if (sum.shape) errors(sum.shape, sum.squared.get(), overall, ch.offset);
            };
            finish(ch.total, total.get());
            finish(ch.signal, signal.get());
            finish(ch.background, background.get());
            if (!ch.covariance) continue;
            auto& mat = *ch.covariance;
            for (int b = 1; b <= mat.GetNbinsX(); ++b)
                for (int j = 1; j <= mat.GetNbinsY(); ++j)
                    mat.SetBinContent(b, j, mat.GetBinContent(b, j) / ntoys);
        }
        if (covariance) {
            // Normalize the first moments before using them in every row.
            // Each raw second moment is then needed only once.
            for (int b = 1; b <= nbins; ++b)
                m1->SetBinContent(b, m1->GetBinContent(b) / ntoys);
            for (int b = 1; b <= nbins; ++b) {
                double mean = m1->GetBinContent(b);
                double second = m2->GetBinContent(b, b) / ntoys;
                double third = m3->GetBinContent(b) / ntoys;
                for (int j = 1; j <= nbins; ++j) {
                    covariance->SetBinContent(b, j, covariance->GetBinContent(b, j) / ntoys);
                    m2->SetBinContent(b, j, m2->GetBinContent(b, j) / ntoys - mean * m1->GetBinContent(j));
                }
                m3->SetBinContent(b, third + 2 * std::pow(mean, 3) - 3 * mean * second);
            }
        }
        params->assignValueOnly(sampler.centralValues());
    }

    auto addNorm = [&](std::string const& name, double value, double error) {
        auto *var = new RooRealVar(name.c_str(), "", value);
        var->setError(error);
        out.addOwned(*var);
    };
    for (auto const& [name, ch] : channels)
        if (ch.data) ch.dir->WriteTObject(ch.data.get());
    i = 0;
    for (auto const& [key, info] : snm) {
        auto const& proc = processes[i++];
        addNorm(oldNormNames_ ? key : info.channel + "/" + info.process, proc.norm, proc.sum2);
        if (proc.shape) channels.at(info.channel).dir->WriteTObject(proc.shape);
    }
    for (auto const& [name, ch] : channels) {
        addNorm(name + "/total", ch.total.norm, ch.total.sum2);
        addNorm(name + "/total_signal", ch.signal.norm, ch.signal.sum2);
        addNorm(name + "/total_background", ch.background.norm, ch.background.sum2);
    }
    if (!fOut) return;
    fOut->WriteTObject(&out, ("norm" + postfix).c_str());
    if (!shapeDir) return;
    for (auto part : {&Channel::total, &Channel::signal, &Channel::background}) {
        for (auto const& [name, ch] : channels)
            if (auto *hist = (ch.*part).shape) ch.dir->WriteTObject(hist);
    }
    for (auto const& [name, ch] : channels)
        if (ch.covariance) ch.dir->WriteTObject(ch.covariance.get());
    shapeDir->cd();
    if (total) {
        widths->Write();
        total->Write();
        signal->Write();
        observed->Write();
        background->Write();
    }
    if (covariance) {
        covariance->Write();
        m1->Write();
        m2->Write();
        m3->Write();
    }
}


//void FitDiagnostics::setFitResultTrees(const RooArgSet *args, std::vector<double> *vals){
void FitDiagnostics::setFitResultTrees(const RooArgSet *args, double * vals){
	
	 int count=0;
	 
         for (RooAbsArg *a : *args) {
                 RooRealVar *rrv = dynamic_cast<RooRealVar *>(a);        
		 //std::string name = rrv->GetName();
		 vals[count]=rrv->getVal();
		 count++;
         }
	 return;
}

void FitDiagnostics::setShapesFitResultTrees(std::map<std::string,ShapeAndNorm> &snm, double * vals){
    int iBinOverall = 1;	
    std::map<std::string,ShapeAndNorm>::const_iterator bg = snm.begin(), ed = snm.end(), pair; int i;
    for (pair = bg, i = 0; pair != ed; ++pair, ++i) {  
        if (pair->second.obs.getSize() == 1) {
            RooRealVar *x = (RooRealVar*)pair->second.obs.at(0);
            TH1* hist = pair->second.pdf->createHistogram(Form("%d",iBinOverall), *x, pair->second.isfunc ? RooFit::Extended(false) : RooCmdArg::none());
            hist->Scale(pair->second.norm->getVal() / hist->Integral("width"));
	    for (int iBin = 1; iBin <= hist->GetNbinsX(); iBin++){
		vals[iBinOverall-1] = hist->GetBinContent(iBin);
		iBinOverall++;
	    }
	    delete hist;
	}
    }
	 return;
}
void FitDiagnostics::resetFitResultTrees(bool withSys){
	
	 for (int count = 0; count < overallNorms_; count ++){
	     processNormalizations_[count] = -999;
         }
	 for (int count = 0; count < overallCons_; count ++){
	     globalObservables_[count] = -999;
         }
	 for (int count = 0; count < overallNuis_; count ++){
	     nuisanceParameters_[count] = -999;
         }
	 for (int count = 0; count < overallBins_; count ++){
	     processNormalizationsShapes_[count] = -999;
         }
	 return;
}
void FitDiagnostics::setNormsFitResultTrees(const RooArgSet *args, double * vals){
	
	 int count=0;
	 
         for (RooAbsArg *a : *args) {
                 RooRealVar *rcv = dynamic_cast<RooRealVar *>(a);   
		 // std::cout << "index " << count << ", Name " << rcv->GetName() << ", val " <<  rcv->getVal() << std::endl;
		 //std::string name = rcv->GetName();
		 vals[count]=rcv->getVal();
		 count++;
         }
	 return;
}

void FitDiagnostics::createFitResultTrees(const RooStats::ModelConfig &mc, bool withSys, bool savePerToy){

	 // Initiate the arrays to store parameters

	 std::string poiName = (dynamic_cast<RooRealVar *>(mc.GetParametersOfInterest()->first()))->GetName();

	 // create TTrees to store fit results:
	 t_prefit_  = new TTree("tree_prefit","tree_prefit");
	 t_fit_b_  = new TTree("tree_fit_b","tree_fit_b");
	 t_fit_sb_ = new TTree("tree_fit_sb","tree_fit_sb");

    	 t_fit_b_->Branch("fit_status",&fitStatus_,"fit_status/I");
   	 t_fit_sb_->Branch("fit_status",&fitStatus_,"fit_status/I");

	 t_fit_b_->Branch(poiName.c_str(),&mu_,Form("%s/D",poiName.c_str()));
	 t_fit_sb_->Branch(poiName.c_str(),&mu_,Form("%s/D",poiName.c_str()));
	 
	 t_fit_b_->Branch(Form("%sErr",poiName.c_str()),&muErr_,Form("%sErr/D",poiName.c_str()));
	 t_fit_sb_->Branch(Form("%sErr",poiName.c_str()),&muErr_,Form("%sErr/D",poiName.c_str()));

	 t_fit_b_->Branch(Form("%sLoErr",poiName.c_str()),&muLoErr_,Form("%sLoErr/D",poiName.c_str()));
	 t_fit_sb_->Branch(Form("%sLoErr",poiName.c_str()),&muLoErr_,Form("%sLoErr/D",poiName.c_str()));

	 t_fit_b_->Branch(Form("%sHiErr",poiName.c_str()),&muHiErr_,Form("%sHiErr/D",poiName.c_str()));
	 t_fit_sb_->Branch(Form("%sHiErr",poiName.c_str()),&muHiErr_,Form("%sHiErr/D",poiName.c_str()));

	 t_fit_b_->Branch("numbadnll",&numbadnll_,"numbadnll/I");
	 t_fit_sb_->Branch("numbadnll",&numbadnll_,"numbadnll/I");

	 t_fit_b_->Branch("nll_min",&nll_bonly_,"nll_min/D");
	 t_fit_sb_->Branch("nll_min",&nll_sb_,"nll_min/D");

	 t_fit_sb_->Branch("nll_nll0",&nll_nll0_,"nll_nll0/D");

	 int count=0; 
         // fill the maps for the nuisances, and global observables
         RooArgSet *norms= new RooArgSet();
         //getNormalizationsSimple(mc.GetPdf(), *mc.GetObservables(), *norms);  <-- This is useless as the order is messed up !

         std::map<std::string,ShapeAndNorm> snm;
         int totalBins = 0;
         typedef std::map<std::string,ShapeAndNorm>::const_iterator IT;
         if(savePerToy){
           getShapesAndNorms(mc.GetPdf(),*mc.GetObservables(), snm, "");
           IT bg = snm.begin(), ed = snm.end(), pair; int i;
           for (pair = bg, i = 0; pair != ed; ++pair, ++i) {
             RooRealVar *val = new RooRealVar(pair->first.c_str(), "", 0.);
             //val->setError(sumx2[i]);
             norms->addOwned(*val);
             RooRealVar *x = (RooRealVar*)pair->second.obs.at(0);
             if (pair->second.obs.getSize() == 1) {
                TH1* hist = pair->second.pdf->createHistogram(Form("%d",totalBins), *x, pair->second.isfunc ? RooFit::Extended(false) : RooCmdArg::none());
	        totalBins += hist->GetNbinsX();
                delete hist;
             }
           }
         }

         overallBins_ = totalBins;
         overallNorms_ = norms->getSize();

         processNormalizations_ = new double[norms->getSize()];
         processNormalizationsShapes_ = new double[totalBins];

	 // If no systematic (-S 0), then don't make nuisance trees
	 if (withSys){
          const RooArgSet *cons = mc.GetGlobalObservables();
          const RooArgSet *nuis = mc.GetNuisanceParameters();
 	  globalObservables_ = new double[cons->getSize()];
	  overallCons_ = cons->getSize();
	  nuisanceParameters_= new double[nuis->getSize()];
	  overallNuis_ = nuis->getSize();

          for (RooAbsArg * a : *cons) {
                 RooRealVar *rrv = dynamic_cast<RooRealVar *>(a);        
		 std::string name = rrv->GetName();
		 globalObservables_[count]=0;
		 t_fit_sb_->Branch(name.c_str(),&(globalObservables_[count]),Form("%s/D",name.c_str()));
		 t_fit_b_->Branch(name.c_str(),&(globalObservables_[count]),Form("%s/D",name.c_str()));
		 t_prefit_->Branch(name.c_str(),&(globalObservables_[count]),Form("%s/D",name.c_str()));
		 count++;
	  }         
	  count = 0;
          for (RooAbsArg * a : *nuis) {
                 RooRealVar *rrv = dynamic_cast<RooRealVar *>(a);        
		 std::string name = rrv->GetName();
		 nuisanceParameters_[count] = 0;
		 t_fit_sb_->Branch(name.c_str(),&(nuisanceParameters_[count]),Form("%s/D",name.c_str()));
		 t_fit_b_->Branch(name.c_str(),&(nuisanceParameters_[count]),Form("%s/D",name.c_str()));
		 t_prefit_->Branch(name.c_str(),&(nuisanceParameters_[count]),Form("%s/D",name.c_str()));
		 count++;
          }

         }

	 count = 0;
          for (RooAbsArg * a : *norms) {
                 RooRealVar *rcv = dynamic_cast<RooRealVar *>(a);        
		 std::string name = rcv->GetName();
		 processNormalizations_[count] = -999;
		 //std::cout << " Creating the TREE -- " << count << ", Branch Name =  " << name << ", Param name " << rcv->GetName() << std::endl; 
		 t_fit_sb_->Branch(name.c_str(),&(processNormalizations_[count]),Form("%s/D",name.c_str()));
		 t_fit_b_->Branch(name.c_str(),&(processNormalizations_[count]),Form("%s/D",name.c_str()));
		 t_prefit_->Branch(name.c_str(),&(processNormalizations_[count]),Form("%s/D",name.c_str()));
		 count++;
         }

         if(savePerToy){
           count = 0;
           IT itb = snm.begin(), ite = snm.end(), npair; int j;
           itb = snm.begin(), ite = snm.end();
           for (npair = itb, j = 0; npair != ite; ++npair, ++j) {
             if (npair->second.obs.getSize() == 1) {
               RooRealVar *x = (RooRealVar*)npair->second.obs.at(0);
               TH1* hist = npair->second.pdf->createHistogram(Form("%d",count), *x, npair->second.isfunc ? RooFit::Extended(false) : RooCmdArg::none());
               int bins = hist->GetNbinsX();
                for (int iBin = 1; iBin <= bins; iBin++){
                     processNormalizationsShapes_[count] = -999;
                     TString label = Form("%s_%d",npair->first.c_str(),iBin);
                     t_fit_sb_->Branch(label,&(processNormalizationsShapes_[count]),label+"/D");
                     t_fit_b_->Branch(label,&(processNormalizationsShapes_[count]),label+"/D");
                     t_prefit_->Branch(label,&(processNormalizationsShapes_[count]),label+"/D");
                     count++;
                }
               delete hist;
             }
           }
         }

         delete norms;

	 //std::cout << "Created Branches for toy diagnostics" <<std::endl;
         return;	
}

FitDiagnostics::ToySampler::ToySampler(RooAbsPdf *pdf, const RooArgSet *nuisances) :
    pdf_(pdf)
{
    nuisances->snapshot(snapshot_);
}

FitDiagnostics::ToySampler::~ToySampler() 
{
    delete data_;
}

void FitDiagnostics::ToySampler::generate(int ntoys) {
    if (snapshot_.empty()) return;
    delete data_;
    data_ = pdf_->generate(snapshot_, ntoys);
}

const RooAbsCollection & FitDiagnostics::ToySampler::get(int itoy) { 
    // Freezing every nuisance leaves a single fixed prefit point.
    if (snapshot_.empty()) return snapshot_;
    return *data_->get(itoy);
}

const RooAbsCollection & FitDiagnostics::ToySampler::centralValues() {
    return snapshot_;
}
