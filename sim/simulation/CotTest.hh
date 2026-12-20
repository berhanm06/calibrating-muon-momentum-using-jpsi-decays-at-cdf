#include "TF1.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TProfile.h"
#include "TProfile2D.h"
#include <TFile.h>
#include <fstream>
#include "Track.hh"
#include "TrackFitter.hh"
#include "CotSim.hh"

//const int nPDFs = 329; // number of PDF sets for error reweighting for NLO 
//
// this is for the LO PDFs
//const int nPDFs = 1 + 41*2 + 53*2 + 101 + 51; // LO number of PDF sets for error reweighting 
//const int nPDFsets = 7; // LO number of central PDFs (PDF groups)
//const int CentralPDF[nPDFsets] = {0,1,54,107,148,189, 290};
//
//const int nPDFs = 45 + 41 + 101 + 51 + 57 + 53; // NLO number of PDF sets for error reweighting, should be  348 total for 2017
//const int nPDFsets = 6; // NLO number of central PDFs (PDF groups)
//const int CentralPDF[nPDFsets] = {0,45,86,187,238,295};
//
//const int nPDFsets = 7; // NLO and NNLO number of central PDFs (PDF groups)
//const int nPDFs = 45 + 41 + 101 + 51 + 57 + 31 + 41; // number of PDF sets for error reweighting, # NLO and NNLO pdf sets used in 2018, 45, 41, 101, 51, 57, 31, 41 
//const int CentralPDF[nPDFsets] = {0,45,86,187,238,295,326}; // total 367
//const int nPDFs = 389; // v2
//const int CentralPDF[nPDFsets] = {0, 45, 86, 187, 238, 295, 348}; 
//
// v3
//const int nPDFsets = 8 ;
//const int nPDFs = 330 ;
//const int CentralPDF[nPDFsets] = {0, 53, 104, 153, 183, 213, 252, 291}; 
// v4
//const int nPDFsets = 10 ;
//const int nPDFs = 519 ;
//const int CentralPDF[nPDFsets] = {0, 41, 86, 139, 192, 249, 300, 401, 440, 489}; 
//
// v5
//const int nPDFsets = 8 ;
//const int nPDFs = 466 ;
//const int CentralPDF[nPDFsets] = {0, 1, 31, 61, 112, 163, 264, 365}; 
//
// v6 const int nPDFsets = 11 ; const int nPDFs = 540 ; const int CentralPDF[nPDFsets] = {0, 1, 50, 107, 146, 176, 206, 236, 287, 338, 439}; 
//

#include "pdfsets.h"

class CotTest {
public:
  CotTest();
  ~CotTest();

  void CTini();
  void CTfin();

  void loop(int n);
  void loopField(int n);
  //  void loopResTest(int n);
  void loopPsi(int n, float decay_frac, int recyclemax);
  void loopCosmicUpsilon(int n, int recyclemax);
  void loopKurtMuons(int n, int recyclemax);
  void loopWe(int n, int recyclemax);
  void loopWmu(int n, int recyclemax);
  void loopZee(int n, int recyclemax);
  void loopZmumu(int n, int recyclemax);
  void loopUpsilon(int n, int recyclemax);
  void loopSMzmumu(int n, int recyclemax);
  void computeResolutionVsMass();
  void SaveHists();
  void SaveCosmicHists();
  void SaveKurtHists();
  void SaveWHists();
  void SaveZHists();
  void SaveUpsHists(); 
  //void fillResiduals(Track& trk);
  void fillResiduals(Track& trk, int sumetbin=0, bool finalfit=false, int period=1);
  void dimuVtx(double trk1d0, double trk2d0, double trk1phi0, double trk2phi0,
               double trk1curv, double trk2curv, double &conversionx, double &conversiony);
  double convertToTau();
  void etaXiBalance(const double & bisectorPhi);
  TH1F *Phi0, *Cotth, *Upsmass, *leptonEta_mc;  
  TH1F *Phi0p[3], *Cotthp[3], *PtMup[3], *Phi0CMUPp[3], *CotthCMUPp[3], *PtMuCMUPp[3], *Phi0CMXp[3], *CotthCMXp[3], *PtMuCMXp[3], *FidMup[3]; 
  TH1D* MassDiffHepgSim, *PtDiffHepgSim, *HepgMass; 
  TProfile *PtDiffvsPt; 
  TProfile2D * strangeVsPDF;
  TH1F * strangeX, *allPartonsX;

  Det det;
  TrackFitter ff;
  CotSim cot;
  TRandom ran;
  int mode;
  bool doKaonDecay; // true for fake Ws from Kaon decay, AVK 21 January 2014
  bool NaNEvent;
  bool useBC;
  bool doMassScan;
  bool doSingleMass;
  bool doRecoilUE;
  bool muonNearZEdge;
  bool doZprimeReweighting; // true for making Zprime by re-weighting
  bool doSMReweighting; // true for making SM background by re-weighting input
  void setMode(int m) {mode = m;}
  CotSim& getCotSim() {return cot;}
  Det& getDet() {return det;}
  void makeRecoilUE(bool b) {doRecoilUE = b;}
  void setBC(bool b) {useBC = b;}
  void setbeamSpotSize(float b) {beamSpotSize = b/10000.0;}
  void setMassScan(bool b) {doMassScan = b;}
  void setSingleMass(bool b) {doSingleMass = b;}
  void setZprimeReWeighting(bool b) {doZprimeReweighting = b;}
  void setSMReWeighting(bool b) {doSMReweighting = b;}
  void setSaveRootFile (char *f) {saveRootFile = f;}
  void setwPDFFile (char *f) {wPDFFileName = f;}
  void setPDFWeightFileName (char *f) {readPDFWeightFileName = f; readPDFWeightFile.open (readPDFWeightFileName, ifstream::in); }
  void setTemplateFile1 (char *f) {vectorFileNames[1] = f;}
  void setTemplateFile2 (char *f) {vectorFileNames[2] = f;}
  void setDataFile (char *f) {vectorFileNames[0] = f;}
  void setWithPhoton(bool b) {withPhoton = b; cot.setExternalPhoton(b);}
  void setPDFstudy(bool b) {doPDFstudy = b;}
  void setDetectorSim(bool b) {doDetectorSim = b;}
  void setPromptPsiFile (char *f) {promptPsiFile = f;}
  void setUpsilonFile (char *f) {upsilonFile = f;}
  void setDecayPsiFile (char *f) {decayPsiFile = f;}
  double getBeamProfileZ0(), getBeamProfileZ0(int period);
  double weight;
  char *saveRootFile;
  char *vectorFileNames[3];
  char *wPDFFileName, *readPDFWeightFileName;
  char *promptPsiFile, *decayPsiFile, *upsilonFile;
  bool withPhoton; // is internal bremsstrahlung photon in vector file? 
  bool doPDFstudy; // turn on switch for PDF error study using weighted events
  bool doDetectorSim; // turn on switch for detector simulation for PDF error study using weighted events
  bool doElectron; // electron or muon
  bool doW; // true for W, false for Z
  bool doStrangePDF; // vary strange quark PDF 
  TFile *fmuonWbunchLum; // file for distribution of bunch luminosity of W muons
  TFile *fMinBiasSumEtVsInstLum; // file for 2D sumEt Vs InstLum histogram from zero bias
  TFile *fInstLumWmu; // file for InstLum histogram from W data (muon)
  TFile *fInstLumWe; // file for InstLum histogram from W data (electron)
  TFile *fMinBiasSumEt; // file for sumEt histogram from min bias
  TFile *fZ0BeamProfile; // file for z0 profile of beam
  TFile *fUparElectron; // file for electron underlying event corrections
  TFile *fUparUEMuon; // file for muon underlying event corrections
  TFile *fMuonMaps; // file for muon acceptance histograms
  TFile *fUEMuon; // file for muon tower energy from underlying event
  std::ifstream readPDFWeightFile;

  double interferenceCoupling;
  void calculateInterferenceCoupling();
  float zAtBeam[2], zAtDetector[2]; // of track
  float beamSpotSize; // beam spot size
  double firstTrackD0, firstTrackPhi;
  float leptonEtaCut, neutrinoEtaCut; // generator-level filter on charged lepton and neutrino to speed up code
  int pscale_npts;                // vary pscale by npts from low to high
  float pscale_low, pscale_high;
  void setScaleLoop(int n, float l, float h) {pscale_npts = n; pscale_low = l; pscale_high = h;}
  double lpx[2][2], lpy[2][2], lpz[2][2], le[2][2], lp[2][2], lm[2]; // lepton 4-vector[lepton number][true=0,recontructed=1]
  double leptonUE[2]; // store UE energy for lepton towers
  bool makeZeroHole[2]; // store the zero-ness of lepton hole ET, true if holeET=0
  double ux[2],uy[2],u[2],uphi[2]; // recoil 2-vector
  double lphi[2]; // reconstructed phi of leptons 
  double sumEt; // sum Et in the event
  double sumEtWZ; // sum Et in the event, including recoil in W,Z events
  double holeEt[2]; // Et in the lepton hole for upto two leptons
  double holeEt90, holeEt180; // Et in the lepton hole rotated by 90, 180 degrees for tuning in W data
  void setLepton4Vector(double px, double py, double pz, double m, int number, int truerec);
  void setLeptonPhi(double phi, int number);
  double getLeptonPhi(int number);
  double getLeptonPtAsymmetry();
  double getBisectorPhi();
  void AddPhotonToRecoil(double photonPx, double photonPy);
  void setRecoil(double rx, double ry, double phi0, double phi1, double cotTheta0, double cotTheta1);
  double getUx(int truerec);
  double getUPar(int truerec, double phi);
  double getUPer(int truerec, double phi);
  double getUy(int truerec);
  double getU(int truerec);
  double getUphi(int truerec);
  double makeDeltaPhi(double phi1, double phi2);
  double getdileptonPhi(int truerec);
  double getdileptonPt(int truerec);
  double getdileptonPx(int truerec);
  double getdileptonPy(int truerec);
  double getdileptonPz(int truerec);
  double getdileptonMass(int truerec);
  double getdileptonMt(int truerec);
  double getMet(int truerec);
  double getMetphi(int truerec);
  double BreitWigner(double mass, double polemass, double width);
  double InterferenceWeight(double mass, double polemass);
  double getUElepton(double phi, double cotTheta, int leptonNumber, bool isincrack);
  bool   isTightCentralMuon(double phi, double cotTheta); 
  bool   isLooseCentralMuon(double phi); 
  bool   isFiducialCentralMuon(double phi, double cotTheta, float zatmu = 300., int period = 1); 
  bool   isTightCentralElectron(double phi, double cotTheta, double pT); 
  bool   isTriggerCentralElectron(double cotTheta); 
  bool   isLooseCentralElectron(double phi, double pT); 
  double getdUParScale(double phi, double cotTheta, bool zeroHole);
  bool   holeZeroFraction(double phi);
  double dileptonMass(double e1, double e2, double px1, double px2, double py1, double py2, double pz1, double pz2);
  double beamSpotD0Dist(double z, double sumet, int period);
  double beamSpotD0(int nLepton, double dPhi, double z, double sumet, int period);
  double beamSpotD0P0(int nLepton, double c, double phi, double &p0, double z, double sumet, int period);
  double ResbosWeight(float pt, float cstheta, float csphi, int sign);
  double spin0OverSpin1Weight(float cstheta);
  double spin2OverSpin1Weight(float cstheta, double gravitonMass);
  double BosonPtWeight(float pt, float deltag2, float deltaAlphaS);
  double kFactor(double truemass);
  double tauFragmentationFunctionCalc(double x);
  double kaonSpectrumFunction(const double pT, const double powerN);
  void   fillTauFragmentationFunctionHist();
  void   fillKaonSpectrumHist();
  void   fudgePhotonAngle(double ye, double yn, double dphi, double & yGamma, double & dPhiGamma);
  //  void fetchNextEventPDFWeights();
  float pdfWeightsCTEQ[nPDFs];
  float effCMUP, effCMX, effCMUPFudge; // CMUP and CMX fiducial efficiency vs theta and phi
  double etaBalance, xiBalance;
  int flip;
  double cp[nExternalPhotons],tp[nExternalPhotons],ptp[nExternalPhotons],yp[nExternalPhotons],dphip[nExternalPhotons];
  double pte,ye,ptn,yn,dphi,cn,tn,resbosWeight,originalWeight;
  double myPtFlat, myPtFlatDelta;
  int  myPtFlat2;
  int PDFset[nPDFs];
  TFile *UpsDataFile,*PsiDataFile; 

  // mass fitting histograms 
  TH1F* hmass, *hpPt, *hpPz, *MeanCurvature_mc, *DeltaCotTheta_mc, *WEopBCMat_mc, *SumCurvature_mc, *ZEopMat_os_mc, *ZEopMat_ss_mc, *DeltaZ0_mc;
  TH1F* Cov_par[5], *Cov_NBC_par[5];
  TH2F* MeanCurvatureVsSumCurvature_mc, *MeanCurvatureVsCosThetaStar_mc;
  TH2D* Psimass_mc_fit, *Psimass_mc_fit_NBC;
  TH3D* Psimassvsrun_mc_fit, *Psimassvsrun_mc_fit_NBC;
  TH2D* Psimasscow_mc_fit, *Psimasscow_mc_fit_NBC, *Psimasssail_mc_fit, *Psimasssail_mc_fit_NBC;
  TH2D* Psimass_mc_fitSumEtp[4][3], *Psimass_mc_fit_NBCSumEtp[4][3]; 
  TH2D* Psimasscow_mc_fitSumEtp[4][3], *Psimasscow_mc_fit_NBCSumEtp[4][3], *Psimasssail_mc_fitSumEtp[4][3], *Psimasssail_mc_fit_NBCSumEtp[4][3]; 
  TH2D* Zmass_mc_fit, *Zprimemass_mc_fit, *ZmassTrack_mc_fit, *Wmt_mc_fit, *Wpt_mc_fit, *Wmet_mc_fit, *WmtWidth_mc_fit,
    *WEopBC_mc_fit, *ZEopBCMat_mc_fit, *WEopBCMat_mc_fit, *ZEopBC_mc_fit, *Zmass_loeop_mc_fit, *Zmass_hieop_mc_fit, *Wpt_loeop_mc_fit, *Wpt_hieop_mc_fit, *Zmass_lohieop_mc_fit, *ZprimeInvmass_mc_fit,
    *ZInvmass_dataPE_fit, *ZprimeInvmass_mc_total, *ZprimeInvmass_mc_accept, *GravitonInvmass_mc_total, *GravitonInvmass_mc_accept, *SneutrinoInvmass_mc_total, *SneutrinoInvmass_mc_accept, *ZmassTrack_loeop_mc_fit,
    *ZmassTrack_hieop_mc_fit, *ZmassTrack_lohieop_mc_fit;
  TH3D* Psimassvsc_mc_fit, *Psimassvsc_mc_fitp[3], *Psimassvsc_mc_fitct[8];
  TH3D* Psimassvsdcott_mc_fit, *Psimassvsdcott_mc_fitp[3], *Psimassvsphi_mc_fit[5], *Psimassvssumc_mc_fit, *Psimassvsmuphi_mc_fit, *Psimassvsmuphi_mc_fit_NBC;
  TH3D* Psimassvsmuphip_mc_fit, *Psimassvsmuphim_mc_fit, *Psimassvsmuphip_mc_fit_NBC, *Psimassvsmuphim_mc_fit_NBC;
  TH3D* Psimassvsmuphict0p_mc_fit, *Psimassvsmuphict0m_mc_fit, *Psimassvsmuphict0p_mc_fit_NBC, *Psimassvsmuphict0m_mc_fit_NBC;
  TH3D* Psimassvsmuphict1p_mc_fit, *Psimassvsmuphict1m_mc_fit, *Psimassvsmuphict1p_mc_fit_NBC, *Psimassvsmuphict1m_mc_fit_NBC;
  TH3D* Psimassvsmuphict2p_mc_fit, *Psimassvsmuphict2m_mc_fit, *Psimassvsmuphict2p_mc_fit_NBC, *Psimassvsmuphict2m_mc_fit_NBC;
  TH3D* Psimassvsmuphict3p_mc_fit, *Psimassvsmuphict3m_mc_fit, *Psimassvsmuphict3p_mc_fit_NBC, *Psimassvsmuphict3m_mc_fit_NBC;
  TH3D* Psimassvsmuphict4p_mc_fit, *Psimassvsmuphict4m_mc_fit, *Psimassvsmuphict4p_mc_fit_NBC, *Psimassvsmuphict4m_mc_fit_NBC;
  TH3D* Psimassvsc_mc_fit_NBC, *Psimassvsc_mc_fit_NBCp[3], *Psimassvsc_mc_fit_NBCct[8];
  TH3D* Psimassvssumc_mc_fit_NBC, *Psimassvsdcott_mc_fit_NBC, *Psimassvsdcott_mc_fit_NBCp[3];
  TH2D* Psimassvsc_data_fit, *Psimassvssumc_data_fit;
  TH3D* Psimassvscot1_mc_fit, *Psimassvscot1_mc_fit_NBC, *Psimassvscotp_mc_fit, *Psimassvscotp_mc_fit_NBC, *Psimassvscotm_mc_fit, *Psimassvscotm_mc_fit_NBC;
  TH3D* Psimassvscot1_mc_fitp[3], *Psimassvscot1_mc_fit_NBCp[3], *Psimassvscotp_mc_fitp[3], *Psimassvscotp_mc_fit_NBCp[3], *Psimassvscotm_mc_fitp[3], *Psimassvscotm_mc_fit_NBCp[3];
  //, *WEopBCvsEt_mc_fit, *WEopBCvsEt_lowBkg_mc_fit, *ZEopBCvsEt_mc_fit, *WEopBCvsEta_lowBkg_mc_fit, *WEopBCMatvsEta_mc_fit, *WEopBCMatvsEta_vert_mc_fit, *WEopBCvsEW_lowBkg_mc_fit, *WEopBCvsCesX_lowBkg_mc_fit, *WEopBCCoilvsEta_mc_fit;
  TH1D* Psimass_data_fit, *Zmass_data_fit, *ZInvmass_data_fit, *Zprimemass_data_fit, *ZprimeInvmass_data_fit, *ZmassTrack_data_fit, *Wmt_data_fit, *Wpt_data_fit, 
    *Wmet_data_fit, *WmtWidth_data_fit, *WEopBC_data_fit, *Zmass_ss_mc, *Zmass_os_mc, *Wmet_data_forBkg, *ZEopBC_data_fit, *ZmassTrack_loeop_data_fit, *ZmassTrack_hieop_data_fit, *ZmassTrack_lohieop_data_fit,
    *Zmass_loeop_ss_data_fit, *Zmass_hieop_ss_data_fit, *Zmass_lohieop_ss_data_fit;
  TH2D *Wmt_pdf_data_fit, *Wpt_pdf_data_fit, *Wmet_pdf_data_fit, *WptCN_pdf_data_fit;
  TH2D *Wmt_pe_data_fit, *Wpt_pe_data_fit, *Wmet_pe_data_fit;
  //TH3D *Wmt_pdf_mc_fit, *Wpt_pdf_mc_fit, *Wmet_pdf_mc_fit, *pdf_m_y_weight, *Wmt_pdf_flavor_fit, *Wmt_pdf_valence_fit;
  TH2D* selected_pdf_y_weight, *all_pdf_y_weight, *selected_pdf_log10x_weight, *all_pdf_log10x_weight, *selected_pdf_leptonEta_weight, *all_pdf_leptonEta_weight;
  TH2D* Upsmass_mc_fit;
  TH2D* Upsmass_mc_fitSumEtp[4][3]; 
  TH2D* Upsmass_mc_fit_NBC, *Upsmass_mc_fit_New, *Upsmass_mc_fit_55;
  TH2D* Upsmass_mc_fit_NBCSumEtp[4][3], *Upsmass_mc_fit_NewSumEtp[4][3], *Upsmass_mc_fit_55SumEtp[4][3]; 
  TH3D* Upsmassvsc_mc_fit, *Upsmassvsdcott_mc_fit, *Upsmassvsphi_mc_fit[5], *Upsmassvssumc_mc_fit, *Upsmassvsmuphi_mc_fit, *Upsmassvsdcott_mc_fitp[3];
  TH3D* Upsmassvscotp_mc_fit, *Upsmassvscotm_mc_fit, *Upsmassvsphip_mc_fit, *Upsmassvsphim_mc_fit, *Upsmassvscotp_mc_fit_NBC, *Upsmassvscotm_mc_fit_NBC, *Upsmassvsphip_mc_fit_NBC, *Upsmassvsphim_mc_fit_NBC;
  TH3D* Upsmassvscotp_mc_fitp[3], *Upsmassvscotm_mc_fitp[3], *Upsmassvscotp_mc_fit_NBCp[3], *Upsmassvscotm_mc_fit_NBCp[3];
  TH3D* Upsmassvsphi1_mc_fit, *Upsmassvsphi1_mc_fit_NBC;
  TH3D* Upsmassvscot1_mc_fit, *Upsmassvscot1_mc_fit_New, *Upsmassvsdcott_mc_fit_New, *Upsmassvscot1_mc_fitp[3], *Upsmassvscot1_mc_fit_Newp[3], *Upsmassvsdcott_mc_fit_Newp[3];
  TH3D* Upsmassvsdcott_mc_fit_NBCp[3], *Upsmassvscot1_mc_fit_NBCp[3];
  TH3D* Upsmassvsc_mc_fit_NBC, *Upsmassvsdcott_mc_fit_NBC, *Upsmassvsphi_mc_fit_NBC[5], *Upsmassvssumc_mc_fit_NBC, *Upsmassvsmuphi_mc_fit_NBC, *Upsmassvscot1_mc_fit_NBC;
  TH3D* Upsmassvsc_mc_fitp[3], *Upsmassvsdcott_mc_fitSumEtp[4][3], *Upsmassvssumc_mc_fitSumEtp[4][3], *Upsmassvsmuphi_mc_fitSumEtp[4][3];
  //*Upsmassvsphi_mc_fitSumEtp[5][4][3], 
  TH3D* Upsmassvscot1_mc_fitSumEtp[4][3];  
  TH3D* Upsmassvsc_mc_fit_NBCp[3], *Upsmassvsdcott_mc_fit_NBCSumEtp[4][3], *Upsmassvssumc_mc_fit_NBCSumEtp[4][3], *Upsmassvsmuphi_mc_fit_NBCSumEtp[4][3];
  //*Upsmassvsphi_mc_fit_NBCSumEtp[5][4][3]
  TH3D* Upsmassvscot1_mc_fit_NBCSumEtp[4][3];
  TH3D* Upsmassvsrun_mc_fit, *Upsmassvsrun_mc_fit_NBC, *Upsmassvsrun_mc_fit_New;
  TH2D* Upsmassvsc_data_fit, *Upsmassvssumc_data_fit;
  TH2D* Upsmassvsc_data_fitSumEtp[4][3], *Upsmassvssumc_data_fitSumEtp[4][3];
  
  TH1F* hpPt_New, *hpPz_New, *MeanCurvature_mc_New, *SumCurvature_mc_New, *DeltaCotTheta_mc_New, *hPt_New, *hPz_New, *Cotth_New;
  TH1F* hpPt_55, *hpPz_55, *MeanCurvature_mc_55, *SumCurvature_mc_55, *DeltaCotTheta_mc_55, *hPt_55, *hPz_55, *Cotth_55;
  TH1F* UpsCosPsi, *UpsCosPhi, *UpsCosXY, *UpsCosZ, *UpsCosThetaStar;
  TH1F* A0, *A1, *A2, *A3, *A4, *A5, *A6, *A7;
  
  TProfile *WEopBC1vsCosect_mc, *WEopBC2vsCosect_mc;
  TH2D* WmtvsUt_mc, *cubrtYsqrtdR_out_mc, *cubrtYsqrtdRcuts_out_mc;
  TH1D* DeltaUparConversionElectron;
  TH1F * pdf_logWeight, *pdf_m, *pdf_selected_logWeight;
  TH1D* hFracMassDiff;
  
  // upsilon histograms
  TH1F* pPtMu_New, *mPtMu_New;
  TH1D* ppZ0BCDiffNew, *ppphiBCDiffNew, *ppD0BCDiffNew, *ppcurvBCDiffNew, *ppcotBCDiffNew, *ppptBCDiffNew, *pmZ0BCDiffNew, *pmphiBCDiffNew, *pmD0BCDiffNew, *pmcurvBCDiffNew, *pmcotBCDiffNew, *pmptBCDiffNew;
  TH1F* DeltaZ0_mcSumEtp[4][3], *DeltaZ0NBC_mcSumEtp[4][3], *DeltaZ0New_mcSumEtp[4][3];
  TH1F* D0NBC_mcSumEtp[4][3], *D0NBCHighCot_mcSumEtp[4][3], *D0NBCLowCot_mcSumEtp[4][3];
  TH1F* Z0NBC_mcSumEtp[4][3], *Z0_mcSumEtp[4][3], *Z0New_mcSumEtp[4][3];
  TH1F* D0NBC_mcp[3], *D0mcp[3], *D0mcSumEtp[4][3];
  TH1F* NCotHitSLSumEtp[8][4][3], *NCotHitNewSLSumEtp[8][4][3];
  TH1F* UpsDataSumEtp[3],*PsiDataSumEtp[3];
  TH1F* MassDiffNew_mc, *MassDiffNew_mcSumEtp[4][3];
  TH1D* MassDiff_mcSumEtp[4][3];
  TH1F* NCotHitSL[8], *NCotHitNewSL[8];
  TH1F* SumEtp[3], *SqrtSumEtp[3];
  TH1F* NBCSumEtp[3], *NBCSqrtSumEtp[3];
  TH1D *ZZ0BCDiff_mcp[3], *ZZ0BCDiffNew_mcp[3], *ZZ0BCDiff_mcSumEtp[4][3], *ZZ0BCDiffNew_mcSumEtp[4][3], *ZZ0NewDiff_mcSumEtp[4][3];
  TH1D *ZcurvBCDiff_mcp[3], *mZcurvBCDiff_mcp[3], *pZcurvBCDiff_mcp[3], *ZcurvBCDiffNew_mcp[3], *ZcurvBCDiff_mcSumEtp[4][3], *pZcurvBCDiff_mcSumEtp[4][3], *mZcurvBCDiff_mcSumEtp[4][3], *ZcurvBCDiffNew_mcSumEtp[4][3], *ZcurvNewDiff_mcSumEtp[4][3], *pZcurvNewDiff_mcSumEtp[4][3], *mZcurvNewDiff_mcSumEtp[4][3];
  TH1D *ZcotBCDiff_mcp[3], *ZcotBCDiffNew_mcp[3], *ZcotBCDiff_mcSumEtp[4][3], *ZcotBCDiffNew_mcSumEtp[4][3];
  TH1D *ZD0BCDiff_mcp[3], *ZD0BCDiffNew_mcp[3], *ZD0BCDiff_mcSumEtp[4][3], *ZD0BCDiffNew_mcSumEtp[4][3];
  TH1D *ZphiBCDiff_mcp[3], *ZphiBCDiffNew_mcp[3], *ZphiBCDiff_mcSumEtp[4][3], *ZphiBCDiffNew_mcSumEtp[4][3];
  TH1D *ZptBCDiff_mcp[3],*pZptBCDiff_mcp[3],*mZptBCDiff_mcp[3], *ZptBCDiffNew_mcp[3], *ZptBCDiff_mcSumEtp[4][3], *pZptBCDiff_mcSumEtp[4][3], *mZptBCDiff_mcSumEtp[4][3], *ZptBCDiffNew_mcSumEtp[4][3], *ZptNewDiff_mcSumEtp[4][3],*pZptNewDiff_mcSumEtp[4][3], *mZptNewDiff_mcSumEtp[4][3] ;
  TH1F* UpsCosPsivsCot[10],*UpsCosPhivsCot[10],*UpsCosPsivsPTUps[10],*UpsCosPsivsPZUps[10];
  TH1F* DiMuVtxR, *DiMuVtxProjR, *DiMuVtxProjRLowPT, *DiMuVtxProjRHighPT, *PseudoDecayTime;

  // muon fiduciality
  TH1D* h_zatmu0;
  TH1D* h_zatmu1;
  TH2D* h_zatmu2D;
  TH1D* ZatMup[3];
  TH2D* ZatMu1v2p[3];
  TH2D* ZatMuvPhip[3];
  
  // cosmics histograms
  TH1F *DPt, *DPt_zvtx;
  TH1F *DPtPlus;
  TH1F *DPtMinus;
  TH1F *DCurv;
  TH1F *DPhi0;
  TH1F *DD0;
  TH1F *DCotTheta;
  TH1F *DZ0;
  TProfile *DPtvsZ, *DPtvsAbsZ;
  TProfile *xPartonVsMt, *xPartonRatioVsMt;
  TProfile *DPtvsPhi;
  TProfile *DPtvsD0;
  TH1F *NumHits;
  TH2F *xPartonLog10;
  TH1F *Curv, *CotT, *Z0, *T0, *D0, *CosmicPhi0, *Pt, *Chi2, *Transitions, *kaonPtTrue, *kaonSpectrumCDF; 

  TH1F* hTpar[5],*hPt, *hPz, *hPtWZe, *hEoPWZe, *hEtWZe, *hPtWZmu;
  TH1F* NCotHit_mc, *ZMuatMu_mc, *PhiMuatMu_mc, *ZEatCal_mc, *PhiEatCal_mc;
  TH1F* hDpar[6], *DZEatCal, *DRPhiEatCal;
  TH1F* hDparNorm[5];
  TH1F* hA1Norm01,*hA2Norm01;
  TProfile* halows2,*hahghs2,*halowc2,*hahghc2;
  TProfile* halows,*hameds,*hahghs,*halowc,*hamedc,*hahghc;
  TH1F* hchi0,*hchi1;
  TProfile* hchip;
  TH1F *hresa,*hress;
   
  TH1D *FitResidualsSLSumEtp[8][4][3];
  TH1D *FinalFitResidualsSLSumEtp[8][4][3];
  TH1F *FitResidualsSL[8];  // track hit residuals per superlayer
  TH1F *ZmassTrack,*ZmassCal,*Zpt_mc,*ZmassTrue,*ZUt_mc,*ZUeta_mc,*ZUxi_mc, *ZdUphiLep_mc, *ZdUphiPt0_mc, *ZdUphiPt8_mc, *ZdUphiPt15_mc, *ZleptonPtAsymmetry0_mc, *ZleptonPtAsymmetry8_mc, *ZleptonPtAsymmetry15_mc, *ZdUphiLepAsym1_mc, *ZdUphiLepAsym2_mc;
  TProfile *BalancevsZpt_mc, *BalancevsZpt1_mc, *BalancevsZpt2_mc, *BalancevsZptS_mc, *BalancevsZptS1_mc, *XiBalancevsZptS1_mc, *BalancevsZptS2_mc, *XiBalancevsZptS2_mc, *WUparvsdUphi_mc, *BalancevsZpeta_mc, 
    *WUparvsU_mc, *WUparvsUphi_mc, *WUparvsMetphi_mc, *WUparvsLepphi_mc, *ZleptonPtAsymmetryvsZpt_mc,
    *WUparvsMt_mc, *XiBalancevsZpt1_mc, *XiBalancevsZpt2_mc, *Ut2vsZpt2_mc, *RecoilResponse_mc, *RecoilvsZpt_mc;
  TH1F *EtaBalance_mc, *XiBalance_mc, *SigmaBalancevsZpt1_mc, *SigmaXiBalancevsZpt1_mc, *SigmaBalancevsZpt2_mc, *SigmaXiBalancevsZpt2_mc, *WUt_mc,*WUpar_mc,
    *WUper_mc,*WUphi_mc,*WMetphi_mc,*CosecTheta_mc, *ZatCal_mc, *WdUphi_mc, *WdUphiGen_mc, *WUtGen_mc, *WUparGen_mc,*WLepphi_mc, *CotTheta_mc,  
       *WLepphiCMUP_mc,*WLepphiCMX_mc; 
  TH2F *WUparVsEt_mc, *ZdUphiPtBins_mc, *ZdBisectorphiPtBins_mc, *ZdDilptphiPtBins_mc, *TransitionsVsChi2_mc;
  TH1D *QEDPhotonPt, *HoleEt, *HoleEtCuts, *HoleEt180Cuts, *CollinearQEDPhotonPt, *KnockoutQEDPhotonPt, *RecoilQEDPhotonPt, *CollinearQEDPhotonLogPt, *KnockoutQEDPhotonLogPt, *RecoilQEDPhotonLogPt;
  TProfile *HoleEtvsEta, *HoleEtvsUpar, *HoleEtvsEtaCuts, *HoleEtvsUparCuts, *HoleEtvsUparCutsHoleRemoved, *HoleEtvsUperCuts, *HoleEtvsUper90Cuts, *HoleEtvsUper180Cuts, 
    *HoleLog10EtvsUparCuts;
  TH1D *ClusterEtCuts;
  TProfile *ClusterEtvsEtaCuts, *ClusterEtvsUparCuts;
  TH1F *SumET, *SqrtSumET;
  TH2D *zSiliVsEop_mc;
  TH2D *photonETvsEtaPhi, *photonEThadLeakagevsEtaPhi;
  TH2F *WChi2vsD0_mc, *ZChi2vsD0_mc, *WTransitionsvsD0_mc, *ZTransitionsvsD0_mc;

  // simulation validation histograms
  TH1F *MuEMClusE;
  TH1F *HiPtConvCurv, *LoPtConvCurv, *ConvCurv, *yConv, *OneConvCurv, *ConvR;
  TH1F *ZAll, *ZPass, *ZAllHighMass, *ZPassHighMass, *ZAllP, *ZPassP, *ZAllHighMassP, *ZPassHighMassP;
  TProfile *WpD0vsCotTheta, *WmD0vsCotTheta, *WpD0vsPtInv2, *WmD0vsPtInv2, *WD0vsPtInv2;
  TH1F *UpsBCnBCPtDiff;

  // some E/p histograms
  TProfile* EOPvET_mc, *EOPvETPT_mc;
  TH1F *CosecTheta_allEop_mc, *CosecTheta_tailEop_mc, *CosecTheta_tailFraction_mc;

  TF1 *SumEt, *SumEt1; // sum Et distributions in Min Bias events from data (total and single interaction unsmeared)
  TF1 *tauFragmentationFunction; // ratio of decay lepton energy to original tau energy, AVK 
  TH1F *tauFragmentationFunctionHist; // ratio of decay lepton energy to original tau energy
  TH1F *kaonSpectrumHist; // kaon pT spectrum, AVK 22 january 2014
 
  // underlying event histograms
  TH1F *z0BeamProfile, *z0BeamProfilep1, *z0BeamProfilep2, *z0BeamProfilep3; // z0 histogram of beam profile 
  TH1F *MBSumEtNewSqrt; // sumEt histogram from min bias data
  TH2F *MBSqrtSumEtVsLumInstMB; // sumEt vs InstLum 2D histogram from zero bias data
  TH1F *LumInstWmu; // bunch luminosity histogram from W muon data
  TH1F *LumInstWe; // bunch luminosity histogram from W electron data
  TH1F *LumInstZmu; // bunch luminosity histogram from Z muon data
  TH1F *LumInstZe; // bunch luminosity histogram from Z electron data
  TH1F *muonWbunchLum; // bunch luminosity histogram from W muon data
  TH1F *electronSevenTowerEt; // seven tower Et from W->e data
  TH1F *electronSevenTowerLogEt; // Log10 of seven tower Et from W->e data
  TH1F *electronTwoTowerLogEt; // Log10 of two tower Et from W->e data  
  TH2F *electronTwoSevenETRatLog10ET; // ratio of two/seven tower Et, vs Log10 of seven tower Et from W->e data  
  TH2F *muonOneThreeETRatLog10ET; // ratio of one/three tower Et, vs Log10 of three tower Et from W->mu data  
  TH1F *muonThreeTowerEt; // three tower Et from W->mu data
  TH1F *muonThreeTowerLogEt; // Log10 of three tower Et from W->mu data
  TH1F *muonOneTowerLogEt; // Log10 of one tower Et from W->mu data
  TH1F *muonTwoTowerLogEt; // Log10 of two tower Et from W->mu data
  TH1F *muonElossLogEt; // Log10 of muon Et loss in EM calorimeter
  TH1F *nAdditionalInteractions; // number of poisson additional interactions
  TH1F *leakageFractionHist[6]; // plot of leakage fraction for a fixed energy
  TH1F *leakageX0Hist; // plot of leakage x0 traversed
  TH1F *SevenTowerZeroFractionVsUParMC;
  TH1F *SevenTowerRateVsUParMC;
  TH1F *ThreeTowerZeroFractionVsUParMC;
  TH1F *ThreeTowerRateVsUParMC;

  // histograms for muon detector geometry maps 
  TH1F*  effcotCMUP; 
  TH1F*  effcotCMX; 
  TH1F*  effphiCMUP; 
  TH1F*  effphiCMX; 
 
  void show(int m);
  void sumResiduals(Track& trk);
  /*
  double resSum_y0[500][96]; // sum y
  double resSum_x0[500][96]; // sum x
  double resSum_xy[500][96]; // sum x*y
  double resSum_xx[500][96]; // sum x*x
  double resSum_nn[500][96]; // n
  double resSum_dy[500][96]; // answer, delta (r*dphi)
  double resSum_dr[500][96]; // answer, delta r
  */

  TH1F* hresr0,*hresr,*hresp0,*hresp;
  TH1F* halp0,*halp1,*halp2;

  TProfile* hrvw,*hrvwp[4],*hrvwpz[4][3];
  TProfile* hrvp,*hrvpsl[8],*hrvpslz[8][3];
  TProfile* hrvz,*hrvzsl[8],*hrvzslp[8][4];
  TProfile* hrvt,*hrvtsl[8],*hrvtslp[8][4];
  TProfile* hdvp,*hdvt,*hdvz,*hdvtp[4],*hdvpt[3],*hdvzp[3];

};

