#ifndef COTSIM
#define COTSIM (1)

#include "TH2.h"
#include "TF1.h" 
#include "TFile.h"
#include <math.h>
#include <TLorentzVector.h>

class TRandom;
class CotHit;
class Helix;
class Det;

const int QEDgenerator = 3; // 0=WGRAD, 1=PHOTOS_Exponentiation, 2=HORACE, 3=PHOTOS N-gamma using 1-gamma spectrum

const int NLAYERS = 32; // number of radial layers in material map
const int NZBIN = 333*3; // AVK 3September09, don't compress the silimap if multiply array Nbins *3
const int NPHIBIN = 1001;

const int NZBIN_COSMICZSCAN = 100;
 
const double x0cot = 0.017/96.0;  // 1.7% X0 over 96 wires in COT
const float bremsYcut = 0.00001; // AVK 5 march 2016, default was 0.0001, try 0.00001
const float nBrems = -1.333333*log(bremsYcut) - 1.333333*(1-bremsYcut) 
                   + 0.5*(1-bremsYcut)*(1-bremsYcut);
const double siliZthird = 2.41*1.26; // Z of radiating material to 1/3 power, 2.41 is silicon value, 1.5074 is Beryllium value
const double siliZ = siliZthird * siliZthird * siliZthird;
const double siliZ2 = siliZ*siliZ;
const float alphaZ2 = siliZ2/(137.0*137.0);
const float fZ = alphaZ2*(1./(1+alphaZ2)+ 0.20206 - 0.0369*alphaZ2 +
                          0.0083*alphaZ2*alphaZ2 - 0.002*alphaZ2*alphaZ2*alphaZ2);
const float bremCor = 1./9.*(siliZ2 + siliZ)/(siliZ2*(log(184.15/siliZthird) - fZ) + siliZ*log( 1194./(siliZthird * siliZthird) ) );
const float nBremsCor = nBrems + bremCor*(-log(bremsYcut)-(1-bremsYcut)); // its value is 11.67 AVK
const float x0ForConv = 7.0/9.0 - bremCor/6.0; // was 54, corrected to 6 
const double alphaOverPi = 1.0/(137.0 * 3.14159); // AVK 2 August 2010, effective radiator x0 for photon splitting to electron-positron
const bool debugPrint = false;
const bool applyEEDLcorrection = true;
const double EEDLcorrection = 1.004; // AVK 27 July 2001, preserve original normalization if EEDL correction is applied
const double yRangeLPM = 0.05; // test for LPM suppression in the range ygamma < yRangeLPM  CH/AVK 31 August 09
class CotSim {
public:
  CotSim():sl1Eff(1.0),sl2Eff(1.0),hitEff1(1.0),hitEff2(1.0),hitEffFraction2(0.0),hitSig1(0.0200),hitSig2(0.0200),hitSigFraction2(0.0),hitSigScaleFactor(1.0),hitSL0smear(0.0),
           scaleMaterial(1.0),scaleRadLen(1.0),scaleRadLenWvsZ(1.0),ax(0),ay(0),MCSlogxThreshold(0.044),MCSlogxThresholdVsCotT(0.0),
           doMcs(false),isJpsi(false),isWZ(false),doEloss(false),doQED(false),withExternalPhoton(false),doWgradFsr(false),genStyle(0),
           doW(false) { CSini(); }
  ~CotSim(){if (fWgradFSRydRmu) fWgradFSRydRmu->Close(); if (fWgradFSRydRe) fWgradFSRydRe->Close(); CSfin(); }

  void CSini();
  void CSfin();

  void genTrk(Helix*  h);
  void genHit(CotHit* hit, Helix*  h, bool doComptonForExternalPhoton=true, float sumET=-999., int period=1);
  void setRandom(TRandom* r) {ran = r;}
  void setDet(Det* d) {det = d;}
  void setSLEff(double e1, double e2) {sl1Eff = e1; sl2Eff = e2;}
  void setHitEff(double e1, double e2, double frac) {hitEff1 = e1; hitEff2 = e2; hitEffFraction2 = frac;}
  void setHitSigPars(double e1, double e2, double frac) {hitSigScaleFactor = e1; hitSL0smear = e2; hitSigFraction2 = frac;}
  void setMCSlogxThreshold(double s) {MCSlogxThreshold = s;}
  void setMCSlogxThresholdVsCotT(double s) {MCSlogxThresholdVsCotT = s;}
  void setScaleMaterial(double s) {scaleMaterial = s;}
  void setScaleRadLen(double s) {scaleRadLen = s;}
  void setScaleRadLenWvsZ(double s) {scaleRadLenWvsZ = s;}
  void setApplyCosmicZScan(bool d) { applyCosmicZScan = d;}
  // the tilt of the magnetic field in radians
  void setField(double aax, double aay) { ax = aax; ay=aay;}
  void setMcs(bool d) { doMcs = d;}
  void setQED(bool d) { doQED = d;}
  void setExternalPhoton(bool d) { withExternalPhoton = d;}
  void setWgradFsr(bool d) { doWgradFsr = d;}
  void setEloss(bool d) { doEloss = d;}
  void setKaonDecay(bool d) { makeKaonDecay = d;}
  void setJpsi(bool d) { isJpsi = d;}
  void setWZ(bool d) { isWZ = d;}
  void setDoW(bool d);
  void setGenStyle(int i) { genStyle = i;}
  void setPsi(TLorentzVector mypsi) { psi = mypsi;}
  void setEspec(double myespec) { espec = myespec; }
  void setPzspec(double mypzspec) { pzspec = mypzspec; }
  double getEspec() { return espec; }
  double getPzspec() { return pzspec; }
  void loadMaterialMaps();
  void getMaterialMap(const int & layer, const double & z, const double & zMin, const double & zMax, const double & phi, 
                      double & x0, double & dEdxConst, double & dEdxI0);
  void getYdRWgradFSR(double & yFSR, double & drFSR, bool doMuon);
  void makeQEDRadiation(Helix & h);
  bool suppressBrem(double ygamma, double energy, double x0, double localr, double localdr, double dedxconst, double dedxIO, double localZ, int iLayer);
  double comptonToConversionXSRatio (double egamma) {return exp(2.35*exp(-1.158*egamma) + 2.415*exp(-15.8*egamma) - 5.213 - 0.151*egamma);}
  double ELPM(double x0, double dE, double localr, int iLayer, double localZ); 

  //float  X0Map[NLAYERS][NZBIN][NPHIBIN];
  //float  dEdxConstMap[NLAYERS][NZBIN][NPHIBIN]; 
  //float  dEdxI0Map[NLAYERS][NZBIN][NPHIBIN];
  //float loZBinEdge[NLAYERS], hiZBinEdge[NLAYERS],layerR[NLAYERS],layerDR[NLAYERS];
  //int nZBins[NLAYERS], nPhiBins[NLAYERS];
  //float cosmicZScanRatio[NZBIN_COSMICZSCAN];
  float ***X0Map;
  float ***dEdxConstMap;
  float ***dEdxI0Map;
  float *loZBinEdge, *hiZBinEdge, *layerR, *layerDR;
  int *nZBins, *nPhiBins;
  float *cosmicZScanRatio;

  float cosmicZScanRatioZmax, cosmicZScanRatioZmin;
  int cosmicZScanRatioNbins;

  TF1 *bremsSpectrum, *bremsSpectrumCor, *comptonSpectrum; // y distribution of bremsstrahlung spectrum and compton scattering spectrum
  TFile *fWgradFSRydRmu; // muon file for WGRAD FSR y(gamma) vs dR(lepton,gamma)
  TFile *fWgradFSRydRe; // electron file for WGRAD FSR y(gamma) vs dR(lepton,gamma)
  TH2D *hWgradFSRydRmu; // muon 2D histogram for WGRAD FSR y(gamma) vs dR(lepton,gamma)
  TH2D *hWgradFSRydRe; // electron 2D histogram for WGRAD FSR y(gamma) vs dR(lepton,gamma)

  bool makeKaonDecay;

  TLorentzVector psi;
  double espec, pzspec;
  
private:
  TRandom* ran;
  Det* det;
  double sl1Eff, sl2Eff;
  double hitEff1, hitEff2, hitEffFraction2;
  double hitSig1, hitSig2, hitSigFraction2, hitSigScaleFactor, hitSL0smear;
  double scaleMaterial; // scale the amount of material for dE/dx
  double scaleRadLen; // scale the amount of material for Radiation Lengths
  double scaleRadLenWvsZ; // scale the amount of material for Radiation Lengths different W vs Z
  double ax,ay;  // field direction
  double MCSlogxThreshold; // layer thickness threshold for logX term in MCS to kick in, AVK July 1, 2015  
  double MCSlogxThresholdVsCotT; // layer thickness threshold increase with CotTheta for logX term in MCS to kick in, AVK July 29, 2015  
  bool doMcs;
  bool isJpsi;
  bool isWZ;
  bool applyCosmicZScan;
  bool doEloss;
  bool doQED;
  bool withExternalPhoton;
  bool doWgradFsr;
  int genStyle;
  bool doW;
  bool madeQEDPhoton;
  double splittingEffectiveRadiator; // AVK 2 August 2010, effective radiator x0 for photon splitting to electron-positron
  bool _doComptonForExternalPhoton;
};

#endif








