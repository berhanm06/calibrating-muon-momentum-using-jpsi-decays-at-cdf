
#ifndef HELIX
#define HELIX (1)

#include "CotHit.hh"
#include "TMatrix.h"
#include "TVector.h"
#include "TF1.h"
#include "TRandom.h"
#include "lepton-recoil-cuts.h"

const double fudgeTridentComparison = 1.0;
const double rCal = 184.0;
const double rCal2 = rCal*rCal;
const bool debugPrintHelix = false;
const double fudgeUpstreamCemMaterial = 0.16; // AVK 29 July 2010
const double LeakageCaptureForRecoilPhoton = 0.0; // CH, AVK 18 October 2010, how much of photon leakage is detected by hadronic recoil
// conversion cross section suppression at low photon energy from Hubbell tables: Chris
static double conversionSuppression(double egamma) { return exp(-0.044/egamma)*(1.0-0.007/egamma+0.0012/(egamma*egamma));};

class Helix {

public:     //****************
  Helix();
  ~Helix();
  void setHelix(double dd, double pphi0, double ccurv, double ccott, double zz0);
  void setPhoton(double dd, double pphi0, double ccurv, double ccott, double zz0);
  void setPhotonList(int iPhoton, double dd, double pphi0, double ccurv, double ccott, double zz0);
  void setPhotonListCurvPhi0(int iPhoton, double ccurv, double phi0);
  void setPhotonFromList(int iPhoton);
  void setUElepton(double ue){ueEtLepton=ue;};
  void setD(double dd){d=dd;};
  void setNBCD(double dd){nbcd=dd;};
  void setNBCCurv(double dd){nbcc=dd;};
  void setNBCPhi0(double dd){nbcp=dd;};
  void setNBCCott(double dd){nbct=dd;};
  void setNBCZ0(double dd){nbcz=dd;};
  void setFinalD(double dd){bestd=dd;};
  void setFinalCurv(double dd){bestc=dd;};
  void setFinalPhi0(double dd){bestp=dd;};
  void setFinalCott(double dd){bestt=dd;};
  void setFinalZ0(double dd){bestz=dd;};
  void setPhi0(double pp);
  void setCurv(double cc){curv=cc;};
  void setCott(double c){cott=c;};
  void setZ0(double z){z0=z;};
  void setMass(double m){pmass=m;};
  void setQscale(double q){Qscale=q;};
  void setCov(TMatrix* ccov){delete cov; cov = ccov;};
  void makeEloss1(double radlen, double radius, double radiusPrev, double dx, double dedxconst,
		  double dedxi0, double ygamma, double yconv, double rconv, double comptonReduction, double gausparm);
  void makeQED(double yconv, double rconv);
  double getD(){return d;};
  double getNBCD(){return nbcd;};
  double getNBCCurv(){return nbcc;};
  double getNBCPt(){return 0.00211593/fabs(nbcc);};
  double getNBCPhi0(){return nbcp;};
  double getNBCZ0(){return nbcz;};
  double getNBCCott(){return nbct;};
  double getFinalD(){return bestd;};
  double getFinalCurv(){return bestc;};
  double getFinalPt(){return 0.00211593/fabs(bestc);};
  double getFinalPhi0(){return bestp;};
  double getFinalZ0(){return bestz;};
  double getFinalCott(){return bestt;};
  double getPhi0();
  double getCurv(){return curv;};
  double getCott(){return cott;};
  double getCosect(){return sqrt(1.0+cott*cott);};
  double getSint(){return 1.0/getCosect();};
  double getTheta();
  double getP(){return getCosect() * getPt();};
  double getP2(){return (1. + cott*cott) * getPt() * getPt();};
  double getNBCP2(){return (1. + nbct*nbct) * getNBCPt() * getNBCPt();};
  double getFinalP2(){return (1. + bestt*bestt) * getFinalPt() * getFinalPt();};
  double getBeta(){return getP() / getE();};
  double getBeta2(){return getP2() / getE2();};
  double getGamma(){return getE() / pmass;};
  double getGamma2(){return getE2()/(pmass*pmass);};
  double getBetaGamma(){return getP() / pmass;};
  double getBetaGamma2(){return getP2() / (pmass*pmass);};
  double getZ0(){return z0;};
  double getPt(){return 0.00211593/fabs(curv);};
  double getPx(){return cos(phi0) * getPt() ;};
  double getPy(){return sin(phi0) * getPt() ;};
  double getPz(){return cott * getPt() ;};
  double getNBCPx(){return cos(nbcp) * getNBCPt() ;};
  double getNBCPy(){return sin(nbcp) * getNBCPt() ;};
  double getNBCPz(){return nbct * getNBCPt() ;};
  double getFinalPx(){return cos(bestp) * getFinalPt() ;};
  double getFinalPy(){return sin(bestp) * getFinalPt() ;};
  double getFinalPz(){return bestt * getFinalPt() ;};
  double getOrigCosect(){return sqrt(1.0+cottOrig*cottOrig);};
  double getOrigPt(){return 0.00211593/fabs(curvOrig);};
  double getOrigP(){return getOrigCosect() * getOrigPt();};
  double getOrigPx(){return cos(phi0Orig) * getOrigPt() ;};
  double getOrigPy(){return sin(phi0Orig) * getOrigPt() ;};
  double getOrigPz(){return cottOrig * getOrigPt() ;};
  double getOrigx(){return getOrigPx()/getOrigP() ;};
  double getOrigy(){return getOrigPy()/getOrigP() ;};
  double getOrigz(){return getOrigPz()/getOrigP() ;};
  double getOrigPhotonYFSR(){return getOrigPhotonE()/getOrigP() ;};
  double getOrigPhotondRFSR();
  double getE(){return sqrt(getP2()+pmass*pmass) ;};
  double getNBCE(){return sqrt(getNBCP2()+pmass*pmass) ;};
  double getFinalE(){return sqrt(getFinalP2()+pmass*pmass) ;};
  double getE2(){return getP2()+pmass*pmass;};
  double getMass(){return pmass ;};
  double getQscale(){return Qscale ;};
  int getCharge(){return curv > 0.0 ? 1 : -1;};
  double getPar(int ipar); // 0-4 are d...z, 5 is Pt
  TMatrix* getCov(){return cov;};
  SpacePoint pointAtR(double r);  // project helix to r
  double phiAtR(double r);  // project track to r beyond solenoid
  double helixphiAtR(double r);  // project helix to r
  double zAtR(double r);
  double helixzAtR(double r);
  double tanAlphaAtR(double r);  // aspect angle
  double zprimeAtR(double r);  // dz/dr at r
  double SecOmegaAtR(double r); // secant of the 2-d aspect angle Omega
  //double sigmaD0AtR(double r);   //  calc uncert(r*phi) at radius r
  //Hit* subtractHit(Hit* h);
  double phiAtRNBC(double r);  // project track to r beyond solenoid
  double helixphiAtRNBC(double r);  // project helix to r
  double zAtRNBC(double r);
  double helixzAtRNBC(double r);
  double zprimeAtRNBC(double r);  // dz/dr at r
  double tanAlphaAtRNBC(double r);  // aspect angle

  void print();
  void moveToR(double r);
  void moveToZ(double z);
  void InitializeClus();
  void AddRadiationtoClus(double erad, double r, double phiatr, double tanalphaatr, double zatr, 
                          double zprimeatr, double yconv, double rConv, double ygamma, double gausparm);
  void saveConversionElectronForRecoil(double energy, double phiatcal, double zatcal);
  void SmearClus(float ran1Gaus01, float ran2Gaus01);
  double MovePhotonPhi(double r1, double r2, double phi1, double tanalpha); //  return phi of straight line at r2, starting from r1 with phi1 and tanalpha
  double MoveConversionPhiAtCal(double r1, double phi1, double tanalpha, double pt, int q); // propagates conversion electron to phi at calorimeter
  void DefineTrackWithConversion(double r1, double phi1, double tanalpha,
                                 double pt, int q); // sets helix parameters to conversion's
  double CesXMuon(double phiAtCal, int cesNwedgesMuon); // return local Ces X (r-phi) position in tower, corresponding to global phi for MUON
  double CesX(double phiAtCal); // return local Ces X (r-phi) position in tower, corresponding to global phi
  int iPhiAtCal(double phiAtCal); // return seed tower phi index for generated track
  int iEtaAtCal(double zAtCal); // return seed tower eta index for generated track
  int zEdgeAtCal(double zAtCal); // return code to indicate if z is near Z-edge of tower
  bool iEtaAtCalLowerHalf(double zAtCal); // return true if lower half of eta tower (ie more central half) 
  bool inTwoTowerCluster(double zatcal); // return true if z position is in two-tower cluster of generated electron
  double getEClus(){return EClus;};
  double getZClus(){return ZClus;};
  double getPhiClus(){return PhiClus;};
  int whereIsPhoton(double phiatcal, double zatcal);
  void mergePhoton(double yconv, double rconv, bool withExternalPhoton);
  double getPhotonCott(){return cottPhoton;};
  double getPhotonPhi0(){return phi0Photon;};
  double getPhotonCosect(){return sqrt(1.0+cottPhoton*cottPhoton);};
  double getPhotonP(){return getPhotonE() ;};
  double getPhotonE(){return getPhotonCosect() * getPhotonPt();};
  double getPhotonPt(){return 0.00211593/fabs(curvPhoton);};
  double getPhotonCurv(){return fabs(curvPhoton);};
  double getPhotonForRecoilPx(){return photonForRecoilPx;};
  double getPhotonForRecoilPy(){return photonForRecoilPy;};
  void getPhotonListForRecoilPxPy(double & externalPhotonListForRecoilPx, double & externalPhotonListForRecoilPy);
  double getPhotonPx(){return cos(phi0Photon) * getPhotonPt() ;};
  double getPhotonPy(){return sin(phi0Photon) * getPhotonPt() ;};
  double getPhotonPz(){return cottPhoton * getPhotonPt() ;};
  double getOrigPhotonCosect(){return sqrt(1.0+cottPhotonOrig*cottPhotonOrig);};
  double getOrigPhotonP(){return getOrigPhotonE() ;};
  double getOrigPhotonE(){return getOrigPhotonCosect() * getOrigPhotonPt();};
  double getOrigPhotonPt(){return 0.00211593/fabs(curvPhotonOrig);};
  double getOrigPhotonPx(){return cos(phi0PhotonOrig) * getOrigPhotonPt() ;};
  double getOrigPhotonPy(){return sin(phi0PhotonOrig) * getOrigPhotonPt() ;};
  double getOrigPhotonPz(){return cottPhotonOrig * getOrigPhotonPt() ;};
  double getOrigPhotonx(){return getOrigPhotonPx()/getOrigPhotonP() ;};
  double getOrigPhotony(){return getOrigPhotonPy()/getOrigPhotonP() ;};
  double getOrigPhotonz(){return getOrigPhotonPz()/getOrigPhotonP() ;};
  void killPhoton(){curvPhoton=1000.0; photonForRecoilPx = 0.0; photonForRecoilPy = 0.0; };
  void killPhotonList(){for (int iGamma=0; iGamma<nExternalPhotons; iGamma++) curvPhotonList[iGamma] = 10000.0; };
  void addConversionElectronToRecoilPhoton();
  double getDeltaUparConversionElectron(){return deltaUparConversionElectron;};
  void makeWgradFSR(double yFSR, double drFSR, double flatPhi); 
  double CoilEtLoss(const double etIncoming, const double eIncoming, bool isPhoton, const double zatcal);
  double ConversionCoilEtLoss(const double etIncoming, const double eIncoming, const double zatcal);
  double LeakageEtLoss(double etIncoming, double eIncoming, bool isPhoton, double phiAtCal, double zAtCal);
  double gainVsCesX(double cesx);
  double eScaleVsCesX(double cesx);
  bool inCrack(double phiAtCal, double zAtCal); 
  double L2D(double pt, double dr); // 2D arc-length of track with p_T=pt and over radial distance = dr
  double getTowerX0(double zatcal);
  double conversionPt[2];
  int conversionQ[2];
  double conversionR;
  bool isConversion(){ return (conversionPt[0]>1.0 && conversionPt[1]>1.0);};
  int LocationPhoton;
  int iPhiClus; // tower phi index of seed tower based on generated track
  int iEtaClus; // tower eta index of seed tower based on generated track
  double ShowerTail(const double Eincident, const double X0Coil, const double X0Traversed, const bool isPhoton);
  double GeantShowerTail(const double Eincident, const double X0Traversed, const bool isPhoton, const int iEta);
  double GeantElectronShowerTail(const double Eincident, const double X0Traversed);
  double ScintillatorSamplingFraction(const int iEta, const double leakage, const bool isPhoton);
  double nonLinearDeltaGain(const double etIncoming, const bool isPhoton);
  void zEdgeDistanceAtCal(double zAtCal, double & distToLowerEdge, double & distToUpperEdge);
  TF1 *  conversionSpectrum; // shape of photon conversion spectrum
  bool isTrident;
  double QEDweightFadinKuraev;

private:
  double d, dOrig;  // helix parameters
  double nbcd; // non-beam constrained impact parameter, AVK 23 January 2014
  double nbcc; // non-beam constrained curvature, AVK 23 December 2014
  double nbct; // non-beam constrained cot theta
  double nbcp; // non-beam constrained phi0
  double nbcz; // non-beam constrained z0
  double bestd; // final fit impact parameter, AVK 23 January 2014
  double bestc; // final fit curvature, AVK 23 December 2014
  double bestt; // final fit cot theta
  double bestp; // final fit phi0
  double bestz; // final fit z0
  double phi0, phi0Orig;
  double curv, curvOrig;
  double cott, cottOrig;
  double z0, z0Orig;  // helix parameters
  double eradadd;
  TMatrix* cov;    // cov(5,5)
  double rCov;       // radius where cov is optimized
  SpacePoint pp;       // cache of position
  double pmass; // particle mass in GeV
  double Qscale; // mass scale for QED radiation
  double EClus, ZClus, PhiClus; // calorimeter cluster position and energy
  double PhiClusOrig; // tower phi of seed tower based on generated track //OSC AVK dec 2004
  bool iPhiLowerHalf; // true if particle hits lower half of phi wedge (ie smaller phi)
  bool iEtaLowerHalf; // true if particle hits lower half of Eta tower (ie more central)
  double dPhoton,phi0Photon,curvPhoton,cottPhoton,z0Photon; // QED photon
  double dPhotonList[nExternalPhotons],phi0PhotonList[nExternalPhotons],curvPhotonList[nExternalPhotons],cottPhotonList[nExternalPhotons],z0PhotonList[nExternalPhotons]; // list of QED photons
  double dPhotonOrig,phi0PhotonOrig,curvPhotonOrig,cottPhotonOrig,z0PhotonOrig; // copy of QED photon
  double photonForRecoilPx, photonForRecoilPy; // vector sum of QED photons for recoil
  double conversionElectronPx, conversionElectronPy, conversionElectronPt; // conversion electrons vector
  double deltaUparConversionElectron; // dUpar due to conversion electrons
  double ueEtLepton; // calorimeter underlying event Et for lepton
  double expRandom();
  double logNormalRandom();
  TF1 *highEtElectronLeakage, *highEtPhotonLeakage; // distributions of leakage fraction, normalized to mean leakage
  TF1 *GeantElectronLeakage; // distributions of leakage fraction from GEANT
  TRandom* ran;
  TF1 *PearsonLargeKurtosis; // infinite kurtosis distribtuion of unit variance, AVK
};


#endif








