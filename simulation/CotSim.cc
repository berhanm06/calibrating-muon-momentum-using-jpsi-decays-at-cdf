/*

true stereo track is not a constant r, but that convention is used here
with zero coords being wire coord at z = 0

r^2 = r0^2 = (alpha*z)^2
tan(phi - phi0) = alpha*z/r

*/

#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include "TRandom.h"
#include "CotSim.hh"
#include "CotHit.hh"
#include "Det.hh"
#include "Helix.hh"
#include "TH2.h"
#include "TH1.h"
#include "TFile.h"
#include <TChain.h>
#include <TLorentzRotation.h>

void
CotSim::CSini() {

  loZBinEdge = new float[NLAYERS];
  hiZBinEdge = new float[NLAYERS];
  layerR  = new float[NLAYERS];
  layerDR = new float[NLAYERS];
  nZBins   = new int[NLAYERS];
  nPhiBins = new int[NLAYERS];
  cosmicZScanRatio = new float[NZBIN_COSMICZSCAN];

  X0Map = new float**[NLAYERS];
  dEdxConstMap = new float**[NLAYERS];
  dEdxI0Map = new float**[NLAYERS];
  for (int il=0; il<NLAYERS; ++il) {
    X0Map[il] = new float*[NZBIN];
    dEdxConstMap[il] = new float*[NZBIN];
    dEdxI0Map[il] = new float*[NZBIN];
    for (int iz=0; iz<NZBIN; ++iz) {
      X0Map[il][iz] = new float[NPHIBIN];
      dEdxConstMap[il][iz] = new float[NPHIBIN];
      dEdxI0Map[il][iz] = new float[NPHIBIN];
    }
  }

  fWgradFSRydRmu = 0;
  fWgradFSRydRe  = 0;
}

void CotSim::CSfin() {
  delete [] loZBinEdge;
  delete [] hiZBinEdge;
  delete [] layerR;
  delete [] layerDR;
  delete [] nZBins;
  delete [] nPhiBins;
  delete [] cosmicZScanRatio;

  for (int il=0; il<NLAYERS; ++il) {
    for (int iz=0; iz<NZBIN; ++iz) {
      delete [] X0Map[il][iz];
      delete [] dEdxConstMap[il][iz];
      delete [] dEdxI0Map[il][iz];
    }
    delete [] X0Map[il];
    delete [] dEdxConstMap[il];
    delete [] dEdxI0Map[il];
  }
  delete [] X0Map;
  delete [] dEdxConstMap;
  delete [] dEdxI0Map;

}

void CotSim::genTrk(Helix* h) {

  double d,p,c,t,z,pt;
  if(genStyle==1) {
    d = p = c = t = z = 0.0;
  } else if(genStyle==2) {
    d = p = t = z = 0.0;
    pt = 1.0;
    c = 0.00211593/pt; 
  } else if(genStyle==3) {
    d = c = 0.0;
    p = ran->Uniform()*2*M_PI;
    t = 2*(ran->Uniform()-0.5);
    z = ran->Gaus(0.,25.0);
  } else {  // this is a data-like distribution
    d = 0.0;
    p = ran->Uniform()*2*M_PI;
    pt = -3.0*log(ran->Uniform())+0.5;  //  0.5 + e^-3*pt 
    c = 0.00211593/pt;
    if(ran->Uniform()<0.5) c = -c;
    t = 2*(ran->Uniform()-0.5);
    z = ran->Gaus(0.0,25.0);
  }

  h->setHelix(d,p,c,t,z);
}

// take a trajectory, simulate hits and fill the array of hits
void CotSim::genHit(CotHit* hit, Helix* hp, bool doComptonForExternalPhoton, float sumET, int period) {

  float interceptsl[8] = {0.83, 0.76, 0.87, 0.83, 0.92, 0.89, 0.92, 0.91};
  float slopesl[8] = {-0.0007, -0.0005, -0.0006, -0.0006, -0.0005, -0.0003, -0.0002, -0.0002};

  float dinterceptw[8] = {0.003, 0.002, 0.001, 0., 0.001, 0., 0., -0.009};
  float dslopew[8] = {0.00002, 0.00001, 0.00002, 0.00001, 0.00001, 0.00001, 0., 0.};

  float correlationint[8] = {0.03, 0.056, 0.027, 0.046, 0.016, 0.029, 0.019, 0.023};
  float correlationslope[8] = {-0.000026, -0.00004, 0.000005, 0.000012, 0.000049, -0.000015, -0.000018, -0.000017};

  if (period==1) {
    interceptsl[0] = 0.81;
    slopesl[0] = -0.0008;
    correlationint[0] = 0.034;
    correlationslope[0] = -0.00002;
  }

  Helix& h = *hp;

  h.InitializeClus();

  _doComptonForExternalPhoton = doComptonForExternalPhoton;

  const bool doPtLossPrintout = false;
  const bool doNonuniformBfield = false; // AVK implement non-uniform Magnetic field 25 April 2015
  //  double initialPt = h.getPt();
  double myCott = h.getCott();
  double myCotq = h.getCurv()*myCott;
  if (doNonuniformBfield) {
    //    std::cout << " entering genHit " << std::endl;
    //    double updateCurv = h.getCurv()/1.000695;
    //    h.setCurv(updateCurv);
  }
  double drMcs = 0;
  //const double MCSfudge = 1.*scaleMaterial; // fudge to match favorite mass distribution -- 13 June 2024 reduce by 9% according to 2209.10251; final 94% from upsilons
  //const double MCSfudge = 1.; // fudge to match favorite mass distribution -- 13 June 2024 reduce by 9% according to 2209.10251; final 94% from upsilons
  //const double MCSfudge = 0.95; // fudge to match favorite mass distribution -- 13 June 2024 reduce by 9% according to 2209.10251; final 94% from upsilons
  const double MCSfudge = 0.88 + 0.42*(fabs(myCott) - 0.5); // fudge for silicon, less scattering to model BC mass distributions including Lxy>0 (sim too wide)  
  //const double MCSfudge = 0.88; // fudge for silicon, less scattering to model BC mass distributions including Lxy>0 (sim too wide)  
  //const double MCSfudge = 1.; // fudge to match favorite mass distribution -- 13 June 2024 reduce by 9% according to 2209.10251
  double x0CotPLC = x0cot*h.SecOmegaAtR(layerR[NLAYERS-1]);
  //double drTheta0 = (0.0136/h.getP())*sqrt(x0CotPLC)*(1.0 + 0.038*logx0CotPLC); // expected multiple scattering in one wire
  //double drTheta0 = MCSfudge*(0.0136/h.getP())*sqrt(x0CotPLC); // expected multiple scattering in one wire
  const double cotfudge = myCotq < 0 ? 1.36 * (0.89 + 0.6*myCott*myCott) : 1.36*(0.85 - 0.02*myCott + 0.04*myCott*myCott) ; // applied because x/X0 in NIM used mean length instead of total COT path length
  //const double cotfudge = 1.36 * 0.97; // applied because x/X0 in NIM used mean length instead of total COT path length
  //const double cotfudge = 1.;
  x0CotPLC *= cotfudge;
  //double logx0CotPLC = log(96.0*x0CotPLC)/9.8; // integrate for log correction as suggested by PRD, AVK 16 May 2015, and make equivalent gaussian per wire 
  //double logx0CotPLC = log(x0CotPLC); 
  //double drTheta0 = (0.0136/h.getP())*sqrt(x0CotPLC)*(1.0 + 0.038*logx0CotPLC); // expected multiple scattering in one wire
  //double drTheta0 = MCSfudge*(0.0136/h.getP())*sqrt(x0CotPLC)*(1.0 + 0.038*logx0CotPLC); // expected multiple scattering in one wire
  //double drTheta0 = MCSfudge*(0.0136/h.getP())*sqrt(x0CotPLC); // expected multiple scattering in one wire
  double drTheta0 = (0.0136/h.getP())*sqrt(x0CotPLC); // expected multiple scattering in one wire

  if (isJpsi) drTheta0 *= 0.96  + 0.39*(fabs(myCott) - 0.5);

  const float MCStail = 0.048;
  //const float MCStail = 0.035;
  float flat = ran->Uniform();
  //if (flat<0.02) drTheta0*=3.8; // non-gaussian tail in MCS
  if (flat<MCStail) drTheta0*=3.8; // non-gaussian tail in MCS
  
  //  const double cotactvol = 0.29; // total grams/cm^2 in COT active volume
  //  const double dxcot = cotactvol / 96.0; // grams/cm^2 per wire in COT active volume for energy loss 
  double drTheta = 0;

  /*

  const int nscat = 18; // number of scatterers in beampipe, L00, SVXII, ISL, COT inner wall                                                                     spacetube
  //                               beampipe   L00      L0      L1     L2       L3     L4    screen    PC      PC    cable  cable spacetube  ISLIF  ISLC   ISLOF      ISL    COTwall
  const double rscat[nscat] =     {   1.27,    1.9,   2.77,   4.34,   6.77,   8.47,  10.37,  13.07,  14.10,  14.10, 16.10, 16.10,  17.0,    20.0,   22.0,   28.0,    32.0,    40.0}; // radius of scatters in cm
  const double x0scat[nscat] =    {  0.001,   0.01,  0.015,   0.02,  0.016,  0.016,  0.014,  0.014,  0.025,  0.025,  0.02,  0.02, 0.006,    0.02,    0.0,    0.0,     0.0,   0.012}; // x0 of scatterers
  const double layermass[nscat] = { 1400.0,  196.0,  258.0,  343.0,  496.0,  600.0,  706.0,  191.0, 1837.0, 2798.0,  38.0,  82.0, 779.0,  3137.0, 1659.0, 4602.0, 12000.0, 25756.0}; // grams of scatterers 
  const double zlength[nscat] =   {  300.0,   29.0,   29.0,   29.0,   29.0,   29.0,   29.0,   29.0,   29.0,   29.0,  29.0,  29.0,  29.0,    83.0,   41.4,   89.8,   310.0,   310.0}; // length of layers in Z
  const double zloscat[nscat] =   {    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,   15.0,   0.0,  15.0,   0.0,    17.0,    0.0,   44.0,     0.0,     0.0}; // start |Z| of layer
  const double zhiscat[nscat] =   {  300.0,   45.0,   45.0,   45.0,   45.0,   45.0,   45.0,   45.0,   15.0,   45.0,  15.0,  45.0, 399.0,    58.5,   20.7,   88.9,   310.0,   310.0}; // end |Z| of layer

  */

  // COT inner wall is taken to be carbon, 1.2% x0
  // L00 and beampipe mass = 2 kg (William Trischuk)
  // SVXII mass from SVXII spreadsheet, per barrel

  double drThetaSVX=0.;
  double x0, dedxconst, dedxi0;

  //  double initialC = h.getCurv();
  //  double initiald = h.getD();
  //  double initialZatCal = fabs(h.zAtR(184.0));

  double drMcsIn = 0.;
  
  float hitSigScaleFactorSmear = 0.98;
  if (isWZ) hitSigScaleFactorSmear = ran->Gaus(1.0,0.12);
  if (isJpsi) hitSigScaleFactor = 1.07 + 0.0*(fabs(myCott) - 0.5);
  //hitSigScaleFactor = 1. + 0.2*(fabs(myCott) - 0.5);
  hitSigScaleFactor = 1.;
  if(doMcs) {
    double sumMyx0 =0;
    double logFudge = 1.0;
    for (int iscat=0; iscat<NLAYERS; iscat++) {
      double localz = h.zAtR(layerR[iscat]);
      double localzMin = h.zAtR(layerR[iscat]-layerDR[iscat]/2.0);
      double localzMax = h.zAtR(layerR[iscat]+layerDR[iscat]/2.0);
      double localphi = h.phiAtR(layerR[iscat]);
      double localsec = h.SecOmegaAtR(layerR[iscat]);
      //      std::cout << " doing multiple scattering " << std::endl;
      getMaterialMap(iscat, localz, localzMin, localzMax, localphi, x0, dedxconst, dedxi0);
      double myx0 = x0*localsec;
      sumMyx0 += myx0;

      // uncomment for layer-by-layer scattering 
      //logFudge = 1.0;
      //if (myx0>(MCSlogxThreshold+fabs(myCott)*MCSlogxThresholdVsCotT)) 
      //if (myx0 > 0.001)
      //logFudge += 0.038*log(myx0); // dont apply logX correction for very thin layers, AVK 16 May 2015, cut at 0.044 for upsilons

      //drThetaSVX = MCSfudge*(0.0136/h.getP())*sqrt(myx0);
      //drThetaSVX *= logFudge;
      //      std::cout << iscat << " " << logFudge << std::endl;

      //float flat = ran->Uniform();
      //if (flat<0.02) drThetaSVX*=3.8; // non-gaussian tail in MCS
      //double drThetaRan = ran->Gaus(0.0,drThetaSVX);

      // uncomment for Laplacian distribution
      //double expran = - log (1.0 - ran->Uniform());
      //if (ran->Uniform() < 0.5) expran = -expran;
      //drThetaRan = drThetaSVX * expran * 0.7071068; // rms is sqrt(2) times RMS for Laplace distribution, AVK 19 May 2015     
      //std::cout << myx0 << " " << logFudge << " drMCS: " << drMcs << " drTheta: " << drTheta << " drThetaSVX: " << drThetaSVX << std::endl;

      // uncomment for scattering by layer
      //drTheta += drThetaRan;
      //drMcs += layerDR[iscat]*drTheta/2.;
      //drTheta += ran->Gaus(0.0,drThetaSVX)/sqrt(12.);
    }
    //logFudge = 1.0 + 0.038*log(sumMyx0);

    // uncomment to integrate the whole silicon detector
    drThetaSVX = MCSfudge*(0.0136/h.getP())*sqrt(sumMyx0)*(1.+0.038*log(sumMyx0));  // CH 6/26 momentum in transverse direction
    float flat = ran->Uniform();
    if (flat<MCStail) drThetaSVX*=3.8;
    drTheta += ran->Gaus(0.0,drThetaSVX);
    drMcs += (layerR[NLAYERS-1] + layerDR[NLAYERS-1]/2. - layerR[0] - layerDR[0]/2.)*drTheta/2.;
    //std::cout << "x0: " << sumMyx0 << " drTheta: " << drTheta << " drMCS: " << drMcs << std::endl;
    drMcs += (layerR[NLAYERS-1] + layerDR[NLAYERS-1]/2. - layerR[0] - layerDR[0]/2.)*ran->Gaus(0.0,drThetaSVX)/sqrt(12.);
    //std::cout << "total drMcs: " << drMcs << std::endl;
    drMcsIn = drMcs;
  }
  
  /*
  // check material map
  for (int iscat=0; iscat<NLAYERS; iscat++) {
      double localz = h.zAtR(layerR[iscat]);
      double localzMin = h.zAtR(layerR[iscat]-layerDR[iscat]/2.0);
      double localzMax = h.zAtR(layerR[iscat]+layerDR[iscat]/2.0);
      double localphi = h.phiAtR(layerR[iscat]);
      //      if (localphi<1111110) std::cout << localphi << " check "  << iscat << " ";
      getMaterialMap(iscat, localz, localzMin, localzMax, localphi, x0, dedxconst, dedxi0);
      //      std::cout << layerR[iscat] << " " << layerDR[iscat] << " " 
      //           << localz << " " << localphi << " " << 
      //         	x0 << " " << dedxconst << " " << dedxi0 << std::endl;
  }
  */

// add in QED radiation
  if (withExternalPhoton) {
    for (int iGamma=0; iGamma<nExternalPhotons; iGamma++) {
      h.setPhotonFromList(iGamma);
      makeQEDRadiation(h);
      h.setPhotonListCurvPhi0(iGamma, h.getPhotonCurv(), h.getPhotonPhi0());
    }
  }
  else {
    if (QEDgenerator == 3 && doWgradFsr) {
      bool doMuon = (h.getMass()>0.001);
      const int nInternalPhotons = 4;
      double photonFractions[2][2][nInternalPhotons+1];
      for (int iGamma=0; iGamma<nInternalPhotons+1; iGamma++) {
	photonFractions[0][0][iGamma] = 0.0; // initialize
	photonFractions[0][1][iGamma] = 0.0; 
	photonFractions[1][0][iGamma] = 0.0; 
	photonFractions[1][1][iGamma] = 0.0; 
      }

      bool cut400KeV = true;
      bool cut4MeV = !cut400KeV;

      if (cut4MeV) {
      // W electrons
      photonFractions[0][0][1] = 0.2863;
      photonFractions[0][0][2] = 0.0629;
      photonFractions[0][0][3] = 0.0092;
      photonFractions[0][0][4] = 0.0;
      photonFractions[0][0][0] = 1.0 - photonFractions[0][0][1] - photonFractions[0][0][2] - photonFractions[0][0][3] - photonFractions[0][0][4];

      // Z electrons
      photonFractions[1][0][1] = 0.2981;
      photonFractions[1][0][2] = 0.0710;
      photonFractions[1][0][3] = 0.0109;
      photonFractions[1][0][4] = 0.0;
      photonFractions[1][0][0] = 1.0 - photonFractions[1][0][1] - photonFractions[1][0][2] - photonFractions[1][0][3] - photonFractions[1][0][4]; 

      // W muons
      photonFractions[0][1][1] = 0.1819;
      photonFractions[0][1][2] = 0.0204;
      photonFractions[0][1][3] = 0.0010;
      photonFractions[0][1][4] = 0.0;
      photonFractions[0][1][0] = 1.0 - photonFractions[0][1][1] - photonFractions[0][1][2] - photonFractions[0][1][3] - photonFractions[0][1][4];

      // Z muons
      photonFractions[1][1][1] = 0.2003;
      photonFractions[1][1][2] = 0.0254;
      photonFractions[1][1][3] = 0.0020;
      photonFractions[1][1][4] = 0.0;
      photonFractions[1][1][0] = 1.0 - photonFractions[1][1][1] - photonFractions[1][1][2] - photonFractions[1][1][3] - photonFractions[1][1][4];
      }

      if (cut400KeV) {
      // W electrons
      photonFractions[0][0][0] = 0.564988;
      photonFractions[0][0][1] = 0.325011;
      photonFractions[0][0][2] = 0.0907074;
      photonFractions[0][0][3] = 0.0167325;
      photonFractions[0][0][4] = 0.00229208;

      // Z electrons
      photonFractions[1][0][0] = 0.546349;
      photonFractions[1][0][1] = 0.331353;
      photonFractions[1][0][2] = 0.0994685;
      photonFractions[1][0][3] = 0.0195447;
      photonFractions[1][0][4] = 0.00291531;

      // W muons
      photonFractions[0][1][0] = 0.690556;
      photonFractions[0][1][1] = 0.267514;
      photonFractions[0][1][2] = 0.0381077;
      photonFractions[0][1][3] = 0.00356391;
      photonFractions[0][1][4] = 0.000245851;

      // Z muons
      photonFractions[1][1][0] = 0.722071;
      photonFractions[1][1][1] = 0.235799;
      photonFractions[1][1][2] = 0.0378308;
      photonFractions[1][1][3] = 0.00397583;
      photonFractions[1][1][4] = 0.000300433;
      }

      int iBoson = 1;
      if (doW) iBoson = 0;
      int iLepton = 0;
      if (doMuon) iLepton = 1;

      /*
      // fudge Zee rates for testing, AVK 8 November 2010
      photonFractions[1][0][0] = 1.0;
      for (int iGamma=1; iGamma<nInternalPhotons+1; iGamma++) {
	photonFractions[1][0][iGamma] *= 1.0;
	photonFractions[1][0][0] -= photonFractions[1][0][iGamma];
      }
      */

      double flat = ran->Uniform();
      double integratedRate = 0.0;
      for (int iGamma=0; iGamma<nInternalPhotons+1; iGamma++) {
	integratedRate += photonFractions[iBoson][iLepton][iGamma];
	if (flat > integratedRate) makeQEDRadiation(h);
      }
    }
    else {
      makeQEDRadiation(h); // move to CotTest
    }
  }

// add in the energy loss in the SVX
  if(doEloss) {
    double rconv = 0.0;
    for (int iscat=0; iscat<NLAYERS; iscat++) {
      double localdr = layerDR[iscat];
      double localr = layerR[iscat];
      double radiusPrev = 0.0;
      if (iscat>0) radiusPrev = layerR[iscat-1];
      double localz = h.zAtR(localr);
      double localzMin = h.zAtR(layerR[iscat]-layerDR[iscat]/2.0);
      double localzMax = h.zAtR(layerR[iscat]+layerDR[iscat]/2.0);
      double localphi = h.phiAtR(localr);
      //      std::cout << " doing energy loss " << std::endl;
      getMaterialMap(iscat, localz, localzMin, localzMax, localphi, x0, dedxconst, dedxi0);
      /*
	if (layerR[iscat]>40.0 && layerR[iscat]<41.0) { 
	  dedxconst += 0.0003;
	  std::cout << localz << " " << layerR[iscat] << " " << layerDR[iscat] << " " << dedxconst << std::endl; 
	}
      */

	double ygamma = 0.0;
        float flat = ran->Uniform();
	//        std::cout << flat << " " << nBrems*x0 << std::endl;
	static bool firstCall = true;
        if (firstCall) {
	  std::cout << " siliZ = " << siliZ << " bremCor = " << bremCor << std::endl;
	  firstCall = false;
	}
	
	double initialPt = h.getPt();
	double fudgedLocalr = localr + 0.0*(layerR[NLAYERS-1] - localr); // AVK 24 December 2014, push ionizing material towards outermost layer of silicon detector
	if (!doNonuniformBfield) radiusPrev = -999.0;
	h.makeEloss1(x0,fudgedLocalr,radiusPrev,localdr,dedxconst,dedxi0,0.0,-1.0,0.1,1.0,0); //only dedx, no bremsstrahlung yet
	double finalPt = h.getPt();
	if (doPtLossPrintout)
	  std::cout << " dEdx(r,z) = " << iscat << " " << localr << " " << asinh(h.getCott()) << " " << h.getCott() << " " << h.getZ0()
		    << " " << localz << " " << (initialPt - finalPt)*1000000.0 << " phi " << h.getPhi0() << " d " << h.getD() << std::endl;

        if (h.getMass()<0.001) {

	  //find total number of photons radiated
	  float npho = nBremsCor*x0*h.SecOmegaAtR(localr);
	  if (applyEEDLcorrection) npho *= EEDLcorrection;
	  int intNpho = ran->Poisson(npho);

        for (int i = 0; i < intNpho; i++) {
	  //for each radiated photon

	  ygamma = bremsSpectrumCor->GetRandom();   // access bremsstrahlung spectrum

          double energy = 0.0;
          if (ygamma > 0.0) {
	    //	    if (ygamma>0.1) std::cout << float(int(npho*1000.0))/1000.0 << std::endl;
            energy = h.getE();
            if (suppressBrem(ygamma,energy,x0,localr,localdr,dedxconst,dedxi0,localz,iscat)) ygamma = 0.0;
          }

	//find remaining radiation lengths for photon conversion
	  std::vector<double> photonlayerx0;
	  double egamma = 0.0001;
	  double intx0 = 0;
	  double quickEoP = 0.0;
	  if (ygamma > 0.0) {
	    quickEoP = 1.0 / (1.0 - ygamma);
	    egamma = ygamma*energy;
	    double photonx0, photondedxconst, photondedxi0;
	    double ta = h.tanAlphaAtR(localr);
	    double zprime = h.zprimeAtR(localr);
	    for (int jscat=iscat; jscat<NLAYERS; jscat++) {
		double photonz = localz + zprime*(layerR[jscat]-localr);
		double photonzMin = localz + zprime*(layerR[jscat]-layerDR[jscat]/2.0-localr);
		double photonzMax = localz + zprime*(layerR[jscat]+layerDR[jscat]/2.0-localr);
		double photonphi = h.MovePhotonPhi( localr, layerR[jscat], localphi, ta );  
		//		std::cout << " integrating for bremsstrahlung conversion " << std::endl;
		getMaterialMap(jscat, photonz, photonzMin, photonzMax, photonphi, photonx0, photondedxconst, photondedxi0);
                if (jscat==iscat) photonx0 /= 2.0; // take half of the bremsstrahlung layer for conversion, take all of subsequent layer
		intx0 += photonx0;
		photonlayerx0.push_back(photonx0);
	    }
	  }
	  double yconv = -1;
	  double photonCosect = h.SecOmegaAtR(localr);
	  intx0 *= photonCosect;
	  splittingEffectiveRadiator = 0.0;
	  if (egamma>0.0) splittingEffectiveRadiator = alphaOverPi * log(egamma/0.000511);
	  if (splittingEffectiveRadiator<0.0) splittingEffectiveRadiator = 0.0; 
	  intx0 += splittingEffectiveRadiator; // AVK 10 september 2011, fudge by factor to increase same-sign events
	  //	  intx0 += 0.02 * quickEoP;  // AVK 10 September 2011, fudge to increase same-sign events by increasing high egamma conversions
   
	  // conversion cross section suppression at low photon energy from Hubbell tables: Chris
	  double suppression = conversionSuppression(egamma);
	  //	  std::cout << egamma << " " << suppression << std::endl;
	  //          suppression = 1;
	  //	  std::cout << 9.0*x0ForConv << std::endl;

	  flat = ran->Uniform(); 
	  double conversionProb = 1.0 - exp( - suppression * x0ForConv *intx0);
	  if (flat < conversionProb) yconv = h.conversionSpectrum->GetRandom(); // access conversion spectrum 
	  
	  if (yconv > -0.9) { // if conversion happens in silicon or COT inner wall

	    double rnd = ran->Uniform();
	    double fracx0 = 0.0;
	    for (int jscat = 0; jscat<NLAYERS-iscat; jscat++) {
	      fracx0 += photonlayerx0[jscat]*photonCosect/intx0;

	      if (rnd < fracx0) {
		rconv = layerR[jscat+iscat]; // x0-weighted probability to convert at this radius
		break;
	      }
	    }

	  }
	  else { // conversion may happen inside COT active volume
	    flat = ran->Uniform();
	    double conversionProb = 1.0 - exp( -suppression * x0ForConv *x0cot*96*photonCosect);
	    if (flat < conversionProb) yconv = h.conversionSpectrum->GetRandom(); // access conversion spectrum 
	    rconv = 85.0; // convert half way inside COT active volume
	  }

	  // do compton scattering for bremsstrahlung photon
	  double comptonReduction = 1.0;
	  if (yconv < -0.9 && ygamma > 0.0) {
	    // compton is the ratio of compton scattering cross section to the conversion cross section
	    double compton = comptonToConversionXSRatio(egamma);
	    flat = ran->Uniform();
	    if (flat < x0ForConv * (intx0+x0cot*96.0*photonCosect)*compton) {
	      comptonReduction = comptonSpectrum->GetRandom();  // scale down photon momentum according to compton scattering spectrum
	      double eComptonElectron =  h.getE() * ygamma * (1.0 - comptonReduction); // define compton scattered electron energy
	      h.AddRadiationtoClus(eComptonElectron, 0.0, h.getPhi0(), 0.0, h.getZ0(), h.getCott(), 0.99999, 20.25, -1.0, 0.0);   // add compton electron energy to cluster or  recoil
	    }
	  }

	  //          if (yconv>0 && yconv<0.1) std::cout << "how" << std::endl;
 
	  /*
          if (ygamma>0 && ygamma<0.5) {
		  //std::cout << ygamma << " " << yconv << std::endl;
	    if (ygamma<0.1) {
	      if (yconv>0) std::cout << "lowYconversion" << std::endl;
              else std::cout << "lowYnoConversion" << std::endl;
	    }
            else {
	      if (yconv>0) std::cout << "highYconversion" << std::endl;
              else std::cout << "highYnoConversion" << std::endl;
	    }
	  }
	  */
	  
          double initialE = h.getEClus();
          double itrk = h.getE() * (1-ygamma);
          double e1 = h.getE() * ygamma * yconv;
          double e2 = h.getE() * ygamma * (1-yconv);
	  double cesx = h.CesX(h.phiAtR(184.0));
	  if (debugPrint) std::cout << " iscat = " << iscat << " h.getE() = " << h.getE() << " ygamma = " << ygamma << " yconv = " << yconv << std::endl;
	  double gausparm = ran->Gaus(0.0,1.0);
	  if (!doNonuniformBfield) radiusPrev = -999.0;
	  double fudgedLocalrX0 = localr + 0.0*(layerR[NLAYERS-1] - localr); // AVK 20 February 2015, push radiative material towards outermost layer of silicon detector     
	  h.makeEloss1(x0,fudgedLocalrX0,radiusPrev,localdr,0.0,dedxi0,ygamma,yconv,rconv,comptonReduction,gausparm); //no dedx, only bremsstrahlung
          double finalE = h.getEClus();
          double deltaE = finalE - initialE;
          double ftrk =  h.getE();
          if (debugPrint && yconv>0 && deltaE>0) std::cout << " iscat = " << iscat << " itrk = " << itrk << " e1 = " << e1 << " e2 = " << e2 << " dE = " << deltaE << " ftrk = " << ftrk << " initialE = " << initialE << " finalE " << finalE << " cesx = " << cesx << std::endl;
	} // end loop over number of photons radiated
	} // endif electron
    }
  }

  //  double finalPt = h.getPt();
  //  if (doNonuniformBfield) std::cout << " pT ratio = " << initialPt << " " << finalPt << " " << finalPt/initialPt << std::endl;

  h.addConversionElectronToRecoilPhoton();

// simulate wire efficiencies
  double hitEff = hitEff1;
  if (h.getMass()<0.001) hitEff -= 0.002; // for electron
  if( ran->Uniform()<hitEffFraction2 ) { 
    hitEff = hitEff2; 
    if (h.getMass()<0.001) hitEff -= 0.005; // for electron
  }
  hitEff += ran->Gaus(0.0,0.03);

  //  double hitSig = hitSig1;
  //  if( ran->Uniform()<hitSigFraction2 ) { hitSig = hitSig2; }
  //above model was for 200/pb, see below for 2/fb model of SL-dependent hit resolution, Oliver, Ashutosh May 2008
  //  const double hitSigPerSL[8] = {0.0181,0.0158,0.0163,0.0148,0.0150,0.0144,0.0144,0.0142};
  // AVK 25 November 2014, for 9/fb analysis, we upgrade the hit resolution model to sigma1, sigma2 and fraction2 for each SL
  //const double hitSigma1PerSL[8] = {0.0137, 0.0128, 0.0126, 0.0121, 0.0121, 0.0119, 0.012, 0.012};
  //const double hitSigma2PerSL[8] = {0.0295, 0.0317, 0.0307, 0.03, 0.0286, 0.0282, 0.0261, 0.0274};
  //const double hitSigmaFraction2PerSL[8] = {0.287, 0.204, 0.174, 0.154, 0.135, 0.137, 0.117, 0.112};
    const double hitSigmaFraction2PerSL[8] = {0.131, // * 0.4, // 0.35 or 0.4 or 0.45
					    0.081, //* 0.3, // 0.27 or 0.3 or 0.33
					    0.074, //* 0.3, // 2. 
					    0.063, //* 0.3, // 2., 
					    0.057, //* 2., 
					    0.061, //* 2., 
					    0.056,// * 2., 
					    0.051};// * 2.}; // p1 600 micron res
  double hitSig = 0.0150; // default initialization, but overwritten per SL below

  const double hitSigma1PerSL[8] = {0.0134*hitSigScaleFactor,
                                    0.0125*hitSigScaleFactor,
                                    0.0125*hitSigScaleFactor,
                                    0.0120*hitSigScaleFactor,
                                    0.0120*hitSigScaleFactor,
                                    0.0119*hitSigScaleFactor,
                                    0.0119*hitSigScaleFactor,
                                    0.0119*hitSigScaleFactor};
  const double hitSigma2PerSL[8] = {0.0296*hitSigScaleFactor,
                                    0.0311*hitSigScaleFactor,
                                    0.0303*hitSigScaleFactor,
                                    0.0297*hitSigScaleFactor,
                                    0.0283*hitSigScaleFactor,
                                    0.0276*hitSigScaleFactor,
                                    0.0256*hitSigScaleFactor,
                                    0.0271*hitSigScaleFactor};
  /*
  const double hitSigma1PerSL[8] = {0.0134*0.99,
                                    0.0125*0.99,
                                    0.0125*0.99,
                                    0.0120*0.99,
                                    0.0120*0.99,
                                    0.0119*0.99,
                                    0.0119*0.99,
                                    0.0119*0.99};
  const double hitSigma2PerSL[8] = {0.0296*1.1,
                                    0.0311*1.1,
                                    0.0303*1.1,
                                    0.0297*1.1,
                                    0.0283*1.1,
                                    0.0276*1.1,
                                    0.0256*1.1,
                                    0.0271*1.1};
    */
  sl1Eff = 1. - 0.01*(sumET-40.)*(sumET-40.)/(100.*100.);
  bool sl1Off = (ran->Uniform()>sl1Eff);

  sl2Eff = 1. - 0.008*(sumET-40.)*(sumET-40.)/(100.*100.) - 0.003;
  if (period != 1) sl2Eff = 1. - 0.009*(sumET-25.)*(sumET-25.)/(100.*100.) - 0.003;
  bool sl2Off = (ran->Uniform()>sl2Eff);

  float sl4Eff = 1. - 0.006*(sumET-40.)*(sumET-40.)/(200.*200.);
  if (period==3) sl4Eff = 1. - 0.012*sumET/100. - 0.005;
  bool sl4Off = (ran->Uniform()>sl4Eff);

  double kaonDecayRadius = det->getRadius(0);
  if (makeKaonDecay) {
    // decay the Kaon with flat probability between the inner and outer COT layers, AVK 21 January 2014
    double tmp = ran->Uniform() * (det->getRadius(95) - kaonDecayRadius) ;
    kaonDecayRadius += tmp;
  }

  double rrPrev = 9999.0;
  double sl0Bias = 0;
  double sl1Bias = 0.0;
  double sl2Bias = 0.0;
  double sl3Bias = 0.0;
  double sl4Bias = 0.0;
  double sl5Bias = 0.0;
  double sl6Bias = 0.0;
  double sl7Bias = 0.0;
  float prevDelta =0.0;
  
 // AVK 10-December-2014, add correlated shift to all sl0 hits due to overlapping track
  // use hyperbolic secant distribution for longer tails, AVK 
  //  sl0Bias = 0.005*2.0*asinh(tan((ran->Uniform()-0.5)*M_PI))/M_PI;
  // use Laplace distribution for longer tails, more kurtosis
  //double expran = - log (1.0 - ran->Uniform());
  //if (ran->Uniform() < 0.5) expran = -expran;
  //sl0Bias = hitSL0smear * expran;

  float ranSigFraction2 = ran->Uniform();
  float ranSigFraction2Correlated = ranSigFraction2;
  float correlatedHitFraction = 1.0; // assume wide residuals are 100% correlated by default
  if (isWZ) correlatedHitFraction= 0.37;

  //float correlatedDeltaFraction = 1.81*tanh(0.01*sumET)-1.05;
  float correlatedDeltaFraction = tanh(0.006*sumET);
  correlatedDeltaFraction = 0.;

  float ranflat2sl0 = ran->Uniform();
  float ranflat2sl1 = ran->Uniform();
  float ranflat2sl2 = ran->Uniform();
  float ranflat2sl3 = ran->Uniform();
  float ranflat2sl4 = ran->Uniform();
  float ranflat2sl5 = ran->Uniform();
  float ranflat2sl6 = ran->Uniform();
  float ranflat2sl7 = ran->Uniform();

  bool haveHit = true;
  bool havePreHit = true;
  bool havePrePreHit = true;
  bool havePrePrePreHit = true;
  bool preHit[12] = {false, false, false, false, false, false, false, false, false, false, false, false};

  int nhitssl[8] = {0,0,0,0,0,0,0,0};

  // fraction of time to use wider gaussian resolution
  float prefactor[8] = {0.58, 0.22, 0.55, 0.34, 0.22, 0.22, 0.22, 0.12};
  float linfactor[8] = {0.0045, 0.0024, 0.0017, 0.0035, 0.0035, 0.005, 0.0024, 0.0033};
  float intercept[8] = {0.04, 0.19, 0.06, 0.07, 0.06, 0.07, 0.06, 0.07};

  if (period == 1) {
    prefactor[0] = 0.58;
    linfactor[0] = 0.0045;
    intercept[0] = 0.07;
    prefactor[1] = 0.32;
    linfactor[1] = 0.0025;
    intercept[1] = 0.11;
    prefactor[2] = 0.4;
    linfactor[2] = 0.0023;
    intercept[2] = 0.08;
    prefactor[3] = 0.25;
    linfactor[3] = 0.0044;
    intercept[3] = 0.07;
    prefactor[5] = 0.24;
    linfactor[5] = 0.004;
    intercept[5] = 0.07;
    prefactor[6] = 0.17;
    linfactor[6] = 0.0035;
    intercept[6] = 0.12;
    prefactor[7] = 0.12;
    linfactor[7] = 0.0044;
    intercept[7] = 0.08;
  }
  if (period == 3) {
    prefactor[0] = 0.6;
    linfactor[0] = 0.0045;
    intercept[0] = 0.1;
    prefactor[1] = 0.26;
    linfactor[1] = 0.0026;
    intercept[1] = 0.18;
    prefactor[2] = 0.47;
    linfactor[2] = 0.0018;
    intercept[2] = 0.06;
    prefactor[3] = 0.3;
    linfactor[3] = 0.004;
    intercept[3] = 0.06;
    prefactor[5] = 0.2;
    linfactor[5] = 0.005;
    intercept[5] = 0.06;
    prefactor[6] = 0.16;
    linfactor[6] = 0.0025;
    intercept[6] = 0.07;
    prefactor[7] = 0.14;
    linfactor[7] = 0.0035;
    intercept[7] = 0.07;
  }

  /*
    // fraction of time to use wider gaussian resolution
  float prefactor[8] = {0.53, 0.5, 0.55, 0.35, 0.22, 0.22, 0.22, 0.12};
  float linfactor[8] = {0.003, 0.0026, 0.0016, 0.003, 0.003, 0.0045, 0.0022, 0.003};
  float intercept[8] = {0.1, 0.08, 0.07, 0.07, 0.07, 0.07, 0.07, 0.07};

  if (period == 1) {
    prefactor[0] = 0.54;
    linfactor[0] = 0.0033;
    intercept[0] = 0.1;
    prefactor[1] = 0.46;
    linfactor[1] = 0.0025;
    intercept[1] = 0.05;
    prefactor[2] = 0.38;
    linfactor[2] = 0.0022;
    intercept[2] = 0.1;
    prefactor[3] = 0.24;
    linfactor[3] = 0.0042;
    intercept[3] = 0.08;
    prefactor[5] = 0.22;
    linfactor[5] = 0.0042;
    intercept[5] = 0.08;
    prefactor[6] = 0.16;
    linfactor[6] = 0.0033;
    intercept[6] = 0.1;
    prefactor[7] = 0.12;
    linfactor[7] = 0.0042;
    intercept[7] = 0.08;
  }
  if (period == 3) {
    prefactor[0] = 0.56;
    linfactor[0] = 0.0033;
    intercept[0] = 0.12;
    prefactor[1] = 0.4;
    linfactor[1] = 0.003;
    intercept[1] = 0.1;
    prefactor[2] = 0.4;
    linfactor[2] = 0.0017;
    intercept[2] = 0.1;
    prefactor[3] = 0.27;
    linfactor[3] = 0.004;
    intercept[3] = 0.07;
    prefactor[5] = 0.17;
    linfactor[5] = 0.0046;
    intercept[5] = 0.08;
    prefactor[6] = 0.14;
    linfactor[6] = 0.0022;
    intercept[6] = 0.1;
    prefactor[7] = 0.1;
    linfactor[7] = 0.0033;
    intercept[7] = 0.08;
  }
*/
  float ransl0bias = ran->Uniform();
  //float fraction0 = 0.;
  //float fraction0 = 0.45*tanh(0.004*sumET) - 0.1; // for MCS tail of 0.03
  //float fraction0 = 0.28*tanh(0.0055*sumET)-0.11;
  float fraction0 = 0.4*tanh(0.006*sumET)-0.14;
  //float fraction0 = 0.15*tanh(0.005*sumET)-0.05;
  //float fraction0 = 0.25*tanh(0.0035*sumET);
  //float fraction0 = 0.18*tanh(0.0055*sumET);
  //float fraction0 = 0.15*tanh(0.0045*sumET); 
  //float fraction0 = 0.8*tanh(0.003*sumET)-0.05;
  //fraction0 /= 2.;
  if (ransl0bias<fraction0)
    sl0Bias = 0.085*2.0*asinh(tan((ran->Uniform()-0.5)*M_PI))/M_PI;
    //sl0Bias = 0.1*(ran->Uniform()-0.5);

  float ransl1bias = ran->Uniform();
  //float fraction1 = 0.2*tanh(0.025*sumET);
  //float fraction1 = 0.8*tanh(0.003*sumET)-0.05;
  //float fraction1 = 0.12;  // for MCS tail of 0.03
  //float fraction1 = 0.6*tanh(0.0025*sumET)-0.15;
  float fraction1 = 0.04*tanh(0.008*sumET);
  //float fraction1 = 0.15*tanh(0.01*sumET);
  //float fraction1 = 0.;
  if (ransl1bias < fraction1) 
    sl1Bias = 0.085*2.0*asinh(tan((ran->Uniform()-0.5)*M_PI))/M_PI;

  //float fraction2 = tanh(0.0065*sumET);
  //float fraction2 = 0.35*tanh(0.0035*sumET);
  //float fraction2 = 2.*tanh(0.011*sumET)-1.3; // for MCS tail of 0.03
  float fraction2 = 2.*tanh(0.012*sumET)-1.4; // for MCS tail of 0.035
  float ransl2bias = ran->Uniform();
  if (ransl2bias < fraction2)
    sl2Bias = 0.085*2.0*asinh(tan((ran->Uniform()-0.5)*M_PI))/M_PI;

  float ransl3bias = ran->Uniform();
  if (ransl3bias < fraction2)
    sl3Bias = 0.085*2.0*asinh(tan((ran->Uniform()-0.5)*M_PI))/M_PI;
  
  float ransl4bias = ran->Uniform();
  if (ransl4bias < fraction2)
    sl4Bias = 0.085*2.0*asinh(tan((ran->Uniform()-0.5)*M_PI))/M_PI;

  float ransl5bias = ran->Uniform();
  if (ransl5bias < fraction2)
    sl5Bias = 0.085*2.0*asinh(tan((ran->Uniform()-0.5)*M_PI))/M_PI;
 
  float ransl6bias = ran->Uniform();
  if (ransl6bias < fraction2)
    sl6Bias = 0.085*2.0*asinh(tan((ran->Uniform()-0.5)*M_PI))/M_PI;
  
  float ransl7bias = ran->Uniform();
  if (ransl7bias < fraction2)
    sl7Bias = 0.085*2.0*asinh(tan((ran->Uniform()-0.5)*M_PI))/M_PI;

  float randcorrSL0[12], randcorrSL1[12], randcorrSL2[12];
  float randcorr = 0.;

// now loop over wires
  double rrPrevWire = 40.0;
  for(int l=0; l<96; l++) {

    // get detector info
    double rr = det->getRadius(l);
    double dp = det->getDPhiL(l);
    double alp = det->getStereo(l);
    double dr = l>0 ? (rr-det->getRadius(l-1)) : (rr-40.58);

    if (makeKaonDecay && rr>kaonDecayRadius && rrPrev<kaonDecayRadius) {
      // AVK 21 January 2014
      double hadronMass = 0.5; // its a kaon
      if (ran->Uniform() < 0.75) hadronMass = 0.135; // its a pion
      // decay the Kaon here
      TLorentzVector hadron(0.0, 0.0, 0.0, 0.0);
      double hadronPt = h.getPt();
      double hadronEta = asinh(h.getCott());
      double hadronPhi = h.getPhi0();
      hadron.SetPtEtaPhiM(hadronPt, hadronEta, hadronPhi, hadronMass);
      TVector3 hadronBoost = hadron.BoostVector();

      double tanalpha = h.tanAlphaAtR(rr);
      double phiatr = h.phiAtR(rr);
      double localphi0 = phiatr + atan(tanalpha);

      // create momentum vector for daughter muon in hadron rest frame, assuming hadron is along polar coordinate (also CDF) z axis
      TVector3 muonVector(1,0,0);
      double muonMass = 0.105;
      muonVector.SetMag(0.2);
      double ThetaStar = 2.0*(ran->Uniform() - 0.5);
      ThetaStar = acos(ThetaStar); 
      double phiStar = 2.0 * M_PI * ran->Uniform();
      muonVector.SetTheta(ThetaStar); 
      muonVector.SetPhi(phiStar); 

      // now rotate muon unit vector to hadron direction
      muonVector.RotateY(h.getTheta()); // rotate about CDF y axis by hadron theta
      muonVector.RotateZ(localphi0); // rotate about CDF z axis by hadron phi

      // create muon 4-vector in kaon rest frame
      TLorentzVector muonDaughter(0.0, 0.0, 0.0, 0.0);
      Double_t muonP  = muonVector.Mag();    
      Double_t muonPhi = muonVector.Phi();
      Double_t muonEta = muonVector.PseudoRapidity();
      Double_t muonCosTheta = muonVector.CosTheta();
      Double_t muonSinTheta = sqrt(1.0 - muonCosTheta*muonCosTheta);
      Double_t muonPt = muonP * muonSinTheta;
      muonDaughter.SetPtEtaPhiM(muonPt, muonEta, muonPhi, muonMass);
      muonDaughter.Boost(hadronBoost);

      Double_t muonDaughterPhi = muonDaughter.Phi();
      Double_t muonDaughterPt = muonDaughter.Pt();
      double q = h.getCurv() > 0.0 ? 1.0 : -1.0 ;
      Double_t muonDaughterCurv = 0.00211593 * q / muonDaughterPt;

      double localPhi = localphi0; // dont put in kink 
      localPhi = muonDaughterPhi; // put in phi kink

      // update phi0 and impact parameter at origin
      double radiusCurvature = 0.5/fabs(muonDaughterCurv);
      double pointConvX = rr * cos ( phiatr ) ;
      double pointConvY = rr * sin ( phiatr ) ;
      double phiToCenter = localPhi + q * M_PI/2.0;
      double pointCenterX = pointConvX + radiusCurvature * cos ( phiToCenter );
      double pointCenterY = pointConvY + radiusCurvature * sin ( phiToCenter );
      double impactParameter = q * ( sqrt(pointCenterX*pointCenterX + pointCenterY*pointCenterY) - radiusCurvature );
      double phi0AtOrigin = atan2(pointCenterY,pointCenterX);

      if (phi0AtOrigin<0.0) {phi0AtOrigin += 2*M_PI;}
      phi0AtOrigin -= q * M_PI/2.0;
      if (phi0AtOrigin<0.0) {phi0AtOrigin += 2*M_PI;}
      if (phi0AtOrigin>2*M_PI) {phi0AtOrigin -= 2*M_PI;}

      //      std::cout << " updating " << h.getD() << " " << impactParameter << " " << h.getPhi0() << " " << phi0AtOrigin << " " << ThetaStar << std::endl;

      h.setCurv(muonDaughterCurv);
      h.setD(impactParameter);
      h.setPhi0(phi0AtOrigin);

    }
    rrPrev = rr;

    // add in the energy loss in the COT active volume
    if(doEloss) {

      dedxconst = 4.67e-07; // argon/ethane is 1/2 of this, wire+mylar is probably the rest, OSC/AVK 29 August 2009
      dedxconst *= 1.15;  // increase by 15% from 500 KeV to 580 KeV CH/AVK 3 April 2015
      dedxi0 = 235.1;
      //      std::cout << dedxconst << " " << dedxi0 << std::endl;

      double ygamma = 0;
      if (h.getMass()<0.001) {

	//find total number of photons radiated
	float npho = nBremsCor*x0cot*h.SecOmegaAtR(rr);
	double flat = ran->Uniform();
	const double wireFraction = 0.01; // AVK 7 March 2016, make spatial distribution of radiative material in COT very clumpy due to dense wires and gas
	if (flat<wireFraction) {npho /= wireFraction;}
	else { npho = 0.0; }
	if (applyEEDLcorrection) npho *= EEDLcorrection;
	int intNpho = ran->Poisson(npho);

        for (int i = 0; i < intNpho; i++) {
          //for each radiated photon

          ygamma = bremsSpectrumCor->GetRandom();   // access bremsstrahlung spectrum

          double energy = 0.0;
          if (ygamma > 0.0) {
            energy = h.getE();
	    if (suppressBrem(ygamma,energy,x0cot,rr,dr,dedxconst,dedxi0,0,-1)) ygamma = 0.0;
          }
	}
      }

      double gausparm2 = ran->Gaus(0.0,1.0);
      double initialPt = h.getPt();
      if (rr > 46.0) rrPrevWire = -999.0; // AVK CH dont do Bfield non-uniformity for COT active volume, data COT tracking already corrects for it, we just simulate in SVX volume for extrapolation 
      if (!doNonuniformBfield) rrPrevWire = -999.0;
      h.makeEloss1(x0cot*cotfudge,rr-dr/2.0,rrPrevWire,dr,dedxconst,dedxi0,ygamma,-1.0,0.1,1.0,gausparm2); // for  dE/dx use argon/ethane + wire + mylar average 
      //h.makeEloss1(x0cot,rr-dr/2.0,rrPrevWire,dr,dedxconst,dedxi0,ygamma,-1.0,0.1,1.0,gausparm2); // for  dE/dx use argon/ethane + wire + mylar average 
      rrPrevWire = rr-dr/2.0;
      double finalPt = h.getPt();
      if (doPtLossPrintout) std::cout << " dEdx(r,z) = " << l << " " << rr-dr/2.0 << " " << asinh(h.getCott()) << " " << h.zAtR(rr-dr/2.0) << " " << (initialPt - finalPt)*1000000.0 << " " << std::endl;
    }

    int currentSL = int(l/12);

    // compute the summed MCS due to wire
    if(doMcs) {
      //std:: cout << "l " << l << " mcs " << drMcs << " mcsin " << drMcsIn <<std::endl;
      //float const cotfudge = 1.;
      //float const cotfudge = 0.98;
      //drMcs += cotfudge * dr * (drTheta /2. + ran->Gaus(0.0,drTheta0)/sqrt(12)); // rigorous
 
      drMcs += dr * drTheta; // propagation
      //float drThetaLayer =  ran->Gaus(0.0,drTheta0); // scatter
      float drThetaLayer = ran->Gaus(0.0,drTheta0*(1. + 0.038 * log(2.*(l+1)*x0CotPLC))); // good for high momentum tracks
      drMcs += dr * drThetaLayer / 2.;
      //drMcs += dr * ran->Gaus(0.0,drTheta0)/sqrt(12);
      drMcs += dr * ran->Gaus(0.0,drTheta0*(1. + 0.038 * log(2.*(l+1)*x0CotPLC)))/sqrt(12);
      drTheta += drThetaLayer;
      //drTheta += ran->Gaus(0.0,sqrt(2.*(l+1))*drTheta0); // otherwise underestimate scattering in next layer
      /*
      drTheta += ran->Gaus(0.0,drTheta0*(1. + 0.038 * log(2.*(l+1)*x0CotPLC))); // good for high momentum tracks
      drMcs += dr * drTheta / 2.;
      drMcs += dr * ran->Gaus(0.0,drTheta0*(1. + 0.038 * log(2.*(l+1)*x0CotPLC)))/sqrt(12);
     */
      /*
      // validate the multiple scattering
      if (l == 5) {
	std:: cout << "mcs " << drMcs - drMcsIn <<std::endl;
	double drThetaInt = 0.0136/h.getP()*sqrt(x0CotPLC*float(l)/95.)*(1.+0.038*log(x0CotPLC*float(l)/95.));
	float flat = ran->Uniform();
	if (flat<0.02) drThetaInt*=3.8;
	double drThetaTot = ran->Gaus(0.0,drThetaInt);
	double drMcsInt = (rr - 40.58) * (drThetaTot /2. + ran->Gaus(0.0,drThetaInt)/sqrt(12));
	std::cout << "mcs " << drMcsInt << std::endl;
      }
      */
      //drMcs += dr * (drTheta/2. + ran->Gaus(0.0,drTheta0*(1. + 0.038 * log(2.*(l+1)*x0CotPLC)))/sqrt(12.));
    }

    double wireHitEff = hitEff;
    wireHitEff = interceptsl[currentSL] + slopesl[currentSL]*sumET;

    if (l%12==0) {
    } else if (preHit[l%12-1]) {
      if (l%12 == 1 || !preHit[l%12-2])
        wireHitEff += correlationint[currentSL] + correlationslope[currentSL]*sumET;
      else {
        if (l%12 == 2 || !preHit[l%12-3])
          wireHitEff += 2.*(correlationint[currentSL] + correlationslope[currentSL]*sumET);
        else {
          if (l%12==3 || !preHit[l%12-4])
            wireHitEff += 3.*(correlationint[currentSL] + correlationslope[currentSL]*sumET);
          else {
            if (l%12==4 || !preHit[l%12-5])
              wireHitEff += 4.*(correlationint[currentSL] + correlationslope[currentSL]*sumET);
            else { 
	      wireHitEff += 5.*(correlationint[currentSL] + correlationslope[currentSL]*sumET);
	    }
          }
        }
      }
    }

    randcorr = ran->Uniform();

    if (currentSL == 0) randcorrSL0[l%12] = randcorr;
    if (currentSL == 1 && ran->Uniform() < 0.85) randcorr = randcorrSL0[l%12];

    if (currentSL == 1) randcorrSL1[l%12] = randcorr;
    if (currentSL == 2 && ran->Uniform() < 0.8) randcorr = randcorrSL1[l%12];

    if (currentSL == 2) randcorrSL2[l%12] = randcorr;
    if (currentSL == 3 && ran->Uniform() < 0.65) randcorr = randcorrSL2[l%12];

    if (randcorr<wireHitEff)
      haveHit = true;
    else
      haveHit = false;

    preHit[l%12] = haveHit;

    if (l>-1 && l<12 && sl1Off) haveHit = false;
    if (l>11 && l<24 && sl2Off) haveHit = false;
    if (l>35 && l<48 && sl4Off) haveHit = false;

    if( haveHit && fabs(h.helixzAtR(rr))<200.0) {

      // project track, true phi at true r
      hit[l].trkPos = h.pointAtR(rr);
      double phiTrk = hit[l].trkPos.phi;
      double zTrk = hit[l].trkPos.z;
      // assume stereo wires are at fixed r
      // for stereo, compute the phi at z=0 to find the hit wire
      double phiTrkZ0 = phiTrk - alp*zTrk/rr;
      if(phiTrkZ0<0.0) phiTrkZ0 += 2*M_PI;
      if(phiTrkZ0>2*M_PI) phiTrkZ0 -= 2*M_PI;

      // first wire is 1/2 wire spacing from phi=0
     int w = int(phiTrkZ0/dp);

      // store the position of wire at at z=0
      hit[l].wirePos = det->getWire(l,w);

      // difference between true track position and wire, the true hit
      hit[l].hitTrue = rr*(phiTrkZ0 - (w+0.5)*dp);

      // now add effect of the field off axis
      float dz = zTrk - h.getZ0();
      hit[l].hitTrue += - ax*dz*sin(phiTrk) + ay*dz*cos(phiTrk);

      // smear according to resolution
      //      hitSig = hitSigScaleFactor * hitSigPerSL[currentSL]; // this was the 2.2/fb model AVK, 25 November 2014
      hitSig1 = hitSigma1PerSL[currentSL];
      hitSig2 = hitSigma2PerSL[currentSL];
      hitSigFraction2 = hitSigmaFraction2PerSL[currentSL];

      //      hitSigFraction2 *= hitSigScaleFactor;
      double hitSig = hitSig1;

      //if (currentSL==0 || currentSL == 1) {
      //if (period == 2) hitSig += 0.0005;
      //if (period == 3) hitSig += 0.0004;
      //}
      //if (currentSL == 3) {
      //if (period == 3) hitSig += 0.0001;
      //}
      //if (currentSL == 7) {
      //if (period == 3) hitSig += 0.0001;
      //}

      //      if (isWZ) ranSigFraction2 = ran->Uniform();
      /*
      float flat = ran->Uniform();
      if (flat > correlatedHitFraction) ranSigFraction2 =  ran->Uniform();
      else ranSigFraction2 = ranSigFraction2Correlated;
      if (ranSigFraction2 < hitSigFraction2) { hitSig = hitSig2; } // this is the 9/fb model AVK 25 November 2014
      */
      ranSigFraction2 =  ran->Uniform();

      double f = prefactor[currentSL]*tanh(linfactor[currentSL]*sumET) + intercept[currentSL];
      if (ranSigFraction2 < f) {
	hitSig = hitSig2;
      }
      /*
      hitSig *= hitSigScaleFactor;
      hitSig *= hitSigScaleFactorSmear;
      double overlapTrackBias = 0;
      if (currentSL ==0) overlapTrackBias = sl0Bias;
      if (currentSL ==1) overlapTrackBias = sl1Bias;
      double delta = ran->Gaus(overlapTrackBias,hitSig);
      if (currentSL ==0 && fabs(sl0Bias)<0.0001) {delta /= 1.3;}
      */

      double overlapTrackBias = 0;

      float flat2 = ran->Uniform();
      bool useflat = false;
      if (currentSL == 0 && hitSig == hitSig2) {
	overlapTrackBias = sl0Bias;
	//if (ranflat2sl0 < 0.33*tanh(0.0035*sumET)) useflat = true;
	//if (ranflat2sl0 < 0.01*tanh(0.008*sumET)) useflat = true;
	//if (ranflat2sl0 < 0.3*tanh(0.009*sumET)) useflat = true;
        //if (flat2 < (0.75*tanh(0.005*sumET)-0.16)) useflat = true;
      }
      if (currentSL == 1 && hitSig == hitSig2) {
        overlapTrackBias = sl1Bias;
        //if (ranflat2sl1 < 0.01*tanh(0.008*sumET)) useflat = true;
        //if (flat2 < 0.02*tanh(0.005*sumET)) useflat = true;
      }
      if (currentSL == 2 && hitSig == hitSig2) {
        overlapTrackBias = sl2Bias;
        //if (ranflat2sl2 < 0.02*tanh(0.008*sumET)) useflat = true;
      }
      if (currentSL == 3 && hitSig == hitSig2) {
	overlapTrackBias = sl3Bias;
        //if (ranflat2sl3 < 0.01*tanh(0.008*sumET)) useflat = true;
        //if (ranflat2sl3 < 0.01 && sl2Bias != 0.) overlapTrackBias = sl2Bias;
      }
      if (currentSL == 4 && hitSig == hitSig2) {
	overlapTrackBias = sl4Bias;
        //if (ranflat2sl4 < 0.01*tanh(0.008*sumET)) useflat = true;
        //if (ranflat2sl4 < 0.03) useflat = true;
        //if (ranflat2sl4 < 0.01 && sl3Bias != 0.) overlapTrackBias = sl3Bias;
      }
      if (currentSL == 5 && hitSig == hitSig2) {
	overlapTrackBias = sl5Bias;
        //if (ranflat2sl5 < 0.01*tanh(0.007*sumET)) useflat = true;
        //if (ranflat2sl5 < 0.03) useflat = true;
        //if (ranflat2sl5 < 0.01 && sl4Bias != 0.) overlapTrackBias = sl4Bias;
      }
      if (currentSL == 6 && hitSig == hitSig2) {
	overlapTrackBias = sl6Bias;
        //if (ranflat2sl6 < 0.02*tanh(0.007*sumET)) useflat = true;
        //if (ranflat2sl6 < 0.03) useflat = true;
        //if (ranflat2sl6 < 0.01 && sl5Bias != 0.) overlapTrackBias = sl5Bias;
      }
      if (currentSL == 7 && hitSig == hitSig2) {
	overlapTrackBias = sl7Bias;
        //if (ranflat2sl7 < 0.01*tanh(0.007*sumET)) useflat = true;
        //if (flat2 < 0.03) useflat = true;
        //if (flat2 < 0.01 && sl6Bias != 0.) overlapTrackBias = sl6Bias;
      }
      bool flipDelta = false;

      if (overlapTrackBias != 0) hitSig = hitSig1;
      double delta = ran->Gaus(overlapTrackBias,hitSig);

      if (useflat) {
        flat2 = ran->Uniform();
	delta = 0.06*tanh(4.*(ran->Uniform()-0.5));
        float flat = ran->Uniform();
        if (flat < correlatedDeltaFraction)  // correlated hits on the same side of the track
	  if (prevDelta*delta < 0. && l < 96 && l%12 != 0) delta = -delta;
      }
      /*      */
      prevDelta = delta;

      // store the measured hit for the case of no misalignments
      hit[l].hitNoMissAl = hit[l].hitTrue + delta;

      double zs = zTrk/150.0;
      double dipFact = 0.75*(1.0-zs*zs) + 0.25*(1.0-fabs(zs));
      //double dipFact = 0.*(1.0-zs*zs) + 1.*(1.0-fabs(zs));

      // add in a SL twist
      //int slNo = l/12;
      //int wireNo = l - 12*slNo;
      //delta += (0.01*(7.0-slNo)/7.0)*(11.0-wireNo)/11.0;

      // now store the hit with misalignments
      // this is what is used in the fit
      hit[l].hit = hit[l].hitTrue
	- ( det->getDp(l,w) + det->getSp(l,w)*zTrk )
	+ ( det->getDr(l,w) + det->getSp(l,w)*zTrk )*h.tanAlphaAtR(rr) 
        - ( det->getSg(l,w)*dipFact )*cos(phiTrk)
        + delta;
      //std::cout << "ht: " << hit[l].hitTrue << std::endl;
      // add in the delta from the summed MCS
      if(doMcs) {
	hit[l].hit += drMcs;
      }

      hit[l].wire = w;
      hit[l].layer = l;
    } else {                      // hit lost due to inefficiency
      hit[l].wirePos.r = -1.0;
    }
      hit[l].sigma = hitSig;
  } // end layer loop

  //  double finalC = h.getCurv();
  //  double finald = h.getD();

  /*
  std::cout << initialC << " " << finalC << " " << initialC - finalC << " " << initialPt << " " <<
    finalPt << " " << initialPt - finalPt << " " << initiald << " " << finald << " " << initiald - finald << 
    std::endl;
  */

  //  std::cout << " makeEloss1 " << tmp << std::endl;

  //  std::cout << " in genhit " << h.getEClus() << " " << h.getZClus() << " " << h.getPhiClus() << " " << h.getPhi0() << std::endl;

  if (h.getMass()<0.001) {
    h.AddRadiationtoClus(h.getE(), 184.0, h.phiAtR(184.0), h.tanAlphaAtR(184.0), h.zAtR(184.0), h.zprimeAtR(184.0), -1,0.1,-1,0.0);   // add track energy to cluster if electron
  }
  else {
  // hook to add minI energy to cluster if muon, disabled due to adding ccosmic ray Eloss elsewhere
  }

  //  double finalEt = h.getEClus()/h.getCosect();
  //  double eConservation = (finalEt - finalPt)/initialPt;
  //  double cesx = fabs(h.CesX(h.phiAtR(184.0))); 
  //  double cesz = fabs(h.zAtR(184.0)); 
  //  if ((initialPt-finalPt)>3 && cesz>5 && cesx>18 && initialZatCal<230.0 && finalPt>15.0 && initialPt>25.0 && eConservation>-0.05 && eConservation<0.0) std::cout << " Econservation= " << eConservation << " cesX=" << cesx << " cesz=" << cesz << " initialPt=" << initialPt << " finalPt=" << finalPt << " ipt-fpt=" << initialPt-finalPt << " finalEt=" << finalEt << " ipt-fet=" << initialPt - finalEt << std::endl;
 
  float ran1Gaus01 =  ran->Gaus(0.0,1.0);
  float ran2Gaus01 =  ran->Gaus(0.0,1.0);
  h.SmearClus(ran1Gaus01,ran2Gaus01);

}

// do QED calculation, separate out this code into a method, AVK July 2007
void CotSim::makeQEDRadiation(Helix & h) {

  double yconv = -1;
  double rconv = 0.0;
  double ta = -9999.0;
  double zprime = -9999.0;
  double localz = -9999.0;
  double localphi = -9999.0; 
  double egamma = 0.0001;
  bool doMuon = (h.getMass()>0.001);

  //  std::cout << nBremsCor << " " << nBrems << " " << bremCor << std::endl;

  if (doQED && !withExternalPhoton) {

    // using lepton trajectory for QED photon, if collinear photon
   ta = 0.0;
   zprime = h.getCott();
   localz = h.getZ0();
   localphi = h.getPhi0();

    if (doWgradFsr) {
      // use WGRAD histogram to generate QED photon

      double yFSR, drFSR;
      getYdRWgradFSR(yFSR,drFSR,doMuon);

      if (yFSR > 0.99) yFSR = 0.99;
      egamma = yFSR * h.getE();
      double flatPhi = 2 * M_PI * ran->Uniform();  
      h.makeWgradFSR(yFSR,drFSR,flatPhi);
      //      std::cout << "photon E dR = " << yFSR*h.getE() << " " << drFSR << " track E = " << h.getE() << " ";
    }
  } else if (withExternalPhoton) egamma = h.getPhotonE();

  if ((doQED && doWgradFsr) || withExternalPhoton) {
    // using photon trajectory for QED photon
    ta = 0.0;
    zprime = h.getPhotonCott();
    localz = h.getZ0(); 
    localphi = h.getPhotonPhi0(); 
  }
    
  if (doQED || withExternalPhoton) {

    // find remaining radiation lengths for photon conversion
    double intx0 = 0;
    double photonx0, photondedxconst, photondedxi0;
    for (int jscat=0; jscat<NLAYERS; jscat++) {
      double photonz = localz + zprime*(layerR[jscat]-0.1);
      double photonzMin = localz + zprime*(layerR[jscat]-layerDR[jscat]/2.0-0.1);
      double photonzMax = localz + zprime*(layerR[jscat]+layerDR[jscat]/2.0-0.1);
      double photonphi = h.MovePhotonPhi( 0.1, layerR[jscat], localphi, ta );  
      //      std::cout << " integrating for QED photon conversion " << std::endl;
      getMaterialMap(jscat, photonz, photonzMin, photonzMax, photonphi, photonx0, photondedxconst, photondedxi0);
      intx0 += photonx0;
    }

    double photonCosect = sqrt(1.0 + zprime*zprime);
    intx0 *= photonCosect;
    splittingEffectiveRadiator = 0.0;
    if (egamma>0.0) splittingEffectiveRadiator = alphaOverPi * log(egamma/0.000511);
    if (splittingEffectiveRadiator<0.0) splittingEffectiveRadiator = 0.0; 
    intx0 += splittingEffectiveRadiator;

    // conversion cross section suppresion at low photon energy from Hubble tables: Chris
    double suppression = conversionSuppression(egamma);
    //    std::cout << egamma << " " << suppression << std::endl;

    double flat = ran->Uniform(); 
    double conversionProb = 1.0 - exp( - suppression * x0ForConv *intx0);
    if (flat < conversionProb) yconv = h.conversionSpectrum->GetRandom();   // access conversion spectrum 

    if (yconv > -0.9) {
      rconv = 40.5/2.0; // converted half way to COT inner radius 
    }
    else {
      flat = ran->Uniform();
      double conversionProb = 1.0 - exp( -suppression * x0ForConv *x0cot*96*photonCosect);
      if (flat < conversionProb) yconv = h.conversionSpectrum->GetRandom(); // access conversion spectrum 
      rconv = 85.0; // convert half way inside COT active volume
    }

    // do compton scattering for photon
    bool doCompton = true;
    if (withExternalPhoton) {
      if (!_doComptonForExternalPhoton) {
	double photonZatCal = localz + zprime*184;
	if (h.whereIsPhoton(localphi, photonZatCal) == 2) doCompton = false; // if this external photon is far from this lepton, dont Compton-scatter it
      } 
    }
    if (yconv < -0.9 && doCompton) {
      // compton is the ratio of compton scattering cross section to the conversion cross section
      double compton = comptonToConversionXSRatio(egamma);
      flat = ran->Uniform();
      if (flat < x0ForConv * (intx0+x0cot*96.0*photonCosect)*compton) {
	double comptonFraction = comptonSpectrum->GetRandom();  // scale down photon momentum according to compton scattering spectrum
	double eComptonElectron = egamma * (1.0 - comptonFraction); // define compton scattered electron energy
	egamma *= comptonFraction;  // scale down photon momentum according to compton scattering spectrum
	h.setPhoton(0.0,h.getPhotonPhi0(),0.00211593/
		    (egamma/photonCosect),h.getPhotonCott(),
		    h.getZ0());
	h.AddRadiationtoClus(eComptonElectron, 0.0, h.getPhotonPhi0(), 0.0, h.getZ0(), h.getPhotonCott(), 0.99999, 20.25, -1.0, 0.0);   // add compton electron energy to cluster or  recoil 
      }
    }

    if (!doWgradFsr && !withExternalPhoton) {
      //double precurv = h.getCurv();
      // remove for PHOTOS test, keep for custom radiation model
      //h.makeQED(yconv,rconv); // generate collinear photon according to Sudakov form factor
      /* for modifying photon recoil
      double postcurv = h.getCurv();
      double zeta = 1. - precurv/postcurv;
      //std::cout << "zeta: " << zeta << std::endl;

      // calculate recoil of lepton from photon
      // first go to psi rest frame
      double pT0 = 0.00211593 / fabs(precurv);
      double eta0 = TMath::ASinH(h.getCott());

      TLorentzVector muon14vector(0.,0.,0.,0.);
      TVector3 psiBoost;

      muon14vector.SetPtEtaPhiM(pT0, eta0, h.getPhi0(), 0.105658);
      psiBoost = psi.BoostVector();
      muon14vector.Boost(-psiBoost);
      double beta = muon14vector.Beta();

      // now calculate recoil angle
      double flat = ran->Uniform();
      double trialy = 1. - (1 - beta)*pow((1+beta)/(1-beta),flat);
      trialy /= beta;
      flat = ran->Uniform();
      if (flat < 1 - (1 - beta*beta)/(2.*(1 - beta*trialy)) ) { // try again 
	flat = ran->Uniform();
	trialy = 1. - (1 - beta)*pow((1+beta)/(1-beta),flat);
	trialy /= beta;
	flat = ran->Uniform();
	if (flat < 1 - (1 - beta*beta)/(2.*(1 - beta*trialy)) ) trialy = 1.; // give up, photon is collinear
      }
      //      std::cout << "cos theta: " << trialy << std::endl;
      // fraction of energy loss accounting for recoil
      double pfrac = (1 - zeta)*(1 - zeta*(1 - beta*beta)/(2*(1-zeta)*(1-beta*trialy)) );
      double pfinal = muon14vector.P()*pfrac;
      // final four-vector
      double sintheta = sin(acos(trialy));
      double phi = ran->Uniform();
      phi *= 2.*M_PI;
      const double mJpsi = 3.0969;

      double px = -mJpsi*zeta*sintheta*cos(phi)/2.;
      double py = -mJpsi*zeta*sintheta*sin(phi)/2.;
      double pz = sqrt(pfinal*pfinal - px*px - py*py);
      if (muon14vector.Pz() < 0.) pz = -pz;
      double e = sqrt(pfinal*pfinal+0.105658*0.105658);
      muon14vector.SetPxPyPzE(px,py,pz,e);
      muon14vector.Boost(psiBoost);

      if (h.getCurv() > 0.)
	h.setCurv(0.00211593/muon14vector.Pt());
      else 
	h.setCurv(-0.00211593/muon14vector.Pt());

      h.setPhi0(muon14vector.Phi());
      h.setCott(1.0/tan(muon14vector.Theta()));

      // now need to deal with spectator muon
      espec = mJpsi - e - zeta*mJpsi/2.;
      pzspec = pz + zeta*mJpsi*trialy/2.;
      if (muon14vector.Pz() > 0.) pzspec = -pzspec;
      */
    }
  }

  h.mergePhoton(yconv,rconv,withExternalPhoton);
  //  if (h.conversionElectronPt > 0.0001)  std::cout << h.conversionElectronPt << std::endl;
}

// load the detector material description
void CotSim::loadMaterialMaps() {

  //
  // unsafe example script for SiliMap histogram file
  // analysis.
  //
  // Kurt Rinnert, Jul-23-2002, <rinnert@fnal.gov>
  //

    // histograms for material properties
    TH2F*  X0        = new TH2F();
    TH2F*  dEdxConst = new TH2F();
    TH2F*  dEdxI0    = new TH2F();
    // layer properties
    float rMin, rMax, zMin, zMax, phiMin, phiMax;
    int nBinsPhi, nBinsZ;

    std::cout << " loading silimap tree... " << std::endl;
    // contains the tree
    TFile* hmf = new TFile("SiliMap_tree_05030101.root","READ");
    //    hmf = new TFile("SiliMapHistos_490.root","READ");
    TTree * siliMap = ( TTree* ) hmf->Get("siliMap");
    std::cout << " loaded silimap tree... " << std::endl;

    siliMap->SetBranchAddress("X0",&X0);
    siliMap->SetBranchAddress("dEdxConst",&dEdxConst);
    siliMap->SetBranchAddress("dEdxI0",&dEdxI0);
    siliMap->SetBranchAddress("rMin",&rMin);
    siliMap->SetBranchAddress("rMax",&rMax);
    siliMap->SetBranchAddress("zMin",&zMin);
    siliMap->SetBranchAddress("zMax",&zMax);
    siliMap->SetBranchAddress("phiMin",&phiMin);
    siliMap->SetBranchAddress("phiMax",&phiMax);
    siliMap->SetBranchAddress("nBinsPhi",&nBinsPhi);
    siliMap->SetBranchAddress("nBinsZ",&nBinsZ);

   Int_t nlayers = Int_t(siliMap->GetEntries());
   if (nlayers != NLAYERS) std::cout << " incorrect number of layers " << std::endl;

   std::cout << " started peeling silimap tree... " << std::endl;
  for (int layer=0; layer<NLAYERS; layer++) {
    std::cout << " peeling silimap layer " << layer << std::endl;
    siliMap->GetEntry(layer);
    siliMap->Show();
    layerR[layer] = 1.0*(rMax+rMin)/2.0; 
    layerDR[layer] = rMax-rMin;
    // AVK: commented out on 17 March 2015
    //if (layer==21) layerR[layer] *= 1.5; // AVK adjust phantom layer radius in portcard region
    //if (layer==21) layerR[layer] *= 0.5; // AVK adjust phantom layer radius in portcard region
 
    nZBins[layer] = nBinsZ;
    if (nBinsZ==999 && NZBIN==333) nZBins[layer] = nBinsZ/3;
    nPhiBins[layer] = nBinsPhi;

    if (nBinsZ==999 && nZBins[layer]!=NZBIN) 
      std::cout << " !!! incorrect number of Z bins in loadMaterialMaps !!! " << std::endl;
    if (nBinsPhi>NPHIBIN) 
      std::cout << " !!! not enough Phi bins in loadMaterialMaps !!! " << std::endl;

    for (Int_t i=1; i<=nZBins[layer]; ++i) {
        int zindex = 3*(i-1);
	for (Int_t j=1; j<=nBinsPhi; ++j)  {
          double x0avg = 1.0 / X0->GetBinContent(i,j); 
          if (nBinsZ==999 && NZBIN==333)
                 x0avg = ( 1.0/X0->GetBinContent(zindex+1,j) + 
               	           1.0/X0->GetBinContent(zindex+2,j) +
               	           1.0/X0->GetBinContent(zindex+3,j) ) / 3.0;
	  X0Map[layer][i-1][j-1] = (rMax-rMin) * x0avg;
	  //	  std::cout << i << " " << j << " X0Map = " << X0Map[layer][i-1][j-1] << std::endl;
	  /*
          if (j%3 == 0) { // AVK, make the material distribution more clumpy by aggregating adjacent bins in phi, 9 September 2011
	    X0Map[layer][i-1][j-1] += X0Map[layer][i-1][j-2];
	    X0Map[layer][i-1][j-2] = 0.0;
	    X0Map[layer][i-1][j-1] += X0Map[layer][i-1][j-3];
	    X0Map[layer][i-1][j-3] = 0.0;
	  }
	  */
	  dEdxConstMap[layer][i-1][j-1]=dEdxConst->GetBinContent(i,j);
          if (nBinsZ==999 && NZBIN==333)
	  dEdxConstMap[layer][i-1][j-1]=
                           (dEdxConst->GetBinContent(zindex+1,j)
                          + dEdxConst->GetBinContent(zindex+2,j)
                          + dEdxConst->GetBinContent(zindex+3,j))/3.0;
  
          dEdxI0Map[layer][i-1][j-1] = dEdxI0->GetBinContent(i,j);
          if (nBinsZ==999 && NZBIN==333)
          dEdxI0Map[layer][i-1][j-1] = exp ( (
                                log(dEdxI0->GetBinContent(zindex+1,j)) +
                                log(dEdxI0->GetBinContent(zindex+1,j)) +
                                log(dEdxI0->GetBinContent(zindex+1,j)) ) / 3.0 );

          const bool doCdfsimTuning = false;
          //const bool doCdfsimTuning = true;
	  if (doCdfsimTuning) {
	  if (layer==4 && fabs(dEdxConstMap[layer][i-1][j-1]-1.09806e-05)<1.0e-7 && fabs(dEdxI0Map[layer][i-1][j-1]-387.069)<1.0) {
	    //CH, AVK make SiliMap reproduce CDFSim better, 21 March 2015
	    dEdxI0Map[layer][i-1][j-1] = 104.59;
	    dEdxConstMap[layer][i-1][j-1]=1.84841e-07;
	  }

	  if (layer==6 && ((i > 293 && i < 391) || (i > 449 && i < 547) ||
			   (i > 605 && i < 703)) && fabs(dEdxConstMap[layer][i-1][j-1]-1.84841e-07)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-104.59)<1.0) {
	    dEdxI0Map[layer][i-1][j-1] = 1287.66;
	    dEdxConstMap[layer][i-1][j-1]= 6.94475e-05;
	  }

	  if ((layer>6 && layer<20) && i > 265 && i < 735 &&
	      fabs(dEdxConstMap[layer][i-1][j-1]-1.84841e-07)<1.0e-9 &&
	      fabs(dEdxI0Map[layer][i-1][j-1]-104.59)<1.0) {
	    dEdxI0Map[layer][i-1][j-1] = 847.143;
	    dEdxConstMap[layer][i-1][j-1]= 5.39577e-06;
	  }

	  if ((layer==7) && i > 265 && i < 735) {
	    if ((fabs(dEdxConstMap[layer][i-1][j-1]-1.32562e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-209.304)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-6.39803e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-907.764)<1.0) ) {
	      dEdxI0Map[layer][i-1][j-1] =381.64;
	      dEdxConstMap[layer][i-1][j-1]= 9.95161e-05;
	    }
	    if ((fabs(dEdxConstMap[layer][i-1][j-1]-1.9212e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-209.741)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-2.31474e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-209.974)<1.0) ) {
	      dEdxI0Map[layer][i-1][j-1] = 300.41;
	      dEdxConstMap[layer][i-1][j-1]= 4.14089e-05;
	    }
	    if ((fabs(dEdxConstMap[layer][i-1][j-1]-2.76888e-06)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-785.693)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-5.39577e-06)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-847.143)<1.0) ) {
	      dEdxI0Map[layer][i-1][j-1] = 870.949;
	      dEdxConstMap[layer][i-1][j-1]= 8.454e-06;
	    }
	  }

	  if ((layer==8) && i > 265 && i < 735) {
	    if (fabs(dEdxConstMap[layer][i-1][j-1]-1.60604e-05)<1.0e-9 &&
		fabs(dEdxI0Map[layer][i-1][j-1]-632.171)<1.0) {
	      dEdxI0Map[layer][i-1][j-1] = 265.976;
	      dEdxConstMap[layer][i-1][j-1]= 0.000187133;
	    }
	    if (fabs(dEdxConstMap[layer][i-1][j-1]-0.000181917)<1.0e-9 &&
		fabs(dEdxI0Map[layer][i-1][j-1]-265.918)<1.0) {
	      dEdxI0Map[layer][i-1][j-1] = 911.831;
	      dEdxConstMap[layer][i-1][j-1]= 0.000250078;
	    }
	  }

	  if ((layer==9) && i > 265 && i < 735) {
	    if (fabs(dEdxConstMap[layer][i-1][j-1]-7.20536e-05)<1.0e-9 &&
		fabs(dEdxI0Map[layer][i-1][j-1]-596.317)<1.0) {
	      dEdxI0Map[layer][i-1][j-1] =381.193;
	      dEdxConstMap[layer][i-1][j-1]=0.000347715;
	    }
	    if (fabs(dEdxConstMap[layer][i-1][j-1]-5.39577e-06)<1.0e-9 &&
		fabs(dEdxI0Map[layer][i-1][j-1]-847.143)<1.0) {
	      dEdxI0Map[layer][i-1][j-1] =329.761;
	      dEdxConstMap[layer][i-1][j-1]=8.08956e-05;
	    }
	  }

	  if ((layer==10) && i > 265 && i < 735) {
	    if ((fabs(dEdxConstMap[layer][i-1][j-1]-2.2254e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-897.22)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-3.59212e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-903.33)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-1.88628e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-209.669)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-2.79609e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-210.141)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-2.54516e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-210.125)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-3.29278e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-902.335)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-2.20063e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-896.801)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-2.48314e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-898.711)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-2.92945e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-901.007)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-3.48224e-05)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-903.001)<1.0)) {
	      dEdxI0Map[layer][i-1][j-1] =908.341;
	      dEdxConstMap[layer][i-1][j-1]=8.0473e-05;
	    }
	    if ((fabs(dEdxConstMap[layer][i-1][j-1]-5.39577e-06)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-847.143)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-1.12976e-06)<1.0e-9 &&
		 fabs(dEdxI0Map[layer][i-1][j-1]-190.941)<1.0) ) {
	      dEdxI0Map[layer][i-1][j-1] =692.284;
	      dEdxConstMap[layer][i-1][j-1]=1.55453e-06;
	    }
	  }


	  if ((layer==12) && i > 265 && i < 735) {
	    if ((fabs(dEdxConstMap[layer][i-1][j-1]-3.32124e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-1278.28)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-3.44128e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-1278.9)<1.0)  ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-3.3951e-05)<1.0e-9 &&  fabs(dEdxI0Map[layer][i-1][j-1]-1278.66)<1.0) ) {
	      dEdxI0Map[layer][i-1][j-1] =319.748;
	      dEdxConstMap[layer][i-1][j-1]=0.000155342;
	    }
	    if (fabs(dEdxConstMap[layer][i-1][j-1]-5.39577e-06)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-847.143)<1.0) {
	      dEdxI0Map[layer][i-1][j-1] =846.341;
	      dEdxConstMap[layer][i-1][j-1]=8.78501e-06;
	    }
	    if ((fabs(dEdxConstMap[layer][i-1][j-1]-0.000260754)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-268.414)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-0.00027417)<1.0e-9 &&  fabs(dEdxI0Map[layer][i-1][j-1]-283.138)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-0.000266822)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-276.024)<1.0) ) {
	      dEdxI0Map[layer][i-1][j-1] =360.132;
	      dEdxConstMap[layer][i-1][j-1]=0.000343701;
	    }
	  }

	  if ((layer==13) && i > 265 && i < 735) {
	    if ((fabs(dEdxConstMap[layer][i-1][j-1]-4.33757e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-905.094)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-7.73871e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-908.688)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-7.53973e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-908.557)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-7.02887e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-908.266)<1.0) ||
		(fabs(dEdxConstMap[layer][i-1][j-1]-4.58046e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-908.022)<1.0) ) {
	      dEdxI0Map[layer][i-1][j-1] =911.091;
	      dEdxConstMap[layer][i-1][j-1]=0.000198634;
	    }
	  }

	    if ((layer==15) && i > 265 && i < 735) {
	      if (fabs(dEdxConstMap[layer][i-1][j-1]-0.000232212)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-268.192)<1.0 ) {
		dEdxI0Map[layer][i-1][j-1] =367.39;
		dEdxConstMap[layer][i-1][j-1]=0.000306952;
	      }
	      if (fabs(dEdxConstMap[layer][i-1][j-1]-5.39577e-06)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-847.143)<1.0) {
		dEdxI0Map[layer][i-1][j-1] =782.109;
		dEdxConstMap[layer][i-1][j-1]=1.00648e-05;
	      }
	    }

	    if ((layer==16) && i > 265 && i < 735) {
	      if ((fabs(dEdxConstMap[layer][i-1][j-1]-3.54883e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-902.923)<1.0) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-5.78642e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-907.186)<1.0)) {
		dEdxI0Map[layer][i-1][j-1] =910.822;
		dEdxConstMap[layer][i-1][j-1]=0.000194854;
	      }
	    }

	    if ((layer==18) && i > 265 && i < 735) {
	      if ((fabs(dEdxConstMap[layer][i-1][j-1]-0.000183511)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-267.97)<1.0) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-0.000185173)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-265.93)<1.0) ) {
		dEdxI0Map[layer][i-1][j-1] =411.593;
		dEdxConstMap[layer][i-1][j-1]=0.000291297;
	      }
	      if (fabs(dEdxConstMap[layer][i-1][j-1]-5.39577e-06)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-847.143)<1.0) {
		dEdxI0Map[layer][i-1][j-1] =1263.55;
		dEdxConstMap[layer][i-1][j-1]=1.81834e-05;
	      }
	    }

	    if ((layer==19) && i > 265 && i < 735) {
	      if (fabs(dEdxConstMap[layer][i-1][j-1]-2.39288e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-883.974)<1.0 ) {
		dEdxI0Map[layer][i-1][j-1] = 899.843;
		dEdxConstMap[layer][i-1][j-1]= 5.52151e-05;
	      }
	      if (( fabs(dEdxConstMap[layer][i-1][j-1]-1.95723e-06)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-348.183)<1.0) ||
		  ( fabs(dEdxConstMap[layer][i-1][j-1]-5.39577e-06)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-847.143)<1.0) ) {
		dEdxI0Map[layer][i-1][j-1] =272.415;
		dEdxConstMap[layer][i-1][j-1]=2.50041e-06;
	      }
	    }

	    if ((layer==20) && i > 265 && i < 735) {
	      if ((fabs(dEdxConstMap[layer][i-1][j-1]-4.938e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-236.371)<1.0 ) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-4.88899e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-234.708)<1.0 ) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-3.23202e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-236.543)<1.0 ) ) {
		dEdxI0Map[layer][i-1][j-1] = 239.286;
		dEdxConstMap[layer][i-1][j-1]= 1.89463e-05;
	      }
	      if ((fabs(dEdxConstMap[layer][i-1][j-1]-6.35892e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-184.2)<1.0 ) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-5.65059e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-187.219)<1.0 ) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-6.28543e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-184.429)<1.0 ) ) {
		dEdxI0Map[layer][i-1][j-1] =237.98;
		dEdxConstMap[layer][i-1][j-1]=3.66099e-05;
	      }
	    }

	    if (layer==21) {
	      if (fabs(dEdxConstMap[layer][i-1][j-1]-7.17009e-06)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-341.113)<1.0 ) {
		dEdxI0Map[layer][i-1][j-1] = 331.161;
		dEdxConstMap[layer][i-1][j-1]= 1.63919e-05;
	      }
	      if (( fabs(dEdxConstMap[layer][i-1][j-1]-1.95723e-06)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-348.183)<1.0) ||
		  ( fabs(dEdxConstMap[layer][i-1][j-1]-5.39577e-06)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-847.143)<1.0) ) {
		dEdxI0Map[layer][i-1][j-1] =233.375;
		dEdxConstMap[layer][i-1][j-1]=6.98169e-06;
	      }
	      if (( fabs(dEdxConstMap[layer][i-1][j-1]-4.20816e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-247.593)<1.0) ||
		  ( fabs(dEdxConstMap[layer][i-1][j-1]-3.62925e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-250.196)<1.0) ||
		  ( fabs(dEdxConstMap[layer][i-1][j-1]-3.97412e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-248.54)<1.0) ||
		  ( fabs(dEdxConstMap[layer][i-1][j-1]-4.01706e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-248.356)<1.0) ||
		  ( fabs(dEdxConstMap[layer][i-1][j-1]-1.63919e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-331.161)<1.0) ||
		  ( fabs(dEdxConstMap[layer][i-1][j-1]-2.80092e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-267.447)<1.0) ) {
		dEdxI0Map[layer][i-1][j-1] =276.808;
		dEdxConstMap[layer][i-1][j-1]=6.67298e-05;
	      }
	      if (( fabs(dEdxConstMap[layer][i-1][j-1]-3.50414e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-250.885)<1.0) ||
		  ( fabs(dEdxConstMap[layer][i-1][j-1]-3.56615e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-250.533)<1.0) ) {
		dEdxI0Map[layer][i-1][j-1] =267.447;
		dEdxConstMap[layer][i-1][j-1]=2.80092e-05;
	      }
	    }
	    
	    if (layer==22) {
	      if (fabs(dEdxConstMap[layer][i-1][j-1]-2.08573e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-1267.71)<1.0 ) {
		dEdxI0Map[layer][i-1][j-1] = 210.008;
		dEdxConstMap[layer][i-1][j-1]= 3.20564e-05;
	      }
	    }

	    if (layer==24) {
	      if (fabs(dEdxConstMap[layer][i-1][j-1]-1.0114e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-228.564)<1.0 && i>450 && i<550) {
		dEdxI0Map[layer][i-1][j-1] = 1267.71;
		dEdxConstMap[layer][i-1][j-1]= 2.08573e-05;
	      }
	      if ((fabs(dEdxConstMap[layer][i-1][j-1]-1.43697e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-229.542)<1.0 ) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-1.0114e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-228.564)<1.0 ) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-2.14619e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-230.304)<1.0 ) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-2.99468e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-268.485)<1.0 ) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-1.33058e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-229.355)<1.0 ) ) {
		dEdxI0Map[layer][i-1][j-1] = 207.196;
		dEdxConstMap[layer][i-1][j-1]= 4.66503e-07;
	      }
	    }
	    
	    if (layer==26) {
	      if ((fabs(dEdxConstMap[layer][i-1][j-1]-1.84841e-07)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-104.59)<1.0 && ((i > 350 && i < 400) || (i > 600 && i < 650))) ||
		  (fabs(dEdxConstMap[layer][i-1][j-1]-3.58297e-05)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-1279.58)<1.0) ) {
		dEdxI0Map[layer][i-1][j-1] = 1283.76;
		dEdxConstMap[layer][i-1][j-1]= 5.53618e-05;
	      }
	    }

	    if (layer==28) {
	      if (fabs(dEdxConstMap[layer][i-1][j-1]-1.84841e-07)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-104.59)<1.0 && i > 249 && i < 751) {
		dEdxI0Map[layer][i-1][j-1] = 104.59;
		dEdxConstMap[layer][i-1][j-1]= 4.99562e-05;
	      }
	    }

	    if (layer==29) {
	      if (fabs(dEdxConstMap[layer][i-1][j-1]-1.84841e-07)<1.0e-9 && fabs(dEdxI0Map[layer][i-1][j-1]-104.59)<1.0 && i > 249 && i < 751) {
		dEdxI0Map[layer][i-1][j-1] = 209.993;
		dEdxConstMap[layer][i-1][j-1]= 9.75037e-05;
	      }
	    }

	    //	    if (layer==31) {	      dEdxI0Map[layer][i-1][j-1] = 265.976;	      dEdxConstMap[layer][i-1][j-1]= 0.000187133;	    }

	  } // if tuning

	  //	  if (layer==4) { std::cout << "i:" << i << " phi: " << j << " dEdxConstMap: " << dEdxConstMap[layer][i-1][j-1] << " dEdxI0Map: " << dEdxI0Map[layer][i-1][j-1] << std::endl;	  }

	} // end phi loop
    } // end z loop
    
    //    std::cout << layer << " R = " << layerR[layer] << " deltaR = " << (rMax-rMin) << std::endl;
    //    std::cout << nZBins[layer] << " " << nPhiBins[layer] << std::endl;
    loZBinEdge[layer] = zMin;
    hiZBinEdge[layer] = zMax;
    //    std::cout << loZBinEdge[layer] << " " << hiZBinEdge[layer] << std::endl;
  }

  hmf->Close();

  // now read in Cosmic-ray Z scan correction to dE/dx

  std::ifstream cosmicZScanRatioFile ("./cosmicZScanRatio.txt"); 
  if ( !cosmicZScanRatioFile ) std::cout << "cosmicZScanRatio.txt file could not be opened" << std::endl; 
  else {
    cosmicZScanRatioFile >> cosmicZScanRatioNbins;
    if (cosmicZScanRatioNbins > NZBIN_COSMICZSCAN) 
      std::cout << " !!! not enough NZBIN_COSMICZSCAN bins in loadMaterialMaps !!! " << std::endl;
    
    cosmicZScanRatioFile >> cosmicZScanRatioZmin;   
    cosmicZScanRatioFile >> cosmicZScanRatioZmax; 
    
    float ratioError;
    for (int bin = 1; bin < cosmicZScanRatioNbins+1; ++bin)
      cosmicZScanRatioFile >> cosmicZScanRatio[bin-1] >> ratioError; 

    cosmicZScanRatioFile.close();
  }
    
  //    for (int bin = 0; bin < cosmicZScanRatioNbins; ++bin) std::cout <<  cosmicZScanRatio[bin] << std::endl; 

  // define bremsstrahlung and conversion spectra
  bremsSpectrum = new TF1("bremsSpectrum","4.0/(3.0*x) - 4.0/3.0 + x",bremsYcut,1.0); 
  bremsSpectrum->SetNpx(50000);
  // 0.0253 for silicon, 0.02721 for copper
  bremsSpectrumCor = new TF1("bremsSpectrumCor","4.0/(3.0*x) - 4.0/3.0 + x + 0.02721*(1.0/x -1.0) + 0.0*( (1.0 + x)/(1.0 + 10.0*x*x*x) - 1.0)",bremsYcut,1.0); 
  bremsSpectrumCor->SetNpx(50000);
  comptonSpectrum = new TF1("comptonSpectrum","x + 1.0/x",0.001,1.0); // Chris, Ashutosh, Bo 21Nov06, remove y^4 bug
  comptonSpectrum->SetNpx(20000);

  gDirectory->GetList()->Delete();

  return;
}

// return detector material quantities from maps
void CotSim::getMaterialMap(const int & layer, const double & z, 
			    const double & zmin, const double & zmax,
              const double & phi, double & x0, double & dEdxConst, 
              double & dEdxI0) {

  const bool zAverage = true;
  x0 = 0.00000001;
  dEdxConst = 1.0e-11;
  dEdxI0 = 1.0;

  int zbin = 0;
  int zbinMin = 0;
  int zbinMax = 0;
  int phibin = 0;

  float cosmicZScanRatioCorrection = 1.0;

  //  std::cout << nZBins << " " << nPhiBins[layer] << std::endl;
  
  //  std::cout << " phi = " << phi << " z = " << z << " layer = " << layer << " z edges = " << 
  //    loZBinEdge[layer] << " " << hiZBinEdge[layer] << std::endl; 

  if (phi>-900.0) { // otherwise this layer is not crossed due to large impact parameter

    if ( (z>=hiZBinEdge[layer]) || (z<=loZBinEdge[layer]) || (zmin>=hiZBinEdge[layer]) || (zmin<=loZBinEdge[layer]) || (zmax>=hiZBinEdge[layer]) || (zmax<=loZBinEdge[layer])) {
      dEdxConst = 0.8e-05;
    }
    else {
      if (phi<0) std::cout << " phi negative " << phi << std::endl;
      if (phi>2*M_PI) std::cout << " phi too large " << std::endl;
      
      zbin = int(floor(nZBins[layer]*(z-loZBinEdge[layer])/(hiZBinEdge[layer]-loZBinEdge[layer])));
      zbinMin = int(floor(nZBins[layer]*(zmin-loZBinEdge[layer])/(hiZBinEdge[layer]-loZBinEdge[layer])));
      zbinMax = int(floor(nZBins[layer]*(zmax-loZBinEdge[layer])/(hiZBinEdge[layer]-loZBinEdge[layer])));
      //  std::cout << z << " " << zbin << std::endl;
      
      if (zbinMin > zbinMax) { // swap min and max bin number
	int tmp = zbinMin;
	zbinMin = zbinMax;
	zbinMax = tmp;	
      }

      //      std::cout << layer << " " << zmin << " " << zmax << " " << zbinMin << " " << zbin << " " << zbinMax << std::endl;

      int nzbins = 0;

      phibin = int(floor(nPhiBins[layer]*phi/(2*M_PI)));
      //  std::cout << phi << " " << phibin << std::endl;
      
      if (zbin>-1 && phibin>-1 && zbin<nZBins[layer] && phibin<nPhiBins[layer]) {
	if (!zAverage) x0 = X0Map[layer][zbin][phibin]; // x0 evaluated at single z at layer's central radius is superceded below by average over z bins, below; CH, AVK 9 December 2010
	dEdxI0 = dEdxI0Map[layer][zbin][phibin];
	dEdxConst = dEdxConstMap[layer][zbin][phibin];
      }
      
      for (int izbin = zbinMin; izbin <= zbinMax; izbin++) { // for radiation lengths, integrate over zBins crossed by track over total layer thickness
	if (izbin>-1 && phibin>-1 && izbin<nZBins[layer] && phibin<nPhiBins[layer]) {
	  nzbins++;
	  if (zAverage) x0 += X0Map[layer][izbin][phibin];
	}
      }
      if (nzbins<1) std::cout << " !!! no z bins crossed in Silimap lookup, PROBLEM !!! " << std::endl;
      if (zAverage) x0 /= float(nzbins); // now average over zBins crossed, allows for non-vertical tracks to average over variation in z within a siliMap layer
    }

    // now apply cosmic-ray Z scan correction to dE/dx  
    if (applyCosmicZScan) {
      int zbin_cosmicZscan = int ( floor ( cosmicZScanRatioNbins * 
	  (fabs(z) - cosmicZScanRatioZmin) / (cosmicZScanRatioZmax - cosmicZScanRatioZmin) ) );
      if (zbin_cosmicZscan>-1 && zbin_cosmicZscan<cosmicZScanRatioNbins) 
	cosmicZScanRatioCorrection = cosmicZScanRatio[zbin_cosmicZscan];
      else  {
	/*
	std::cout << "bad zbin_cosmicZscan = " << zbin_cosmicZscan << std::endl;
	std::cout << " phi = " << phi << " z = " << z << " layer = " << layer << " z edges = " << 
	  loZBinEdge[layer] << " " << hiZBinEdge[layer] << std::endl; 
	*/
      }
    }
    
  }

  // extra material is primarily with port cards and cables, not silicon or inner can - tests CPH 6/26
  //if (layer != 21 && layer < 31 && layer > 0) 
  //if (layer > 21 && layer < 31 && layer > 0) 
  //if (layer == 21) 
  if (fabs(z) > 0.) { // was 2.
    dEdxConst *= scaleMaterial;
    if (fabs(z) < 6.) dEdxConst *= 1. + (3.-fabs(z))/30.; 
  }
  //dEdxConst = scaleMaterial * dEdxConst;
  dEdxConst = dEdxConst * cosmicZScanRatioCorrection;
  if (fabs(z)>1125 && fabs(z)<126) std::cout << cosmicZScanRatioCorrection << std::endl;

    /*
  if (inSVXbulkhead(z,0.0)) { // AVK dilute bulkhead material
    const double clumpyFraction = 0.2; // CH, AVK, fraction of material that is clumpy
    double flat = ran->Uniform();
    if (flat<clumpyFraction) {
      flat =ran->Uniform();
      if (flat<0.5) x0 = 0;
      else x0 *= 2.0;
    }
    x0 = 0;
    const int nAverage =15;
    for (int iAverage=-nAverage; iAverage<nAverage+1; iAverage++) x0 += X0Map[layer][zbin+iAverage][phibin];
    x0 /= (2*nAverage+1); // AVK smear out material in bulkhead 
  }
    */

  if (!doW) x0 *= scaleRadLenWvsZ; // AVK 29 November 2010, apply additional correction for Z, not W
  //  x0 *= 1.0 + 0.0 * (fabs(z/20.0)-1.0); // AVK add fine-tuning to flatten z-dependence of radiation length scaling, 24 September 2010
  //  if (inSVXbulkhead(z,0.0) && layerR[layer]<14.0) x0 *= 1.05; // AVK increase material in SVX bulkheads
  const int nBinsZsili = 16;
  //  const double tuneX0vszSili[nBinsZsili] = {0.91, 0.94, 1.00, 1.09, 1.10, 1.11, 1.04, 1.04, 1.05, 1.06, 1.17, 1.19, 1.20, 1.20, 1.20, 1.20};
  int zSiliBin = int(floor(fabs(z/4.0)));
  if (zSiliBin>(nBinsZsili-1)) zSiliBin = nBinsZsili-1; 
  //  x0 *= tuneX0vszSili[zSiliBin]; // CH, AVK tune silimap distribution of material vs z using conversions or W E/p tail
  
  //  x0 = 0.005; // AVK try uniform distribution

  if (fabs(z)>45.0 && fabs(z)<55.0 && layerR[layer]>14.0 && layerR[layer]<20.0) {
  // see Manfred Paulini talk 
  // http://www-cdf.fnal.gov/internal/WebTalks/Archive/0403/040325_cdf_simulation/03_040325_cdf_simulation_ Manfred_Paulini_1_sim_mtg_040325.pdf
    // page 3 2D map, block of material not present in the data, so suppress in SiliMap
    // AVK 20 August 2009
    //    x0 *= 0.1;
    //    dEdxConst *= 0.1;
  }

  //  std::cout << z << " " << phi << " " << xbin << " " << ybin <<
  //    " " << x0 << " " << nbinsx << " " << nbinsy << std::endl;

  // AVK 10 March 2016, add clumpiness 
  //  std::cout << layer << " " << z << " " << phi << " " << x0 << std::endl;
  if (x0<0.008) {
    const double clumpyFraction = 1.0/5.0;
    double flat = ran->Uniform();                                                    
    if (flat<clumpyFraction) {x0 /= clumpyFraction;} else { x0 = 0.0; }
  }

  if (layer==21) {
    //    double flat = ran->Uniform(); if (flat<0.03) {x0 += 0.066;}            x0 += 0.0;
  }
  //  x0 *= 1.007;  x0 = max(0.00005,x0);

  //  if (x0>0.05) { x0 = 0.05;}  else { x0 += 0.0002;}
  
  return;  
}

// return y and dR for WGRAD FSR photon
void CotSim::getYdRWgradFSR(double & yWgradFSR, double & dRWgradFSR, bool doMuon) {

  double y = 0;
  double dR = 0;
  if (doMuon) {
    hWgradFSRydRmu->GetRandom2(y,dR);
  }
  else {
    hWgradFSRydRe->GetRandom2(y,dR);
  }

  if (QEDgenerator == 0) {
  // histogram contains cube root of y and sqrt dR
  yWgradFSR = y*y*y;
  dRWgradFSR = dR*dR;
  }
  else if (QEDgenerator == 1 || QEDgenerator == 2 || QEDgenerator == 3) {
    //y axis is y
    yWgradFSR = exp(2.302585 * dR);
    dRWgradFSR = exp(2.302585 * y);
  }

  //  if (yWgradFSR>1 || dRWgradFSR>1) std::cout << dRWgradFSR << " " <<  yWgradFSR << std::endl;

  return;  
}

void CotSim::setDoW(bool d) { 
  doW = d;
  std::cout << doW << " in CotSim::setDoW QEDgenerator = " << QEDgenerator << std::endl;

  // read in WGRAD FSR distribution of y(gamma) vs dR(lepton,gamma)
  if (doW) {
    if (QEDgenerator == 0) {
    fWgradFSRydRmu = new TFile("muon_fsr_histogram_24jun05_10-4.root","READ");
    hWgradFSRydRmu = ( TH2D* ) fWgradFSRydRmu->Get("CubrtYvsSqrtDeltaR_mu");
    }
    else if (QEDgenerator == 1 || QEDgenerator == 3) {
      std::cout << " opening photos_mu_exp.root... " << std::endl;
      fWgradFSRydRmu = new TFile("photos_mu_exp.root","READ");
      if (QEDgenerator == 1) hWgradFSRydRmu = ( TH2D* ) fWgradFSRydRmu->Get("logdRlogy");
      if (QEDgenerator == 3) hWgradFSRydRmu = ( TH2D* ) fWgradFSRydRmu->Get("logdRlogy1photon");
    }
    else if (QEDgenerator == 2) {
      fWgradFSRydRmu = new TFile("wmv_FSR_Horace.root","READ");
      hWgradFSRydRmu = ( TH2D* ) fWgradFSRydRmu->Get("logdrlogy");
    }
  }
  else {
    if (QEDgenerator == 0) {
    fWgradFSRydRmu = new TFile("mw_mz_muon_fsr_histogram_24jun05_10-4.root","READ");
    hWgradFSRydRmu = ( TH2D* ) fWgradFSRydRmu->Get("CubrtYvsSqrtDeltaR_mu");
    }
    else if (QEDgenerator == 1 || QEDgenerator == 3) {
      fWgradFSRydRmu = new TFile("photos_mu_exp.root","READ");
      if (QEDgenerator == 1) hWgradFSRydRmu = ( TH2D* ) fWgradFSRydRmu->Get("logdRlogy");
      if (QEDgenerator == 3) hWgradFSRydRmu = ( TH2D* ) fWgradFSRydRmu->Get("logdRlogy1photon");
    }
    else if (QEDgenerator == 2) {
      fWgradFSRydRmu = new TFile("wmv_FSR_Horace.root","READ");
      hWgradFSRydRmu = ( TH2D* ) fWgradFSRydRmu->Get("logdrlogy");
    }
  }

  // now electrons
  if (doW) {
    if (QEDgenerator == 0) {
    fWgradFSRydRe = new TFile("electron_fsr_histogram_24jun05_10-4.root","READ");
    hWgradFSRydRe = ( TH2D* ) fWgradFSRydRe->Get("CubrtYvsSqrtDeltaR_e");
    }
    else if (QEDgenerator == 1 || QEDgenerator == 3) {
      fWgradFSRydRe = new TFile("photos_el_exp.root","READ");
      if (QEDgenerator == 1) hWgradFSRydRe = ( TH2D* ) fWgradFSRydRe->Get("logdRlogy");
      if (QEDgenerator == 3) hWgradFSRydRe = ( TH2D* ) fWgradFSRydRe->Get("logdRlogy1photon");
    }
    else if (QEDgenerator == 2) {
      fWgradFSRydRe = new TFile("wev_FSR_Horace.root","READ");
      hWgradFSRydRe = ( TH2D* ) fWgradFSRydRe->Get("logdrlogy");
    }
  }
  else {
    if (QEDgenerator == 0) {
    fWgradFSRydRe = new TFile("mw_mz_electron_fsr_histogram_24jun05_10-4.root","READ");
    hWgradFSRydRe = ( TH2D* ) fWgradFSRydRe->Get("CubrtYvsSqrtDeltaR_e");
    }
    else if (QEDgenerator == 1 || QEDgenerator == 3) {
      fWgradFSRydRe = new TFile("photos_el_exp.root","READ");
      if (QEDgenerator == 1) hWgradFSRydRe = ( TH2D* ) fWgradFSRydRe->Get("logdRlogy");
      if (QEDgenerator == 3) hWgradFSRydRe = ( TH2D* ) fWgradFSRydRe->Get("logdRlogy1photon");
    }
    else if (QEDgenerator == 2) {
      fWgradFSRydRe = new TFile("wev_FSR_Horace.root","READ");
      hWgradFSRydRe = ( TH2D* ) fWgradFSRydRe->Get("logdrlogy");
    }
  }

}

double CotSim::ELPM(double x0, double dE, double localr, int iLayer, double localZ) {

      // make a model where each Silimap layer contains two materials each of unknown thicknesses, AVK 3 September 2009
      // light material1 with fraction (1-f) and heavy material2 with fraction f of the radiation lengths in this layer of detector
      // total ionization energy loss and fractional radiation lengths must add to the given amounts
      // ionization energy loss scales as material atomic number Z and % radiation length scales as Z^2
  // iLayer is the Silimap layer number, localr is the radius of the layer, localZ is the z-coordinate in the layer
 
      const double BerylliumX0 = 35.28 ; // Beryllium radiation length in cm
      //      const double BerylliumDeDx = 2.947 ; // Beryllium minimum ionization energy loss in MeV / cm
      // high dedx ~ 105 MeV / x0

      //      const double CarbonEpoxyX0 = 50.31 ; // cot inner wall carbon+epoxy radiation length in cm, use polyethelyne
      //      const double CarbonEpoxyDeDx = 1.850 ; // cot inner wall carbon+epoxy minimum ionization energy loss in MeV / cm, use polyethelene
      // 90 MeV/x0

      // polymers are in the range 70-90 MeV/x0
      const double KaptonX0 = 50.31 ; // polyimide radiation length in cm
      const double KaptonDeDx = 1.850 ; // polyimide minimum ionization energy loss in MeV / cm
      // 74 MeV/x0

      const double BerylliumOxideX0 = 13.72 ; // Beryllium Oxide radiation length in cm
      const double BerylliumOxideDeDx = 5.012 ; // Beryllium Oxide minimum ionization energy loss in MeV / cm
      const double CarbonX0 = 21.35 ; // carbon radiation length in cm
      //      const double CarbonDeDx = 3.497 ; // carbon minimum ionization energy loss in MeV / cm
      // 68-74 MeV/x0

      /*
      const double PVCX0 = 19.63 ; // PVC radiation length in cm
      const double PVCDeDx = 2.313 ; // PVC minimum ionization energy loss in MeV / cm
      const double AlX0 = 8.897 ; // Aluminum radiation length in cm
      const double AlDeDx = 4.358 ; // Aluminum minimum ionization energy loss in MeV / cm
      */
      const double SiliconX0 = 9.37 ; // Silicon radiation length in cm
      const double SiliconDeDx = 3.876 ; // Silicon minimum ionization energy loss in MeV / cm
      const double GlassX0 = 10.69 ; // Plate Glass radiation length in cm
      const double GlassDeDx = 4.04 ; // Plate Glass minimum ionization energy loss in MeV / cm
      //      const double AluminaX0 = 7.038 ; // Alumina radiation length in cm
      //      const double AluminaDeDx = 6.54 ; // Alumina minimum ionization energy loss in MeV / cm
      // 44-35 MeV/x0
    
      const double CuX0 = 1.436 ; // Copper radiation length in cm
      const double CuDeDx = 12.57 ; // Copper minimum ionization energy loss in MeV / cm
      /*
      const double SilverX0 = 0.8543 ; // Silver radiation length in cm
      const double SilverDeDx = 13.64 ; // Silver minimum ionization energy loss in MeV / cm
      const double TinX0 = 1.206 ; // Tin radiation length in cm
      const double TinDeDx = 9.235 ; // Tin minimum ionization energy loss in MeV / cm
      const double LeadX0 = 0.5612 ; // Lead radiation length in cm
      const double LeadDeDx = 12.74 ; // Lead minimum ionization energy loss in MeV / cm
      */
      const double AuX0 = 0.3344 ; // Gold radiation length in cm
      const double AuDeDx = 21.9 ; // Gold minimum ionization energy loss in MeV / cm
      // lead, tungsten and Gold are very similar, MeV/x0 ~ 7, tin and silver are also similar ~ 11 MeV/x0, copper ~ 18
 
      const double ElpmOverX0 = 0.1532*72149.0 / CuX0;  // E_LPM = 72 TeV for Silicon, reduce by factor 0.1532 for Copper (scales as X0)

      double lightDeDx = BerylliumOxideDeDx;
      double lightX0 = BerylliumOxideX0;
      double heavyDeDx = CuDeDx;
      double heavyX0 = CuX0;

      if (localr<0) std::cout << " negative localr " << std::endl;

      bool inCOTRegion = false;
      if (iLayer==-1) {
	inCOTRegion = true;
      }

      bool inSiliconSensorRegion = true;

      bool inPortCardRegion = false;
      if (iLayer==21) {
	inPortCardRegion = true;
	inSiliconSensorRegion = false;
	float flat = ran->Uniform();
        if (flat<0.63) {
	  lightDeDx = KaptonDeDx;
	  lightX0 = KaptonX0;
	}
      }

      float flat = ran->Uniform();
      if ((flat<0.19 && inPortCardRegion) || (flat<0.35 && inCOTRegion)) {
	// Chris Hays says 10% of port card region is gold, 28 December 2010
	// Chris Hays says 40% of port card region is gold, 4 January 2011, if phantom layers were compensating for portcards and cables
	// Chris Hays says 19% of port card region is gold, spring 2011
	// Chris Hays says 35% of COT is tungten wires, 6 January 2011
	// code added by AVK
	heavyDeDx = AuDeDx;
	heavyX0 = AuX0;
      }

      if (iLayer==20) {
	// portcards
	inSiliconSensorRegion = false;
	lightDeDx = KaptonDeDx;
	lightX0 = KaptonX0;
	heavyDeDx = AuDeDx;
	heavyX0 = AuX0;
      }

      double absZ = fabs(localZ);
      bool inSvxHybridRegion = false;
      bool inSvxBulkheadRegion = false;
      if (iLayer>3 && iLayer<20) {
	if (absZ>9.0 && absZ<22.0) inSvxHybridRegion = true;
	if (absZ>40.0 && absZ<47.0) inSvxHybridRegion = true;
	if (absZ>15.0 && absZ<15.3) inSvxBulkheadRegion = true;
	if (absZ>45.3 && absZ<45.6) inSvxBulkheadRegion = true;
      }
      bool inLayer00HybridRegion = false;
      if (iLayer>0 && iLayer<3) {
	if (absZ>47.0 && absZ<51.0) inLayer00HybridRegion = true;
      }
      if (iLayer==3) inLayer00HybridRegion = true;
      bool inISLHybridRegion = false;
      if (iLayer>21 && iLayer<25) {
	if (absZ>10.0 && absZ<18.0) inISLHybridRegion = true;
	if (absZ>60.0 && absZ<68.0) inISLHybridRegion = true;
      }
      if (iLayer>24 && iLayer<28) {
	if (absZ>20.0 && absZ<30.0) inISLHybridRegion = true;
      }
      if (iLayer>27 && iLayer<31) {
	if (absZ>36.0 && absZ<47.0) inISLHybridRegion = true;
      }

      if (inISLHybridRegion || inLayer00HybridRegion || inSvxHybridRegion ) {
	lightDeDx = BerylliumOxideDeDx;
	lightX0 = BerylliumOxideX0;
	float flat = ran->Uniform();
	if (flat<0.5) {
	  lightDeDx = GlassDeDx;
	  lightX0 = GlassX0;
	}
	heavyDeDx = AuDeDx;
	heavyX0 = AuX0;
	inSiliconSensorRegion = false;
      }

      if (inSiliconSensorRegion) { // silicon sensors
	lightDeDx = SiliconDeDx;
	lightX0 = SiliconX0;
	heavyDeDx = AuDeDx;
	heavyX0 = AuX0;
      }

      double determinantAlCu = lightDeDx/heavyX0 - heavyDeDx/lightX0;
      //      double heavyX0Inv = 1.0 / heavyX0;
      double lightX0Inv = 1.0 / lightX0;
      //      double a11 = heavyX0Inv / determinantAlCu;
      //      double a12 = -heavyDeDx / determinantAlCu;
      double a21 = -lightX0Inv / determinantAlCu;
      double a22 = lightDeDx / determinantAlCu;

      // let light material thickness be xlight and heavy material thickness be xheavy, both in cm
      // xlight * lightDeDx + xheavy * heavyDeDx = dE
      // xlight / lightX0 + xheavy / heavyX0 = x0
      // solve for xlight and xheavy
      //      double xlight = a11 * dE + a12 * x0;
      double xheavy = a21 * dE + a22 * x0;
      double fracheavy = xheavy / (heavyX0*x0);

      //      if ((fracheavy>1.0 || fracheavy<0.0) && localr<39.0 && localr>1.3) std::cout << "x0 = " << 100.0*x0 << " %, dE = " << dE << " MeV, (radius,Z) = (" << localr << ", " << localZ << ") cm, xAl = " << xAl * 10.0 << " mm, xCu = " << xCu*10.0 << " mm " <<  " copper fraction = " << fracCu << " Silimap X0 = " << localdr/x0 << " cm" << std::endl;

      //            if (fracheavy>1.0 || fracheavy<0.0) std::cout << "x0 = " << 100.0*x0 << " %, dE = " << dE << " MeV, xlight = " << xlight * 10.0 << " mm, xheavy = " << xheavy*10.0 << " mm " <<  " heavy fraction = " << fracheavy*100.0 << " %" << std::endl;

      if (fracheavy>1.0) {fracheavy = 1.0; heavyX0 = AuX0;}
      if (fracheavy<0.0) {fracheavy = 0.0; lightX0 = BerylliumX0;}

      // Migdal factor is a function of LPM energy, which is proportional to material X0 
      double E_lpm = ElpmOverX0;  // E_LPM / X0
      double rnd = ran->Uniform();
      /* Based on following paper, lowZ materials have more suppression than LPM according to SLAC data; AVK 1 January 2011

      Bremsstrahlung suppression due to the LPM and dielectric effects in a variety of materials.
      By SLAC-E-146 Collaboration (P.L. Anthony et al.). SLAC-PUB-7413, LBL-40054, LBNL-40054, Feb 1997. 52pp.
				       Published in Phys.Rev.D56:1373-1390,1997.
				       e-Print: hep-ex/9703016 
      */
      const double BeExtraSuppressionSLAC = 2.0;
      const double CuExtraSuppressionSLAC = 1.2;
      if (rnd>fracheavy) E_lpm *= lightX0 / BeExtraSuppressionSLAC; 
      else E_lpm *= heavyX0 / CuExtraSuppressionSLAC ; 

      // special cases
      if (inSvxBulkheadRegion) E_lpm = ElpmOverX0 * BerylliumX0/BeExtraSuppressionSLAC; // SVX bulkheads
      if (iLayer==0) E_lpm = ElpmOverX0 * BerylliumX0/BeExtraSuppressionSLAC; // beampipe
      if (iLayer==31) E_lpm = ElpmOverX0* CarbonX0/BeExtraSuppressionSLAC; // COT inner wall

      return E_lpm;
}

bool CotSim::suppressBrem(double ygamma, double energy, double x0, double localr, double localdr, double dedxconst, double dedxIO, double localZ, int iLayer) {

  double rnd = 0.0;
  bool suppress = false;

    if (ygamma>0.01 && applyEEDLcorrection) {
      // AVK, CH: add reweighting of DukeSim spectrum to EEDL according to Tom Riddick talk of 12 January, 2011
      double log10y = log10(ygamma);
      double suppressionFactor = 0.01 * (log10y + 2.0); // 1% suppression above y=0.01 upto y=0.1
      if (log10y > -1.0) suppressionFactor = 0.01;
      //      suppressionFactor -= 0.03*( (1.0 + ygamma)/(1.0 + 10.0*ygamma*ygamma*ygamma) - 1.0); 
      rnd = ran->Uniform();
      suppress = (rnd < suppressionFactor);
    }

    // suppress low y (Migdal suppression and coherent Compton scattering) if thick enough layer
    if (ygamma < yRangeLPM && ygamma>0.0 && x0>-0.0012) {

      // compute log factor in Bethe Bloch formula at minimum-ionizing
      const double betaGammaMin = 3.5; // beta.gamma value at minimum of BetheBloch
      const double betaGammaMin2 = betaGammaMin*betaGammaMin;
      const double electronMass = 0.511 ; // in MeV
      const double Tmax = 2.0 * electronMass * betaGammaMin2 * 1000000.0; // maximum energy transfer in eV
      const double beta2Min = betaGammaMin2 / (betaGammaMin2 + 1.0);
      const double density = 6.0 ; // assume average of Aluminum and Copper densities in g/cc
      const double ZbyA = 0.5; // usually close to 1/2
      double plasma = 28.816 * sqrt (density * ZbyA) ;  // plasma energy in eV
      double delta_by_2_fixed =  log (plasma/dedxIO) - 0.5 ;
      double delta_by_2 = delta_by_2_fixed + log(betaGammaMin) ;
      const double logFactorFixed = log(Tmax) - beta2Min;
      double logFactor = logFactorFixed - log(dedxIO) - delta_by_2;

      double dE = logFactor * dedxconst * 1000.0 * localdr / beta2Min ; // minimum-ionization energy loss in MeV of given layer
      //      if (x0>0.07) std::cout << " logFactor in CotSim = " << logFactorFixed << " dE = " << dE << " localdr = " << localdr << std::endl;

      double E_lpm = ELPM(x0, dE, localr, iLayer, localZ);
      //      E_lpm /= 2.0; // AVK testing 
      double migdal = ygamma*E_lpm / ((1.0-ygamma)*energy);
      double scale = 1.0;
      if (migdal < 1.0) {
        // suppression applies
        scale *= sqrt(migdal);
      }
      else if (migdal < 3.0) {
        // some LPM suppression applies
        scale *= 0.8;
      }

      //      if (E_lpm<5000000000.0) std::cout << "x0 = " << 100.0*x0 << " %, dE = " << dE << " MeV, (radius,Z) = (" << localr << ", " << localZ << ") cm, E_lpm = "  << E_lpm/1000.0 << " TeV, migdal = " << migdal << std::endl;

      // coherent Compton scattering
      const double kplasma = 0.0024; // plasma energy = 2.4 MeV
      scale *= ygamma*ygamma/(ygamma*ygamma + kplasma/energy*kplasma/energy);

      rnd = ran->Uniform();
      suppress = (rnd > scale);

    }

    // suppress high y (incomplete screening), if EEDL suppression has not occurred already
    else if (ygamma > 0.8 && !suppress) {

      const float mec2 = 0.0005109989; // electron mass in GeV

      //correction to nuclear field calculation
      float gamma = 100.*mec2*ygamma/(energy*siliZthird*(1.-ygamma));

      float phi1 = 20.863 - 2*log(1+(0.55846*gamma*0.55846*gamma))-
        4*(1-0.6*exp(-0.9*gamma)-0.4*exp(-1.5*gamma));
      float phi1mphi2 = (2./3.)/(1.+6.5*gamma+6.*gamma*gamma);

      //correction to electron field calculation
      float epsilon = gamma/siliZthird;
      float psi1 = 28.340 - 2*log(1.+(3.621*epsilon*3.621*epsilon))-
        4*(1.-0.7*exp(-8.*epsilon)-0.3*exp(-29.2*epsilon));
      float psi1mpsi2 = (2./3.)/(1.+40.*epsilon+400.*epsilon*epsilon);

      float sigmacor = (4./(3.*ygamma)-4./3.+ygamma)*
        (siliZ2*(phi1/4.-1./3.*log(siliZ)-fZ)+
         siliZ*(psi1/4.-2./3.*log(siliZ)))
        + 1./6.*(1./ygamma-1.)*(siliZ2*phi1mphi2 + siliZ*psi1mpsi2);
      float sigmadef = (4./(3.*ygamma)-4./3.+ygamma)*
        (siliZ2*(log(184.15/siliZthird)-fZ)+
         siliZ*log(1194./(siliZthird*siliZthird)))
        + 1./9.*(1./ygamma-1.)*(siliZ2 + siliZ);

      rnd = ran->Uniform();
      suppress = (rnd > sigmacor / sigmadef); // scale down cross section in this region
    }
    //    std::cout << suppress << std::endl;
    return suppress;
}










