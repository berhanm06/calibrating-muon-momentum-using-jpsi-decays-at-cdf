const double PI = 3.14159;
#include <cmath>
#include <iostream>
#include <iomanip>

#include "SpacePoint.hh"
#include "TMatrix.h"
//#include "Layer.h"
#include "Helix.hh"
//#include "Hit.h"
#include "TRandom.h" 
#include "TMath.h"
#include "Math/SpecFuncMathCore.h"
#include <TVector3.h>

double fastasin(double x)
{
  //	const static int polydegree = 2;
  //	const static int increments = 99;
  //	const static double maxapprox = 0.99;
	
	//The array of coefficients for the taylor polynomials
	// Currently 99 points, equally spaced from 0.005 to 0.985 including endpoints
	// The polnomials are to 2nd order, constant coefficient first
	const static double coeffs[99][3] = 
	{
		{2.0834700000000001e-08, 0.99998699999999996, 0.0025000937529300001},
		{5.6284200000000003e-07, 0.99988699999999997, 0.0075025319621000001},
		{2.6085699999999999e-06, 0.99968699999999999, 0.012511727912}       ,
		{7.1695099999999996e-06, 0.999386, 0.017532200000000001}            ,
		{1.52708e-05, 0.99898299999999995, 0.022568517154799999}            ,
		{2.79567e-05, 0.99847699999999995, 0.027625254750000001}            ,
		{4.6296299999999999e-05, 0.99786699999999995, 0.032707061909899998} ,
		{7.1389400000000005e-05, 0.99715200000000004, 0.037818600000000001} ,
		{0.000104373, 0.99632799999999999, 0.042964788837700003}            ,
		{0.00014642499999999999, 0.99539500000000003, 0.048150362610199997} ,
		{0.00019877600000000001, 0.99434900000000004, 0.053380299999999999} ,
		{0.000262711, 0.99318700000000004, 0.058659808055799997}            ,
		{0.00033958000000000003, 0.99190699999999998, 0.063993984848099997} ,
		{0.00043080100000000002, 0.99050400000000005, 0.069388231593599997} ,
		{0.00053787500000000005, 0.98897500000000005, 0.074848100000000001} ,
		{0.00066239000000000001, 0.98731599999999997, 0.080379196912599996} ,
		{0.00080603100000000002, 0.98552099999999998, 0.085987504914999999} ,
		{0.00097059000000000002, 0.98358599999999996, 0.091679099999999999} ,
		{0.0011579800000000001, 0.98150400000000004, 0.0974603112716}       ,
		{0.0013702300000000001, 0.979271, 0.103337734752}                   ,
		{0.00160954, 0.97687800000000002, 0.109318}                         ,
		{0.00187823, 0.97431999999999996, 0.115408969249}                   ,
		{0.0021788200000000001, 0.97158800000000001, 0.121617433894}        ,
		{0.0025139899999999998, 0.96867400000000004, 0.12795100000000001}   ,
		{0.0028866500000000002, 0.96557000000000004, 0.13441930144399999}   ,
		{0.0032999000000000001, 0.96226400000000001, 0.141029571682}        ,
		{0.00375713, 0.95874800000000004, 0.14779137217499999}              ,
		{0.0042619399999999997, 0.955009, 0.15471428377099999}              ,
		{0.0048182600000000004, 0.95103599999999999, 0.16180800000000001}   ,
		{0.0054303299999999997, 0.94681599999999999, 0.16908445896999999}   ,
		{0.0061027199999999998, 0.942334, 0.17655371864800001}              ,
		{0.0068404099999999999, 0.93757500000000005, 0.184228184218}        ,
		{0.00764878, 0.93252400000000002, 0.192120579815}                   ,
		{0.0085336600000000002, 0.92716200000000004, 0.20024443012900001}   ,
		{0.0095014100000000001, 0.92147000000000001, 0.20861399999999999}   ,
		{0.0105589, 0.91542800000000002, 0.21724499999999999}               ,
		{0.011713700000000001, 0.90901299999999996, 0.22615349501199999}    ,
		{0.0129739, 0.90220199999999995, 0.23535704289600001}               ,
		{0.0143485, 0.89496799999999999, 0.24487440857100001}               ,
		{0.015847199999999999, 0.88728399999999996, 0.25472567782400002}    ,
		{0.017480599999999999, 0.87911799999999996, 0.26493241150300001}    ,
		{0.0192604, 0.87043700000000002, 0.27551799999999999}               ,
		{0.021199200000000001, 0.86120600000000003, 0.28650675830099998}    ,
		{0.023311100000000001, 0.85138400000000003, 0.29792622789700002}    ,
		{0.0256113, 0.84092999999999996, 0.30980524778700003}               ,
		{0.028116700000000001, 0.82979599999999998, 0.32217523768799999}    ,
		{0.0308458, 0.81793199999999999, 0.335070232616}                    ,
		{0.033819000000000002, 0.80528100000000002, 0.34852699999999998}    ,
		{0.037058800000000003, 0.79178400000000004, 0.36258615661400001}    ,
		{0.040590099999999997, 0.77737199999999995, 0.37729091447399998}    ,
		{0.044440399999999998, 0.76197199999999998, 0.39268908876600001}    ,
		{0.048640099999999999, 0.74550499999999997, 0.40883274816999998}    ,
		{0.053223300000000001, 0.72787900000000005, 0.42577889229900001}    ,
		{0.058227300000000003, 0.70899800000000002, 0.44359004102299998}    ,
		{0.063694399999999998, 0.68875200000000003, 0.46233490849600001}    ,
		{0.069671200000000003, 0.66701999999999995, 0.48208917627800002}    ,
		{0.076210100000000003, 0.64366999999999996, 0.50293600000000005}    ,
		{0.083369799999999994, 0.61855000000000004, 0.52496900000000002}    ,
		{0.0912163, 0.59149600000000002, 0.54828936933100003}               ,
		{0.099823800000000004, 0.56232199999999999, 0.57301158716800005}    ,
		{0.109276, 0.53081800000000001, 0.59926260859500002}                ,
		{0.119668, 0.49675000000000002, 0.62718438306500002}                ,
		{0.131106, 0.45985500000000001, 0.65693601561100001}                ,
		{0.14371500000000001, 0.41983399999999998, 0.68869637562800001}     ,
		{0.15763199999999999, 0.37634699999999999, 0.72266718718800005}     ,
		{0.17301800000000001, 0.32901000000000002, 0.75907670641400005}     ,
		{0.190056, 0.27738400000000002, 0.79818411842699999}                ,
		{0.20895900000000001, 0.22096399999999999, 0.84028482132899995}     ,
		{0.22997100000000001, 0.15917000000000001, 0.885716810227}          ,
		{0.25337799999999999, 0.091334600000000002, 0.93486800000000003}    ,
		{0.27950999999999998, 0.0166801, 0.98818799999999996}               ,
		{0.308757, -0.065698099999999995, 1.0461948300499999}               ,
		{0.34157900000000002, -0.15686, 1.1094949275699999}                 ,
		{0.37851899999999999, -0.258052, 1.1787977923299999}                ,
		{0.42022399999999999, -0.370755, 1.2549397031}                      ,
		{0.46747, -0.496728, 1.3389123522999999}                            ,
		{0.52119199999999999, -0.63808399999999998, 1.4318996452699999}     ,
		{0.58252899999999996, -0.79737899999999995, 1.53532525421}          ,
		{0.65287099999999998, -0.97772000000000003, 1.6509147226600001}     ,
		{0.73394000000000004, -1.18293, 1.7807775094}                       ,
		{0.82787900000000003, -1.41774, 1.9275167392000001}                 ,
		{0.937388, -1.6880900000000001, 2.0943800000000001}                 ,
		{1.0659099999999999, -2.0015000000000001, 2.28545}                  ,
		{1.21787, -2.3676200000000001, 2.50597}                             ,
		{1.3990800000000001, -2.7989999999999999, 2.7627056145200002}       ,
		{1.61724, -3.31223, 3.0645608193}                                   ,
		{1.88279, -3.9296700000000002, 3.4234753474100001}                  ,
		{2.2101199999999999, -4.68201, 3.8557700868899998}                  ,
		{2.61957, -5.6123900000000004, 4.3842921174000002}                  ,
		{3.1406999999999998, -6.7831999999999999, 5.0419120955299999}       ,
		{3.8178299999999998, -8.2875599999999991, 5.8774738506500004}       ,
		{4.7200499999999996, -10.2699, 6.9664182064600002}                  ,
		{5.9603000000000002, -12.965400000000001, 8.4308961778399993}       ,
		{7.7343299999999999, -16.779199999999999, 10.480696049800001}       ,
		{10.408200000000001, -22.466100000000001, 13.5045}                  ,
		{14.7393, -31.580200000000001, 18.299299999999999}                  ,
		{22.537600000000001, -47.817599999999999, 26.751702068699998}       ,
		{39.198799999999999, -82.145700000000005, 44.433851277099997}       ,
		{88.692899999999995, -183.04499999999999, 95.858047688100001}       };
		
	bool isneg = (x < 0.0);
	double y = fabs(x);

	//approximations are not good in this region. handles out of domain too
	if (y >= 0.99)
		return asin(x); //return asin(x) not asin(y) to preserve sign

	int bin = int(floor(y*100.0));
	//std::cout << x << " " << y << " " << y*100 << " " << bin << std::endl;
	
	double result = coeffs[bin][0] + coeffs[bin][1] * y + coeffs[bin][2] * y *y;
	
	if (isneg)
		return (-1.0)*result;
	else
		return result;
}

double myasin(double x)
{
  return asin(x);
  //  return fastasin(x);
}

            // **********************************//
Helix::Helix():cov(NULL),rCov(0) {

  ran = gRandom; // RS, AVK, 7 feb 2008, make ROOT's gRandom generator the default

  // define leakage distributions
  highEtElectronLeakage = new TF1("highEtElectronLeakage","x * exp(-x/0.00955) + 0.000011",0.0,0.15);
  highEtElectronLeakage->SetNpx(10000);
  highEtPhotonLeakage = new TF1("highEtPhotonLeakage","x * exp(-x/0.0147) + 0.00017",0.0,0.15);
  highEtPhotonLeakage->SetNpx(10000);

  GeantElectronLeakage = new TF1("GeantElectronLeakage","x*x*x*x*x*exp(-x)",0.0,15.0);
  GeantElectronLeakage->SetNpx(10000);

  conversionSpectrum = new TF1("conversionSpectrum","1.0 - 4.0*x/3.0 + 4.0*x*x/3.0",0.0001,0.9999);
  conversionSpectrum->SetNpx(20000);

  PearsonLargeKurtosis = new TF1("PearsonLargeKurtosis","pow(8.0+x*x,-5.5)",-50,50.0); // power = -m, additive constant to x^2 = 2m-3  
  PearsonLargeKurtosis->SetNpx(10000);

}

            // **********************************//
void Helix::InitializeClus() {
  EClus = 0.0000001; ZClus = 0.0; PhiClus = 0.0;
  eradadd = 0.0;
  conversionPt[0] = -0.1;   conversionPt[1] = -0.1;
  conversionQ[0] = 1;   conversionQ[1] = 1;
  conversionR = -1;
  conversionElectronPx = 0.000001; conversionElectronPy = 0.000001; 
  conversionElectronPt =
      sqrt (conversionElectronPx*conversionElectronPx + conversionElectronPy*conversionElectronPy);
  deltaUparConversionElectron = 0.000001;
  LocationPhoton = -1;
  photonForRecoilPx = 0.0;
  photonForRecoilPy = 0.0;
  isTrident = false;

  return;
}

            // **********************************//

bool Helix::inCrack(double phiAtCal, double zAtCal) {
                                                              
  bool incrack = false;
                               
  if ( fabs( CesX ( phiAtCal ) ) > 23.1) incrack = true;
  if (fabs(zAtCal) < 5.0) incrack = true; // was 4.2 cm, but Chris' plot of data shows bigger central crack
  if (zEdgeAtCal(zAtCal) != 0) incrack = true;
  if (incrack && debugPrintHelix) std::cout << " photon in crack " << std::endl;
                                                              
  return incrack;
}

            // **********************************//

double Helix::gainVsCesX(double cesx) {
  // gain variation in tower vs ces X position

  double gain = 0.0;
  double fracCesX = 0.0;

  if (fabs(cesx)<21.0) {
    fracCesX = cesx/21.0;
    gain += 0.0975 * fracCesX*fracCesX;
  }

  //  gain = 0.0; // testing 
  return gain;
}

            // **********************************//

double Helix::eScaleVsCesX(double cesx) {
  // residual energy scale variation in tower vs ces X position

  double gain = 1.0;
  double fracCesX = 0.0;

  if (fabs(cesx)<18.0) {
    const double maxCorrCesX = 0.0001 ; // correct for residual e/p dependence vs CesX
    fracCesX = cesx/18.0;
    double corrCesX = fracCesX*fracCesX;
    corrCesX *= corrCesX; // 4th power
    corrCesX -= 0.2; // force the average correction to zero 
    gain += maxCorrCesX * corrCesX; 
  }

  gain = 1.0; // removed AVK/CH 2 July 2017, added as a data correction instead
  return gain;
}

            // **********************************//

double Helix::CoilEtLoss(const double etIncoming, const double eIncoming, const bool isPhoton, const double zatcal) {
  double etloss, logE, eloss;
  double elossTower4, elossTower7, elossTower10;

  etloss = 0.0;
  if (etIncoming<0.0001) return etloss;
  if (eIncoming<0.0001) return etloss;

  const double tower4CosecTheta = 1.16;
  const double tower7CosecTheta = 1.4;
  const double tower10CosecTheta = 1.821;
  double myCosecTheta = eIncoming/etIncoming;

  if (etIncoming>0.001) {
    logE = log10(eIncoming);
  }
  else {
    logE = -3.0;
  }

  if (isPhoton) {
    //    etloss = 0.0332 + 0.0153 * logEt; // from CDFSim by Chris Hays, reference is 200/pb PRD
    elossTower4 = 0.07256 + 0.04559 * logE + 0.002561 * logE * logE - 0.001373 * logE * logE * logE; // latest from GEANT AVK 30 May 2010
    elossTower7 = 0.11210 + 0.08030 * logE + 0.015580 * logE * logE + 0.006291 * logE * logE * logE; // latest from GEANT AVK 28 June 201
    elossTower10 = 0.1818 + 0.17010 * logE + 0.051440 * logE * logE + 0.010560 * logE * logE * logE; // latest from GEANT AVK 18 July 2010

    eloss = elossTower4;
    if (myCosecTheta<=tower4CosecTheta) eloss = elossTower4;
    else if (myCosecTheta<=tower7CosecTheta) eloss = elossTower4 + (myCosecTheta-tower4CosecTheta) * 
	   (elossTower7-elossTower4) / (tower7CosecTheta-tower4CosecTheta);
    else if (myCosecTheta<=tower10CosecTheta) eloss = elossTower7 + (myCosecTheta-tower7CosecTheta) * 
	   (elossTower10-elossTower7) / (tower10CosecTheta-tower7CosecTheta);

    etloss = eloss * etIncoming / eIncoming;
    if (etIncoming<0.030) etloss = etIncoming/2.0; // AVK 11July2010, simple Coil Et loss at low Et
    if (etloss<0.001) etloss = 0.001;
    /*
    double flat = ran->Uniform();
    if (flat < 0.5) etloss = 0.0;
    else etloss *= 2.0; 
    etloss *= expRandom();
    */
  }
  else {
    //    etloss = 0.0885 + 0.0165 * logE + 0.0160 * logE * logE; // from CDFSim by Chris Hays, reference is 200/pb PRD
    elossTower4 = 0.1401 + 0.09173 * logE + 0.02225 * logE * logE + 0.006236 * logE * logE * logE; // latest from GEANT AVK 30 May 2010
    elossTower7 = 0.1990 + 0.16560 * logE + 0.04743 * logE * logE + 0.007623 * logE * logE * logE; // latest from GEANT AVK 28 June 2010
    elossTower10 = 0.2952 + 0.3034 * logE + 0.1149 * logE * logE + 0.0278 * logE * logE * logE; // latest from GEANT AVK 18 July 2010

    if (myCosecTheta<=tower4CosecTheta) eloss = elossTower4;
    else if (myCosecTheta<=tower7CosecTheta) eloss = elossTower4 + (myCosecTheta-tower4CosecTheta) * 
	   (elossTower7-elossTower4) / (tower7CosecTheta-tower4CosecTheta);
    else                                  eloss = elossTower7 + (myCosecTheta-tower7CosecTheta) * 
	   (elossTower10-elossTower7) / (tower10CosecTheta-tower7CosecTheta);

    etloss = eloss * etIncoming / eIncoming;
    if (etIncoming<0.030) etloss = etIncoming; // AVK 11July2010, simple Coil Et loss at low Et
    if (etloss<0.001) etloss = 0.001; 
    //    etloss *= 0.5 * ( 1.0 + expRandom() ); AVK removed 7 August 2017
  }
 
  // add energy loss in acrylic and blackened scintillator, starting tower 3,  AVK 5 August 2010
  if (fabs(zatcal)>72.0) {
    // evaluate shower profile at depth of acrylic, after 3 lead sheets
    double x0Traversed = 2.86 * eIncoming/etIncoming;
    if (myCosecTheta>tower10CosecTheta) x0Traversed = 2.86 * tower4CosecTheta; // AVK 23 August 2016 add protection 
    const double b = 0.5;
    double bt = b * x0Traversed;
    const double leadCriticalEnergy = 0.0073;
    double y = eIncoming / leadCriticalEnergy;
    if (y<2.0) y = 2.0;
    double Cj = -0.5;
    if (isPhoton) Cj += 0.62;
    double showerMax = log(y)+Cj;
    if (showerMax<1.0) showerMax = 1.0;
    double aMinusOne = showerMax * b;
    double showerProfile = eIncoming * b * pow(bt,aMinusOne) * exp (-bt) / TMath::Gamma(aMinusOne+1.0); // dE/dt

    double acrylicElossPerLayer = 0.6 * 0.12 * showerProfile * 1.6; 
// scintillator sees 12% of energy loss in a layer of 0.6 x0, and acrylic+blackScintillator is 8/5 thicker than scintillator

    double numLayers = 3.0 * fabs(zatcal) / 200.0;
    if (numLayers>3.5) numLayers = 3.5; // AVK 23 August 2016 add protection
    double acrylicEtLoss = acrylicElossPerLayer * numLayers;
    //    std::cout << zatcal << " energy=" << eIncoming << " etloss=" << acrylicEtLoss << std::endl; 
    etloss += acrylicEtLoss; 
  }

  if (etloss > (etIncoming-0.001) ) etloss = etIncoming - 0.001;

  if (etloss < 0.0) etloss = 0.0;

  return etloss;
}

            // **********************************//

double Helix::ConversionCoilEtLoss(const double etIncoming, const double eIncoming, const double zatcal) {
  // radiate photons from conversion electron, and compute coil Et loss for radiated photons
  // AVK 10July2010

  double etloss = 0.0;
  if (etIncoming<0.0001) return etloss;
  if (eIncoming<0.0001) return etloss;

  const double totalX0 = 0.2; // assume total radiation length in tracker is totalX0
  const double ConversionElectronX0 = totalX0/4.0;
  const double nBremsCor = 11.67;

  double npho = nBremsCor*ConversionElectronX0*eIncoming/etIncoming;
  int intNpho = ran->Poisson(npho);

  const double yMin = 0.0001;
  const double Norm = log(yMin);

  double eIncomingLocal = eIncoming;
  double etIncomingLocal = etIncoming;

  for (int i = 0; i < intNpho; i++) {
    //for each radiated photon, generated following 1/y spectrum

    double flat = ran->Uniform();
    double ygamma = exp(flat*Norm);
    double egamma = eIncomingLocal * ygamma;
    double etgamma = etIncomingLocal * ygamma;
    eIncomingLocal -= egamma;
    etIncomingLocal -= etgamma;
    double thisEtLoss = CoilEtLoss(etgamma,egamma,true,zatcal); // account for  coil energy loss of radiated photon
    etloss += thisEtLoss;
    //    if (egamma<1.4*etgamma && fabs(zatcal)<200.0) std::cout << npho << " intNpho=" << intNpho << " iPhoton=" << i << " ygamma=" << ygamma << " egamma=" << egamma << " thisEtLoss=" << thisEtLoss << " etloss=" << etloss << std::endl;
  }

  if (etloss > (etIncoming-0.0001) ) etloss = etIncoming - 0.0001;
  if (etloss < 0.0) etloss = 0.0;

  return etloss;
}

            // **********************************//
double Helix::getOrigPhotondRFSR() {

  double angle = getOrigx()*getOrigPhotonx() + getOrigy()*getOrigPhotony() + getOrigz()*getOrigPhotonz();
  angle = acos ( angle );

  return angle;
}

            // **********************************//
double Helix::expRandom() {

  double expran = - log (ran->Uniform());

  return expran;
}

            // **********************************//
double Helix::logNormalRandom() {
  // AVK
  // return a logNormal variate with mean=0, rms=1, and a hardcoded skewness
  // for small sigmaGaus, skewness = 3.sigmaGaus
  const double sigmaGaus = 0.03;

  double x = ran->Gaus(0.0,sigmaGaus);
  double y = exp(x); // log Normal

  const double varGaus = sigmaGaus*sigmaGaus;
  const double z = exp(varGaus);
  const double meanLogNormal = sqrt(z);
  y -= meanLogNormal; // make the mean = zero
  const double sigmaLogNormal = sqrt ( (z-1.0)*z );
  y /= sigmaLogNormal; // make sigma = 1
  
  //  const double skewness = (z+2.0) * sqrt(z-1.0);

  return -y;
}

// **********************************//
double Helix::ShowerTail(const double Eincident, const double X0Coil, const double X0Traversed, const bool isPhoton) {
  // integrates the EM shower profile from calorimeter thickness of X0Traversed to infinity to
  // return the longitudinal leakage of energy expected
  // excludes also the energy deposited in the coil
  // energy units are arbitrary
  // dE/dX is given by Gamma Distribution from http://arxiv.org/pdf/hep-ex/0001020v1
  // AVK 30 September 09

  const bool cdfSimHacks = false;
  const bool kotwalHacks = true;

  /*
  const double b = 0.35;
  //  const double showerMax = 6.6; // 6.6 for 100 GeV, 6.1 for 30 GeV, if b = 0.5
  const double showerMax = 4.42; // 5.4 for 100 GeV, 6.1 for 30 GeV, if b = 0.35
  const double aMinusOne = showerMax * b;
  */
  // CEM materials are lead 1/8 inch and polystyrene scintillator 5 mm
  const double leadThickness = 0.3175; // cm
  const double polystyreneThickness = 0.5; // cm
  const double leadVolumeDensity = 11.4; // g/cc
  const double polystyreneVolumeDensity = 1.032; // g/cc from CDFSim, 1.06 from tables
  const double totalAreaDensity = leadThickness * leadVolumeDensity + polystyreneThickness * polystyreneVolumeDensity;
  const double leadWeight = leadThickness * leadVolumeDensity / totalAreaDensity;
  const double polystyreneWeight = 1.0 - leadWeight;

  const double leadX0 = 0.5612 * leadVolumeDensity; // cm * g/cc = g/cm2
  const double polystyreneX0 = 42.4 * polystyreneVolumeDensity; // cm * g/cc = g/cm2 from CDFSim, 41.31 from tables
  const double X0eff = 1.0 / (leadWeight/leadX0 + polystyreneWeight/polystyreneX0);
  const double totalThickness = leadThickness + polystyreneThickness; 
  const double averageDensity = totalAreaDensity / totalThickness;
  const double X0eff_cm = X0eff / averageDensity;
  
  //  const double leadEcritical = 7.3; // MeV
  //  const double polystyreneEcritical = 91.88; // MeV
  //  const double EcriticalEff = X0eff * (leadWeight * leadEcritical / leadX0 + polystyreneWeight * polystyreneEcritical / polystyreneX0);
  const double EcriticalEff = 9.48; // in MeV.  AVK calculated EcriticalEff = 9.07 MeV in previous line, CDFSim uses 9.48 MeV
  const double Zeff = leadWeight * 82.0 + polystyreneWeight * 6.0;

  double y = 1000.0 * Eincident / EcriticalEff; // Eincident is in GeV
  double lny = log(y);
  if (lny<1.0) lny = 1.0; // for protection against nan
  double FS = X0eff_cm / totalThickness ; // sampling frequency
  const double eHat = 1.0 / (1.0 + 0.007 * (82.0 - 6.0) );

  // fixed showers
  //  double Thom = lny - 0.858;
  //  double alphahom = 0.21 + (0.492 + 2.38/Zeff ) * lny;
  //  double showerMax = Thom - 0.59/FS - 0.53 * (1.0-eHat); 
  //  double a = alphahom - 0.444/FS;
  //  double b = (a - 1.0) / showerMax;

  // fluctuated showers
  double lnThom = log(std::max(lny - 0.812,1.0));
  double lnalphahom = log( 0.81 + (0.458 + 2.26/Zeff ) * lny );

  if (cdfSimHacks) FS = 1.0/0.889;

  //  std::cout << " EcriticalEff = " << EcriticalEff << " X0eff_cm = " << X0eff_cm << " 1-eHat = " << 1.0-eHat << " FS = " << FS << " Zeff = " << Zeff << std::endl;
  //  std::cout << " leadweight = " << leadWeight << std::endl;

  double lnTsam = log ( std::max(exp (lnThom) - 0.55/FS - 0.69 * (1.0-eHat), 0.5) );
  double lnalphasam = log ( std::max(exp (lnalphahom) - 0.476/FS, 1.1) );
  double sigmalnTsam = std::min(0.5, 1.0/(-2.5 + std::max(3.0,1.25*lny) ) ); // cdfsim has 1.29, grindhammer has 1.25 
  double sigmalnalphasam = std::min(0.5, 1.0/(-0.82 + std::max(1.0,0.79*lny) ) );
  double rho = 0.784 - 0.023 * lny;
  if (rho>0.99) rho = 0.99;
  if (rho<-0.99) rho = -0.99;

  if (cdfSimHacks) {
    // CDFSim mystery fudges
    lnTsam *= 0.796;
    lnalphasam *= 0.65;
    sigmalnTsam *= 0.4;
    sigmalnalphasam *= 0.3;
  }
   
  if (kotwalHacks) {
  // lead hacks - Grindhammer fits overestimate sigmas for lead
    sigmalnTsam *= 0.8;
    sigmalnalphasam *= 0.85;
    rho *= 0.9;

    // coil hacks - adding coil as additional radiation length to Grindhammer overestimates RMS
    // CDFSim agrees with Grindhammer on CEM alone (same GFLASH), however adding coil with
    // GEANT in CDFSim gives 10% smaller RMS than adding coil as additional radiation length to Grindhammer
    // only for electrons, photons look OK
    if (!isPhoton) {
      sigmalnTsam *= 0.9;
      sigmalnalphasam *= 0.9;
      rho *= 0.9;
    }
  }

  // generate correlated parameters
  double posCor = sqrt(0.5*(1.0+rho)) * ran->Gaus(0.0,1.0);
  double negCor = sqrt(0.5*(1.0-rho)) * ran->Gaus(0.0,1.0);
  double lnT = lnTsam +  sigmalnTsam * (posCor + negCor);
  double lnAlpha = lnalphasam + sigmalnalphasam * (posCor - negCor);
  double showerMax = std::max(exp(lnT), 0.5);
  double alpha = std::max(exp(lnAlpha), 1.1);
  double b = (alpha - 1.0) / showerMax;
  if (isPhoton) {
    double photonShift = 0.62 * expRandom();
    alpha += b * photonShift;
    showerMax += photonShift;
  }

  //  if (!isPhoton) std::cout << " showerMax = " << showerMax << " alpha = " << alpha << " b = " << b << " FS = " << FS << std::endl;

  double leakage = 1.0 - TMath::Gamma(alpha, X0Traversed*b) + 0.0 * TMath::Gamma(alpha, X0Coil*b);

  return leakage;
}

// **********************************//
double Helix::GeantShowerTail(const double Eincident, const double X0Traversed, const bool isPhoton, const int iEta) {
  // AVK 23 February 2010

  double leakage = 0.0;

  if (isPhoton) {
    // convert the photon
    double convSuppress = conversionSuppression(Eincident);
    double distanceToConversion = expRandom() * 9.0/(6.96 * convSuppress) ; // in radiation lengths
    double conversionEnergyFraction = conversionSpectrum->GetRandom();
    double electronE = conversionEnergyFraction * Eincident;
    double positronE = Eincident - electronE;
    double electronLeakage = GeantElectronShowerTail(electronE, X0Traversed-distanceToConversion);  
    double positronLeakage = GeantElectronShowerTail(positronE, X0Traversed-distanceToConversion);  
    leakage = (electronLeakage*electronE + positronLeakage*positronE)/Eincident;
  }
  else {
    leakage = GeantElectronShowerTail(Eincident, X0Traversed);
  }

  double samplingGain = ScintillatorSamplingFraction(iEta, leakage, isPhoton);
  
  //  std::cout << " Eincident = " << Eincident << " X0Traversed = " << X0Traversed << " leakage = " << leakage << std::endl;

  double detectedE = 1.0 - leakage;
  if (detectedE<0.0) detectedE = 0.001;
  
  detectedE *= samplingGain;
  leakage = 1.0 - detectedE; // redefine leakage using scaled detected energy 
  
  return leakage;
}

// **********************************//
double Helix::GeantElectronShowerTail(const double Eincident, const double X0Traversed) {
  // This is for electron beam only
  // integrates the EM shower profile from calorimeter thickness of X0Traversed to infinity to
  // return the longitudinal leakage fraction of energy expected
  // excludes also the energy deposited in the coil
  // energy units are GeV, X0Traversed in radiation lengths
  // obtained from GEANT by Chris, Ravi, Ashutosh
  // AVK 4 February 2010

  double leakage = GeantElectronLeakage->GetRandom(); // log10(leakage) distribution for 50 GeV electron on 30 layers CEM (and coil)
  leakage *= 0.07;
  leakage -= 1.8;

  // make thickness correction
  const double dThickness = 17.7/30.0; // radiation length per layer of CEM
  const double dMeandThickness = 0.075/dThickness; // change in mean per x0
  leakage -= (X0Traversed-18.89)*dMeandThickness;

  // make energy correction
  const double dMeandLogEnergy = 0.125/log10(2.0); // change in mean per factor of two in energy
  double eDep = log10(Eincident/50.0);
  leakage += eDep * dMeandLogEnergy;

  if (eDep>0.0) eDep = 0.0;
  double sigma = 0.2*sqrt(fabs(eDep));
  double mean = 0.0;
  sigma = 0.17*fabs(eDep);
  mean = 0.02*fabs(eDep);
  leakage += ran->Gaus(mean,sigma); // ad hoc correction to model low energy electrons

  if (leakage>0.0) leakage = -0.001; // leakage fraction cannot exceed original = 1 (but we have log here)
  leakage = exp(2.302585 * leakage); // exponentiate base 10 to get leakage fraction
 
  return leakage;
}

            // **********************************//

double Helix::ScintillatorSamplingFraction(const int iEta, const double leakage, const bool isPhoton) {
  // now correct for average sampling fraction increasing as leakage increases

  double samplingGain = 1.0;
  double log10Leakage = log10(leakage);

  // do tower dependent samplingGain
  double shiftLeakage = log10Leakage + 2.0;
  double absIeta = float(abs(iEta));

  if (!isPhoton) {
  double samplingGainTower0 = 1.0 + 0.00974*shiftLeakage - 0.00203*shiftLeakage*shiftLeakage + 0.00707*shiftLeakage*shiftLeakage*shiftLeakage;
  double samplingGainTower5 = 1.0 + 0.02768*shiftLeakage - 0.02820*shiftLeakage*shiftLeakage + 0.02025*shiftLeakage*shiftLeakage*shiftLeakage;
  double samplingGainTower8 = 1.0 + 0.03039*shiftLeakage - 0.02795*shiftLeakage*shiftLeakage + 0.01911*shiftLeakage*shiftLeakage*shiftLeakage;
  if (absIeta<=5) samplingGain = samplingGainTower0 + absIeta*(samplingGainTower5-samplingGainTower0)/5.0;
  else samplingGain = samplingGainTower5 + (absIeta-5.0)*(samplingGainTower8-samplingGainTower5)/3.0;
  }

  if (isPhoton) {
    double samplingGainTower0 = 1.0 + 0.01357*shiftLeakage + 0.00043*shiftLeakage*shiftLeakage + 0.00688*shiftLeakage*shiftLeakage*shiftLeakage;
    double samplingGainTower4 = 1.0 + 0.01820*shiftLeakage + 0.00000*shiftLeakage*shiftLeakage + 0.00379*shiftLeakage*shiftLeakage*shiftLeakage;
    double samplingGainTower8 = 1.0 + 0.02393*shiftLeakage + 0.00000*shiftLeakage*shiftLeakage + 0.00431*shiftLeakage*shiftLeakage*shiftLeakage;
    if (absIeta<=4) samplingGain = samplingGainTower0 + absIeta*(samplingGainTower4-samplingGainTower0)/4.0;
    else samplingGain = samplingGainTower4 + (absIeta-4.0)*(samplingGainTower8-samplingGainTower4)/4.0;
  }

  if (samplingGain<1.0) samplingGain = 1.0; //make sure its always a gain, not loss
  if (samplingGain>1.06) samplingGain = 1.06; // cap the gain

  return samplingGain;
}

            // **********************************//
double Helix::nonLinearDeltaGain(const double etIncoming, const bool isPhoton) {
            // **********************************//

  double et = etIncoming;
  if (et<0.001) et = 0.001;

  double showerMax = log(et/39.0); // electron shower Max position in radiation lengths

  if (isPhoton) {
    // convert the photon
    double convSuppress = conversionSuppression(et);
    double distanceToConversion = 9.0/(6.96 * convSuppress) ; // in radiation lengths
    double conversionEnergyFraction = conversionSpectrum->GetRandom();
    double electronE = conversionEnergyFraction * et;
    double positronE = et - electronE;
    showerMax = distanceToConversion + ( log(electronE/39.0) * electronE + log(positronE/39.0) * positronE ) /et;
  }

  double deltaGain = 0.0066 * showerMax; // was 68, varied to 66, 46, 86 
  return deltaGain;
}

double Helix::LeakageEtLoss(double etIncoming, double eIncoming, bool isPhoton, double phiAtCal, double zAtCal) {
  double etloss, logEt;

  if (etIncoming>0.001) {
    logEt = log10(etIncoming);
  }
  else {
    logEt = -3.0;
  }

  // compute fractional leakage
  if (isPhoton) {
    if (logEt<0.5) etloss = 0.0196;
    else if (logEt<2.5) etloss = 0.0216 - 0.0075 * logEt + 0.0069 * logEt * logEt;
    else etloss = -0.0156 + 0.0245 * logEt; 
  }
  else {
    if (logEt<1.0) etloss = 0.0156;
    else if (logEt<2.5) etloss = 0.0197 - 0.0107 * logEt + 0.0065 * logEt * logEt;
    else etloss = -0.0137 + 0.0189 * logEt;
  }

  // correct for non-projective (z0 <> 0) electrons leaking more or less than default, AVK 29 September 2009
  double defThickness = getTowerX0(zAtCal); // thickness of CEM in radiation lengths
  double X0Coil = 1.16 * eIncoming / etIncoming;
// number of extra scintillator(3) + acrylic(3) layers increasing (proportional to Z) to 13 at tower8
  double X0Acrylic = 0.0121 * 6.0 * fabs(zAtCal)/200.0 * eIncoming / etIncoming; 
  double X0CES = 0.07 * (eIncoming/etIncoming - 1.0); // extra CES x0 
  double X0Traversed = defThickness+X0Coil+X0Acrylic+X0CES;
  //  std::cout << X0Traversed << " " << z0Orig << " " << zAtCal << std::endl;

  if (etloss < 0.0) etloss = 0.0;

  // randomize a part of it
  if (etIncoming<10.0) { // use exponential distribution
    const float randomFraction = 0.0;
    etloss *= (randomFraction + expRandom())/(randomFraction + 1.0);
  }
  else {
    double leakageDistribution = 1;
    if (isPhoton) {
      leakageDistribution = highEtPhotonLeakage->GetRandom() / 0.0307 ;
    }
    else {
      leakageDistribution = highEtElectronLeakage->GetRandom() / 0.0197 ;
    }
    etloss  *= leakageDistribution;
  }

  //  double etLossCDFSim = etloss; // save for plotting

  // for fractional leakage use Grindhammer equations now, AVK 7 November 2009    double etLossGrindhammer = ShowerTail(eIncoming, X0Coil, X0Traversed, isPhoton);  etloss = etLossGrindhammer;
 
  // for fractional leakage use Geant model now, AVK 4 February 2010
  int ieta = iEtaAtCal(zAtCal);
  int absIeta = ieta<0 ? abs(ieta)-1 : ieta;
  double etLossGeant = GeantShowerTail(eIncoming, X0Traversed, isPhoton, absIeta);

  const bool reducedShowerFluctuations = false; // testing
  double reducedShowerFluctuationsTail = 0;
  if (reducedShowerFluctuations) {
    const int nIter = 10;
    for(int iter=0; iter<nIter; iter++){  // average to reduce fluctuations
      reducedShowerFluctuationsTail +=  GeantShowerTail(eIncoming, X0Traversed, isPhoton, absIeta);
    }
    reducedShowerFluctuationsTail /= double (nIter);
    etLossGeant = reducedShowerFluctuationsTail;
  }
  //  if (fabs(zAtCal) < 217.0 && etIncoming>30.0) std::cout << " eIncoming = " << eIncoming << " X0Traversed = " << X0Traversed << " isPhoton = " << isPhoton << " etLossGrindhammer = " << etLossGrindhammer << " etLossCDFSim = " << etLossCDFSim << std::endl;
 
  etloss = etLossGeant;

  // compute absolute leakage
  etloss *= etIncoming;

  if (etloss > (etIncoming-0.001) ) etloss = etIncoming - 0.001;

  //  std::cout << etloss << " " << etIncoming << " " << isPhoton << std::endl;

  // add non-linearity correction
  //  etloss -= 0.00030 * (etIncoming-39.0) * etIncoming;
  etloss -= nonLinearDeltaGain(etIncoming, isPhoton) * etIncoming;

    if (isPhoton) {
      // add extra photon gain due to showering deeper in calorimeter, and increasing calorimeter EM response with depth
      etloss -= 0.0 * etIncoming; // 0.001 changes lo-hi Z mass by 10 MeV and hi-hi Z mass by 20 MeV
    }

  // loss of gain vs cesX
  etloss += gainVsCesX(CesX(phiAtCal)) * etIncoming;

  if (etloss < 0.0) etloss = 0.0;

  return etloss;
}

            // **********************************//
double Helix::MoveConversionPhiAtCal(double r1, double phi1, double tanalpha, double pt, int q) {
  // moves a conversion electron at r1,phi1 and tan(alpha)
  // to radius of calorimeter
  // pt is pt, charge is q

  float qFloat = float(q);
  // first step: move back to origin
  double localphi0 = phi1 + atan(tanalpha);
  double curvature = qFloat*0.00211593/pt;
  double radiusCurvature = 0.5/fabs(curvature);
  double pointConvX = r1 * cos ( phi1 ) ;
  double pointConvY = r1 * sin ( phi1 ) ;
  double phiToCenter = localphi0 + qFloat * M_PI/2.0;
  double pointCenterX = pointConvX + radiusCurvature * cos ( phiToCenter );
  double pointCenterY = pointConvY + radiusCurvature * sin ( phiToCenter );
  double impactParameter = qFloat * ( sqrt(pointCenterX*pointCenterX + pointCenterY*pointCenterY) - radiusCurvature ) ;
  double phi0AtOrigin = atan2(pointCenterY,pointCenterX); //OSC AVK dec 2004, replaces line below, extrapolate conversions forwards, not backwards
  //  double phi0AtOrigin = atan2(pointCenterY,pointCenterX)  + M_PI - qFloat * M_PI/2.0; 
  if (phi0AtOrigin<0.0) {phi0AtOrigin += 2*M_PI;} 
  phi0AtOrigin -= qFloat * M_PI/2.0; // added OSC AVK dec 2004
  if (phi0AtOrigin<0.0) {phi0AtOrigin += 2*M_PI;} // added OSC AVK dec 2004
  if (phi0AtOrigin>2*M_PI) {phi0AtOrigin -= 2*M_PI;} 

  // second step: helix to solenoid
  const double rSolenoid = 150.001; 
  double a = curvature*impactParameter*impactParameter 
    + curvature*rSolenoid*rSolenoid
    +impactParameter; 
  double b = rSolenoid * ( 1.0 + 2.0 * curvature * impactParameter); 
  if(fabs(b)<1.e-10) {
    //    std::cout << "MoveConversionPhiatCal returns -999" << std::endl;
    return -999.0; 
}
  double argument = a/b; 
  if ( fabs(argument) > 0.999 ) {
    //    std::cout << "MoveConversionPhiatCal returns -999" << std::endl;
    return -999.0; 
}
  double phiAtSolenoid = phi0AtOrigin + myasin(argument); 
  if(phiAtSolenoid > 2.0*M_PI) phiAtSolenoid -= 2.0*M_PI; 
  if(phiAtSolenoid < 0.0     ) phiAtSolenoid += 2.0*M_PI; 

  // find tanAlpha at solenoid
  const double rSolenoidP = rSolenoid + 0.1; 
  a = curvature*impactParameter*impactParameter 
    + curvature*rSolenoidP*rSolenoidP
    +impactParameter; 
  b = rSolenoidP * ( 1.0 + 2.0 * curvature * impactParameter); 
  if(fabs(b)<1.e-10) {
    //    std::cout << "MoveConversionPhiAtCal returns -999" << std::endl;
    return -999.0; 
  }
  argument = a/b; 
  if ( fabs(argument) > 0.999 ) {
    //    std::cout << "MoveConversionPhiAtCal returns -999" << std::endl;
    return -999.0; 
  }
  double phiAtSolenoidP = phi0AtOrigin + myasin(argument); 
  if(phiAtSolenoidP > 2.0*M_PI) phiAtSolenoidP -= 2.0*M_PI; 
  if(phiAtSolenoidP < 0.0     ) phiAtSolenoidP += 2.0*M_PI; 

  double tanalphaAtSolenoid = rSolenoid * (phiAtSolenoidP - phiAtSolenoid) / 0.1; 

  // third step: move like photon from solenoid to calorimeter
  double phiAtCal = MovePhotonPhi (rSolenoid, 184.0, phiAtSolenoid, tanalphaAtSolenoid) ;
 
  return phiAtCal;
 
}
            // **********************************//
double Helix::MovePhotonPhi(double r1, double r2, double phi1, double tanalpha) {
  // move photon in phi from r1 to r2
 
  double phi2 = phi1;
  if (fabs(tanalpha) > 1e-7) {
    double cotalpha = 1.0 / tanalpha;
    double a = cotalpha*cotalpha + 1.0;
    double b = 2.0 * r1 * cotalpha / r2;
    double c = r1 / r2;
    c = c*c - 1.0;
    double u = ( -b + sqrt ( b*b - 4.0 * a * c ) ) / (2.0 * a) ;
    if (b<0.0) { u = ( -b - sqrt ( b*b - 4.0 * a * c ) ) / (2.0 * a) ; }
    phi2 = phi1 + myasin ( u ) ;
  }
    
  if (phi2<0.0) {phi2 += 2*M_PI;}
  if (phi2>2*M_PI) {phi2 -= 2*M_PI;}

  return phi2;
}
  
            // **********************************//
void Helix::saveConversionElectronForRecoil(double energy, double phiatcal, double zatcal) {
  // save conversion electron momentum vector at calorimeter, for adding to the recoil vector
  
  if (whereIsPhoton(phiatcal, zatcal) == 2) { // conversion electron hits recoil
    double angle = atan( 184.0 / (zatcal-z0) );
    double pt = energy * fabs ( sin ( angle ) );

    double etloss = CoilEtLoss(pt,energy,false,zatcal); // account for  coil energy loss, CH, AVK 8July2010
    //    std::cout << " pt=" << pt << " energy=" << energy << " zatcal=" << zatcal << " etloss=" << etloss << std::endl;
    pt -= etloss;

    if (pt<0) pt=0;
    
    conversionElectronPx += pt * cos (phiatcal);
    conversionElectronPy += pt * sin (phiatcal);
    conversionElectronPt = 
      sqrt (conversionElectronPx*conversionElectronPx + conversionElectronPy*conversionElectronPy);
  }
  return;
}

            // **********************************//
void Helix::addConversionElectronToRecoilPhoton() {

  // update photon vector
  double photonpx = getPhotonPx() + conversionElectronPx;
  double photonpy = getPhotonPy() + conversionElectronPy;

  double photonpt = sqrt (photonpx*photonpx + photonpy*photonpy);

  double deltaU = -getPhotonPt();

  // uPar contribution parallel to lepton due to conversion electrons
  deltaUparConversionElectron = conversionElectronPx*cos(phi0) +  conversionElectronPy*sin(phi0);

  // update persistent photon parameters
  curvPhoton = 0.00211593/photonpt;
  phi0Photon = atan2(photonpy,photonpx);
  if (phi0Photon>2.0*M_PI){phi0Photon -= 2.0*M_PI;}
  if (phi0Photon<0.0     ){phi0Photon += 2.0*M_PI;}
  if (phi0Photon>2.0*M_PI){phi0Photon -= 2.0*M_PI;}
  if (phi0Photon<0.0     ){phi0Photon += 2.0*M_PI;}

  photonForRecoilPx += conversionElectronPx;
  photonForRecoilPy += conversionElectronPy;

  deltaU += getPhotonPt();
  //  if ( fabs(deltaU)>0.001 ) std::cout << deltaU << std::endl;

  // kill conversion electron vector
  conversionElectronPx = 0.000001; conversionElectronPy = 0.000001;
  conversionElectronPt =
    sqrt (conversionElectronPx*conversionElectronPx + conversionElectronPy*conversionElectronPy);

  return;
}
            // **********************************//
void Helix::AddRadiationtoClus(double erad, double r, double phiatr, 
			       double tanalphaatr, double zatr, 
                               double zprimeatr, double yconv, double rConv,
			       double ygamma, double gausparm) {
  // extrapolate radiation along given direction to calorimeter, radiation is emitted at radius = r with
  // energy = erad
  // yconv is energy fraction of conversion electron, -1 if no conversion
  // rConv is the radius of conversion

  const double rcal = 184.0;
  double zatcal = zatr + zprimeatr * (rcal-r);
  const bool fudgeMultiParticleEnergyResolution = false;
  // this is not the primary electron, fudge its energy for multiparticle resolution
  //  const double multiParticleEnergyResolution = 0.074 ; // Bo April 2008, 2/fb data gives 7.4% 
  const double multiParticleEnergyResolution = 0.0017 ; // AVK 3 October 2015, 9/fb data 
  // Bo, Ashutosh 19 Nov 06, from hi-hi E/p Z mass 8.3 +- 2.2 %
  double randomGaussian = 0;
  //double eradadd;
  
  if (fudgeMultiParticleEnergyResolution) {
    bool notPrimaryElectron = true;
    if (erad>0.0) {
      if (yconv<0) { // no conversion
	if ( fabs(r-rcal) < 0.5 ) { // its the primary electron
	  notPrimaryElectron = false;
	}
      }
      if (notPrimaryElectron) {
	// this is not the primary electron, fudge its energy for multiparticle resolution
	// 	float randomGaussian =  ran.Gaus(0.0,multiParticleEnergyResolution);
	// 	double randomGaussian = gRandom->Gaus(0.0,multiParticleEnergyResolution);
	randomGaussian = multiParticleEnergyResolution*gausparm;
	// AVK box resolution 
	randomGaussian = multiParticleEnergyResolution*sqrt(12.0)*(ran->Uniform() - 0.5);
	if (debugPrintHelix)
	  std::cout<<"resolution="<<multiParticleEnergyResolution<<"; gaussian="<<gausparm<<"; erad="<<erad<<std::endl;
	eradadd += randomGaussian*erad;
	
	//erad += eradadd;
	
	//std::cout << erad << std::endl;
	//erad += randomGaussian*erad;
      }
    }
  }
  
  if (debugPrintHelix) std::cout << " enter AddRadiationToClus, erad, yconv, ygamma = " << erad << " " << yconv << " " << ygamma << std::endl;

  if (erad>0.0) {
    if (yconv<0) { // no conversion
      double phiatcal = MovePhotonPhi( r, rcal, phiatr, tanalphaatr ); 
      if (phiatcal<0.0) {phiatcal += 2*M_PI;}
      if (phiatcal>2*M_PI) {phiatcal -= 2*M_PI;}
      
      double dphiorig = PhiClusOrig - phiatcal; //OSC AVK dec 2004
      if (dphiorig<0.0) {dphiorig += 2*M_PI;}
      if (dphiorig>2*M_PI) {dphiorig -= 2*M_PI;}
      if (dphiorig>M_PI) {dphiorig -= 2*M_PI;}
      dphiorig = fabs(dphiorig);
      
      //    cout << ZClus << " " << PhiClus << " " << EClus << " " << zatcal << " " << phiatcal << " " << erad << " " << r << std::endl;
      
      if ( (abs(iPhiAtCal(phiatcal)) == iPhiClus || dphiorig<0.0003) && !inCrack(phiatcal,zatcal) ) { // AVK added tower edge separation cut on dphiorig

	// correct for photon or primary electron energy loss in coil and due to leakage out the back
	double sinTheta = 1.0 / sqrt (1.0 + zprimeatr*zprimeatr) ;
	double etrad = erad * sinTheta;
	double etloss = 0.0;

        if ( fabs(r-rcal) < 0.5 ) etloss = CoilEtLoss(etrad,erad,false,zatcal) + LeakageEtLoss(etrad,erad,false,phiatcal,zatcal);  // primary electron
        else etloss = CoilEtLoss(etrad,erad,true,zatcal) + LeakageEtLoss(etrad,erad,true,phiatcal,zatcal);  // photon

	if (debugPrintHelix) std::cout << " coil & leakage Et, energy loss = " << etloss << " " << etloss/sinTheta << std::endl;
	//	etloss = 0.050*etrad; // testing 
	//	etloss = 0.0; // testing 
        etrad -= etloss;
        erad = etrad / sinTheta ;
        if (erad<0.0001) erad = 0.0001;

	//	        cout << " ZClus1 = " << ZClus << " " << EClus << " " << erad << std::endl;
	ZClus = ( ZClus * EClus + zatcal * erad ) / (EClus + erad) ;
	//	        cout << " ZClus1 = " << ZClus << std::endl << std::endl;
      
        double dphi = phiatcal - PhiClus;
	if (dphi<0.0) {dphi += 2*M_PI;}
	if (dphi>2*M_PI) {dphi -= 2*M_PI;}
	if (dphi>M_PI) {dphi -= 2*M_PI;}
	
	PhiClus = PhiClus + (dphi * erad) / (EClus + erad) ;
	if (PhiClus<0.0) {PhiClus += 2*M_PI;}
	if (PhiClus>2*M_PI) {PhiClus -= 2*M_PI;}
	if (PhiClus<0.0) {PhiClus += 2*M_PI;}
	if (PhiClus>2*M_PI) {PhiClus -= 2*M_PI;}

	if (debugPrintHelix) std::cout << " no conversion " << EClus << " " << erad << std::endl;
	EClus += erad ;
	if (debugPrintHelix) std::cout << " no conversion, energy added " << EClus << " " << erad << std::endl;
      }
      else {
	if (debugPrintHelix) std::cout << " photon missed tower or in crack " << std::endl;
      }
    }
    else if (ygamma < 0) { // conversion happened

      double eConv[2]; // energies of conversion electrons
      eConv[0] = yconv * erad;
      eConv[1] = (1-yconv) * erad;

      for(int iConv=0; iConv<2; iConv++){  // propagate each conversion electron to calorimeter

	//	if ((eConv[iConv]/getCosect())<2.3) eConv[iConv] = 0; // ignore very low energy conversion electron
	//	double phiatcal = MovePhotonPhi( rConv, rcal, phiatr, tanalphaatr );  

        double ptConv = eConv[iConv] / getCosect();
        if (ptConv > conversionPt[0]) {
	  conversionPt[1] = conversionPt[0];
	  conversionQ[1] = conversionQ[0];
	  conversionPt[0] = ptConv;
	  conversionQ[0] = 2*iConv-1;
	  conversionR = rConv;
	}
	else if (ptConv > conversionPt[1]) {
          conversionPt[1] = ptConv;
          conversionQ[1] = 2*iConv-1;
	}

	double phiatcal = MoveConversionPhiAtCal(rConv, phiatr, tanalphaatr, ptConv, 2*iConv-1) ; 
	if (phiatcal<-99.0) {eConv[iConv] = 0;} // conversion electron does not reach calorimeter 
	if (phiatcal<0.0) {phiatcal += 2*M_PI;} 
	if (phiatcal>2*M_PI) {phiatcal -= 2*M_PI;} 
        double dphiorig = PhiClusOrig - phiatcal; //OSC AVK dec 2004
        if (dphiorig<0.0) {dphiorig += 2*M_PI;}
        if (dphiorig>2*M_PI) {dphiorig -= 2*M_PI;}
        if (dphiorig>M_PI) {dphiorig -= 2*M_PI;}
        dphiorig = fabs(dphiorig);
        
        double zatcal;
	//test	zatcal = zatr + zprimeatr * (rcal-r); 
	zatcal = zatr + zprimeatr * (L2D(ptConv,150.001-r) + (rcal - 150.001));
	if (!inTwoTowerCluster(zatcal)) { 
	  saveConversionElectronForRecoil(eConv[iConv],phiatcal,zatcal);
	  eConv[iConv] = 0;
	}
	if ( (abs(iPhiAtCal(phiatcal)) != iPhiClus && dphiorig>0.0003) || inCrack(phiatcal,zatcal) ) {
	  saveConversionElectronForRecoil(eConv[iConv],phiatcal,zatcal);
	  eConv[iConv] = 0; // if conversion electron does not hit seed tower. AVK added tower edge separation cut on dphiorig dec 2004 
	}
	
        if (eConv[iConv]>0.0) {
	  // correct for conversion electron energy loss in the coil and leakage out the back
	  double etloss = CoilEtLoss(ptConv,eConv[iConv],false,zatcal) + LeakageEtLoss(ptConv,eConv[iConv],false,phiatcal,zatcal);
	  etloss += ConversionCoilEtLoss(ptConv,eConv[iConv],zatcal); // conversion electrons radiate photons which are absorbed in coil, AVK 10July2010
	  ptConv -= etloss;
	  eConv[iConv] = ptConv * getCosect();
	  if (eConv[iConv] < 0.0) eConv[iConv] = 0.0;
	}

	//    cout << ZClus << " " << PhiClus << " " << EClus << " " << zatcal << " " << phiatcal << " " << eConv[iConv] << " " << r << std::endl; 
       
	//        cout << " ZClus2 = " << ZClus << " " << EClus << " " << iConv << " " << eConv[iConv] << " " << erad << " " << yconv << std::endl;
	ZClus = ( ZClus * EClus + zatcal * eConv[iConv] ) / (EClus + eConv[iConv]) ; 
	//        cout << " ZClus2 = " << ZClus << std::endl << std::endl;
       
	double dphi = phiatcal - PhiClus; 
	if (dphi<0.0) {dphi += 2*M_PI;} 
	if (dphi>2*M_PI) {dphi -= 2*M_PI;} 
	if (dphi>M_PI) {dphi -= 2*M_PI;} 
       
	PhiClus = PhiClus + (dphi * eConv[iConv]) / (EClus + eConv[iConv]) ; 
	if (PhiClus<0.0) {PhiClus += 2*M_PI;} 
	if (PhiClus>2*M_PI) {PhiClus -= 2*M_PI;} 
	if (PhiClus<0.0) {PhiClus += 2*M_PI;} 
	if (PhiClus>2*M_PI) {PhiClus -= 2*M_PI;} 
       
	if (debugPrintHelix) std::cout << " no trident conversion " << iConv << " " << EClus << " " << eConv[iConv] << std::endl;
	EClus += eConv[iConv] ; 
	if (debugPrintHelix) std::cout << " no trident conversion, added " << iConv << " " << EClus << " " << eConv[iConv] << std::endl;
      }
    } else {  // trident
      
      double ePrimary = getE()*(1.0-ygamma); // primary electron after bremsstrahlung
      double ePrimaryForTridentComparison = ePrimary * fudgeTridentComparison;
      double eConv[2]; // energies of conversion electrons
      eConv[0] = yconv * erad;
      eConv[1] = (1-yconv) * erad;
      int newele = -1;
      int iConv = -1;
      if (eConv[0] > ePrimaryForTridentComparison) {
	newele= 0;
	iConv = 1;
      }
      if (eConv[1] > ePrimaryForTridentComparison) {
	newele=1;
	iConv =0;
      }

      // first propagate old electron to calorimeter
      double phiatcal = phiAtR(rcal);
      double pt = getPt()*(1.0-ygamma); // primary electron after bremsstrahlung
      double p = getP()*(1.0-ygamma); // primary electron energy after bremsstrahlung
      if (pt > conversionPt[0]) {
	conversionPt[1] = conversionPt[0];
	conversionQ[1] = conversionQ[0];
	conversionPt[0] = pt;
	conversionQ[0] = getCharge();
	conversionR = rConv;
      }
      else if (pt > conversionPt[1]) {
	conversionPt[1] = pt;
	conversionQ[1] = getCharge();
      }

      if (phiatcal<-99.0) {ePrimary = 0.0;} // electron does not reach calorimeter 
      if (phiatcal<0.0) {phiatcal += 2*M_PI;} 
      if (phiatcal>2*M_PI) {phiatcal -= 2*M_PI;} 
      double dphiorig = PhiClusOrig - phiatcal; //OSC AVK dec 2004
      if (dphiorig<0.0) {dphiorig += 2*M_PI;}
      if (dphiorig>2*M_PI) {dphiorig -= 2*M_PI;}
      if (dphiorig>M_PI) {dphiorig -= 2*M_PI;}
      dphiorig = fabs(dphiorig);
      double zatcal = zAtR(rcal);
       
      // assume new electron will propagate to original phi tower
      if (abs(iPhiAtCal(phiatcal)) != abs(iPhiAtCal(PhiClusOrig)) ||
	  inCrack(phiatcal,zatcal))  ePrimary = 0.0;
      if (!inTwoTowerCluster(zatcal)) ePrimary = 0.0; // comment out for test

      if (ePrimary >0.0) {   
  // correct for conversion electron energy loss in the coil and leakage out the back
	double etloss = CoilEtLoss(pt,p,false,zatcal) + LeakageEtLoss(pt,p,false,phiatcal,zatcal);
	etloss += ConversionCoilEtLoss(pt,p,zatcal); // conversion electrons radiate photons which are absorbed in coil, AVK 10July2010
	pt -= etloss;
	ePrimary = pt * getCosect();
	if (ePrimary < 0.0) ePrimary = 0.0;
      }

      ZClus = ( ZClus * EClus + zatcal * ePrimary ) / (EClus + ePrimary) ; 
       
      double dphi = phiatcal - PhiClus; 
      if (dphi<0.0) {dphi += 2*M_PI;} 
      if (dphi>2*M_PI) {dphi -= 2*M_PI;} 
      if (dphi>M_PI) {dphi -= 2*M_PI;} 
      
      PhiClus = PhiClus + (dphi * ePrimary) / (EClus + ePrimary) ; 
      if (PhiClus<0.0) {PhiClus += 2*M_PI;} 
      if (PhiClus>2*M_PI) {PhiClus -= 2*M_PI;} 
      if (PhiClus<0.0) {PhiClus += 2*M_PI;} 
      if (PhiClus>2*M_PI) {PhiClus -= 2*M_PI;} 
       
      if (debugPrintHelix) std::cout << " primary track " << EClus << " " << ePrimary << std::endl;
      EClus += ePrimary ; 
      if (debugPrintHelix) std::cout << " primary track added " << EClus << " " << ePrimary << std::endl;

      // now propagate low-momentum conversion
      double ptConv = eConv[iConv] / getCosect();
      if (ptConv > conversionPt[0]) {
	conversionPt[1] = conversionPt[0];
	conversionQ[1] = conversionQ[0];
	conversionPt[0] = ptConv;
	conversionQ[0] = 2*iConv-1;
	conversionR = rConv;
      }
      else if (ptConv > conversionPt[1]) {
	conversionPt[1] = ptConv;
	conversionQ[1] = 2*iConv-1;
      }

      phiatcal = MoveConversionPhiAtCal(rConv, phiatr, tanalphaatr, ptConv, 2*iConv-1) ; 
      if (phiatcal<-99.0) {eConv[iConv] = 0;} // conversion electron does not reach calorimeter 
      if (phiatcal<0.0) {phiatcal += 2*M_PI;} 
      if (phiatcal>2*M_PI) {phiatcal -= 2*M_PI;} 
      dphiorig = PhiClusOrig - phiatcal; //OSC AVK dec 2004
      if (dphiorig<0.0) {dphiorig += 2*M_PI;}
      if (dphiorig>2*M_PI) {dphiorig -= 2*M_PI;}
      if (dphiorig>M_PI) {dphiorig -= 2*M_PI;}
      dphiorig = fabs(dphiorig);
      // test      zatcal = zatr + zprimeatr * (rcal-r);  // ** should use helix to propagate... **
      zatcal = zatr + zprimeatr * (L2D(ptConv,150.001-r) + (rcal - 150.001));

      // assume new electron will propagate to original phi tower
      if (abs(iPhiAtCal(phiatcal)) != abs(iPhiAtCal(PhiClusOrig)) ||
	  inCrack(phiatcal,zatcal))  eConv[iConv] = 0; 
      if (!inTwoTowerCluster(zatcal)) eConv[iConv] = 0; // comment for test
        
      if (eConv[iConv]>0.0) {
    // correct for conversion electron energy loss in the coil and leakage out the back
	double etloss = CoilEtLoss(ptConv,eConv[iConv],false,zatcal) + LeakageEtLoss(ptConv,eConv[iConv],false,phiatcal,zatcal);
	etloss += ConversionCoilEtLoss(ptConv,eConv[iConv],zatcal); // conversion electrons radiate photons which are absorbed in coil, AVK 10July2010
	ptConv -= etloss;
	eConv[iConv] = ptConv * getCosect();
	if (eConv[iConv] < 0.0) eConv[iConv] = 0.0;
      }

      ZClus = ( ZClus * EClus + zatcal * eConv[iConv] ) / (EClus + eConv[iConv]) ; 
 
      dphi = phiatcal - PhiClus; 
      if (dphi<0.0) {dphi += 2*M_PI;} 
      if (dphi>2*M_PI) {dphi -= 2*M_PI;} 
      if (dphi>M_PI) {dphi -= 2*M_PI;} 
       
      PhiClus = PhiClus + (dphi * eConv[iConv]) / (EClus + eConv[iConv]) ; 
      if (PhiClus<0.0) {PhiClus += 2*M_PI;} 
      if (PhiClus>2*M_PI) {PhiClus -= 2*M_PI;} 
      if (PhiClus<0.0) {PhiClus += 2*M_PI;} 
      if (PhiClus>2*M_PI) {PhiClus -= 2*M_PI;} 
       
      if (debugPrintHelix) std::cout << " trident " << EClus << " " << iConv << " " << eConv[iConv] << std::endl;
      EClus += eConv[iConv] ; 
      if (debugPrintHelix) std::cout << " trident added " << EClus << " " << iConv << " " << eConv[iConv] << std::endl;
      
      // now set new track parameters
      ptConv = eConv[newele] / getCosect();
      DefineTrackWithConversion(rConv, phiatr, tanalphaatr, ptConv, 2*newele-1) ; 

    } // end trident
      
  } // end erad>0
  return;
}

            // ********************************** //

void Helix::DefineTrackWithConversion(double r1, double phi1, double tanalpha, 
				      double pt, int q) {
  // moves a conversion electron at r1,phi1 and tan(alpha)
  // to origin and sets helix parameters
  // pt is pt, charge is q

  float qFloat = float(q);

  // first step: move back to origin
  double localphi0 = phi1 + atan(tanalpha);
  double curvature = qFloat*0.00211593/pt;
  double radiusCurvature = 0.5/fabs(curvature);
  double pointConvX = r1 * cos ( phi1 ) ;
  double pointConvY = r1 * sin ( phi1 ) ;
  double phiToCenter = localphi0 + qFloat * M_PI/2.0;
  double pointCenterX = pointConvX + radiusCurvature * cos ( phiToCenter );
  double pointCenterY = pointConvY + radiusCurvature * sin ( phiToCenter );
  double impactParameter = qFloat * ( sqrt(pointCenterX*pointCenterX + 
				pointCenterY*pointCenterY) - radiusCurvature);
  double phi0AtOrigin = atan2(pointCenterY,pointCenterX);
  if (phi0AtOrigin<0.0) {phi0AtOrigin += 2*M_PI;}
  phi0AtOrigin -= qFloat * M_PI/2.0; // added OSC AVK dec 2004
  if (phi0AtOrigin<0.0) {phi0AtOrigin += 2*M_PI;} // added OSC AVK dec 2004
  if (phi0AtOrigin>2*M_PI) {phi0AtOrigin -= 2*M_PI;}

  curv = curvature;
  d = impactParameter;
  phi0 = phi0AtOrigin;

  // assume z0, cot theta do not change
}

            // ********************************** //

int Helix::whereIsPhoton(double phiatcal, double zatcal) {

  int whereisphoton = 2; // in recoil by default

    int deltaIPhi = abs(iPhiAtCal(phiatcal)) - iPhiClus;
    if (deltaIPhi>12) deltaIPhi -= 24;
    if (deltaIPhi<-11) deltaIPhi += 24;
    int deltaIEta = iEtaAtCal(zatcal)-iEtaClus;

    if (debugPrintHelix) std::cout << " in whereIsPhoton " << iPhiAtCal(phiatcal) << " " << iPhiClus << " " 
				   <<  iEtaAtCal(zatcal) << " " << iEtaClus << " " << inTwoTowerCluster(zatcal) 
                                   << " " << phiatcal << " " << PhiClusOrig << std::endl;

    //    std::cout << " in whereIsPhoton " << iPhiAtCal(phiatcal) << " " << iPhiClus << " " <<  iEtaAtCal(zatcal) << " " << iEtaClus << " " << inTwoTowerCluster(zatcal) << " " << phiatcal << " " << PhiClusOrig << std::endl;

  if (pmass>0.001) {          //  muon
    int zEdge = zEdgeAtCal(zAtR(184.0));
 
    if ( (deltaIPhi == 0) && (deltaIEta == zEdge || deltaIEta == 0) ){
      // two-tower muon cluster if muon is near Z-edge of tower, else one-tower muon cluster
      // this is inside cluster 
      whereisphoton = 0;
    }
    else if ( (deltaIPhi == 0) && (abs(deltaIEta)<2) ){
      //  in knock-out region
      whereisphoton = 1;
    }
  }

  if (pmass<0.001) {          //  electron

    if ( (deltaIPhi == 0) && inTwoTowerCluster(zatcal)) {
      // this is inside cluster
      whereisphoton = 0;
    }
    else if ( (deltaIPhi==-1) && iPhiLowerHalf && (abs(deltaIEta)<2) ){
      //  in knock-out region
      whereisphoton = 1;
    }
    else if ( (deltaIPhi==1) && !iPhiLowerHalf && (abs(deltaIEta)<1) ){
      //  in knock-out region
      whereisphoton = 1;
    }
  }

  return whereisphoton;
}

            // ********************************** //

void Helix::mergePhoton(double yconv, double rconv, bool withExternalPhoton) {

    double photonZatCal = z0Photon+cottPhoton*184;
    double photonphi0 = phi0Photon;
    int whereisphoton = whereIsPhoton(photonphi0,photonZatCal);
    LocationPhoton = whereisphoton;

    if ( whereisphoton == 0 ) {
      // merge photon with cluster
      if (debugPrintHelix) std::cout << " in mergePhoton, merge photon with cluster " << std::endl;
      AddRadiationtoClus(getPhotonE(),0.01,phi0Photon,0.0,z0Photon,cottPhoton,yconv,rconv, -1, 0);  
      curvPhoton = 1000.0;
    }
    else if ( whereisphoton == 1 ){
      // remove photon from recoil
      if (yconv>0.0) AddRadiationtoClus(getPhotonE(),0.01,phi0Photon,0.0,z0Photon,cottPhoton,yconv,rconv, -1, 0);  // if photon converts, propagate conversion electrons because they may add to cluster or recoil; CH/AVK 13 December 2010
      curvPhoton = 1000.0;
      if (debugPrintHelix) std::cout << " in mergePhoton, remove photon from recoil " << std::endl;
    }
    else if ( whereisphoton == 2 ){
      if (debugPrintHelix) std::cout << " in mergePhoton, add photon to recoil " << std::endl;
      if (!withExternalPhoton) {
      double etloss = CoilEtLoss(getPhotonPt(),getPhotonE(),true,photonZatCal); //  + LeakageEtLoss(getPhotonPt(),getPhotonE(),true,photonphi0,photonZatCal);  // account for  photon energy loss, AVK 6July2010
      curvPhoton /= 1.0 - etloss / getPhotonPt() ;
      photonForRecoilPx += getPhotonPx();
      photonForRecoilPy += getPhotonPy();
      }
    }

  return;
}

            // **********************************//
bool Helix::inTwoTowerCluster(double zatcal) {
		
  int deltaIEta = iEtaAtCal(zatcal)-iEtaClus;
  bool inside = (deltaIEta==0) ||
             	(deltaIEta==1 && !iEtaLowerHalf && iEtaClus!=-1) ||
                (deltaIEta==-1 && iEtaLowerHalf && iEtaClus!=0);
  return inside;	
}

            // **********************************//
double Helix::L2D(double pt, double dr) {
// convention is dr>0
		
  double curvature = 0.00211593 / pt;
  double argument = curvature * dr ;
  double l = 999.9;
  if (argument <= 1.0) l = myasin ( curvature * dr ) / curvature ;
  //  else std::cout << "L2D returns 999.9" << std::endl;

  return l;
}

            // **********************************//
void Helix::SmearClus(float ran1Gaus01, float ran2Gaus01) {
  // scale and smear Eclus for calorimeter response, add underlying event energy

  // for Grindhammer, samplingTerm=0.117, constantTerm=0.0042, eScale=1.0099/0.97846;
  // for geant, samplingTerm=, constantTerm, eScale= 
  const float samplingTerm = 0.126;
  const float samplingTerm2 = samplingTerm*samplingTerm;
  // constantTerm = 0.0066 and flatEclusSmear = 0.004 gives chi2 = 33
  const float constantTerm = 0.00664 ;  // 0.00804 +- 0.00011, was 0.008 keep space before semicolon for automated fitter processing 0.0067 +- 0.0002
  // constant term from E/p peak is 0.0088 +- 0.0003  (stat) with 2/fb data, after E/p vs Et, tower corrections
  // constant term from E/p peak is 0.0092 +- 0.0003  (stat) with 2/fb data, after E/p alignment corrections
  // constant term from E/p peak is 0.0108 +- 0.0002  (stat) with 2/fb data
  // constant term from Z->ee is 0.0163 +- 0.0023 (stat) 
  // constant Term from E/p peak is 0.0089 +- 0.0006(stat) +- 0.0013 (tracking) 
  // combining the above we get constant term of 1.11 +- 0.125 % with 2.7 sigma difference
  // scaling with 2.7 sigma gives constant term error of 0.34
  const float constantTermAdjust = 0.0; // adjustment for beamspot variation
  const float constantTerm2 = 
    (constantTerm-constantTermAdjust)*(constantTerm-constantTermAdjust);
  const float eScale = 1.02531/0.97846; 
// eScale = 1.02515 for non-linearity=0.0046 keeps W E/p = 1
// eScale = 1.02548 for non-linearity=0.0086 keeps W E/p = 1

  float Et = EClus / getCosect();
  if (Et<1) Et = 1;

  double localCesX = CesX(PhiClus);
  //  ran1Gaus01 = logNormalRandom(); // use logNormal not gaussian to generate some skewness
  float tower0ConstantTerm = 0.0096 ; // +- 0.001 stat 
  if (fabs(ZClus)>zWidth) tower0ConstantTerm = 0.0;
  float tower0ConstantTerm2 = tower0ConstantTerm*tower0ConstantTerm;
  float zEdgeConstantTerm = 0.0;
  //  if (zEdgeAtCal(zAtR(rCal)) != 0) {    zEdgeConstantTerm = 0.007; 
    //    std::cout << " in SmearClus zEdge " << std::endl;  } // AVK 18 September 2011, need additional smearing in tower Z edges due to WLS paddle gap
  float zEdgeConstantTerm2 = zEdgeConstantTerm * zEdgeConstantTerm; 
  float sigma = sqrt ( samplingTerm2/Et + constantTerm2 + tower0ConstantTerm2 + zEdgeConstantTerm2) ;
  double flat = ran->Uniform() - 0.5;
  const float flatEclusSmear = 0.004;
  float clusterRandom = 1.0 + ran1Gaus01*sigma + flatEclusSmear*flat;
  float clusterResolution = sqrt(sigma*sigma + flatEclusSmear*flatEclusSmear/12.0);
  flat = ran->Uniform();
  const double doFlatClusterSmearing = 0.021 ; // 0.0241 +- 0.0030
  const double doFlatClusterSmearingMean = 0.027 ;
  const double doFlatWidth = 1.15 ;
  if (flat < doFlatClusterSmearing) {
    clusterRandom = 1.0 + sqrt(12.0)*(ran->Uniform() - 0.5)*clusterResolution*doFlatWidth + doFlatClusterSmearingMean;
  }
    //  clusterRandom *= sqrt(1.0 - doFlatClusterSmearing);  clusterRandom += sqrt(doFlatClusterSmearing)*sqrt(12.0)*(ran->Uniform() - 0.5)*clusterResolution;

  /*
  flat = ran->Uniform();
  // AVK add some high Kurtosis tail
  if (flat < -0.01) {
    float kurto = PearsonLargeKurtosis->GetRandom();
    clusterRandom = 1.0 + kurto*clusterResolution;
  }
  */
  
  //  clusterRandom = 1.0; // testing 
  EClus *= eScale * clusterRandom / (1.0 - gainVsCesX(localCesX)); 
  EClus *= eScaleVsCesX(localCesX); // AVK 20 August 2009, doesnt do anything now 
  EClus += ueEtLepton * getCosect(); // testing 
  if (debugPrintHelix) std::cout<<"EradAdd="<<eradadd<<std::endl;
  EClus += eradadd;
  PhiClus += ran2Gaus01 * 0.001;
  
  //  EClus *= eScale; //testing  
  return;
}

            // **********************************//

void Helix::makeWgradFSR(double yFSR, double drFSR, double flatPhi)  {
  // radiate FSR photon according WGRAD distribution

  // create unit vector for photon, assuming lepton is along polar coordinate (also CDF) z axis
  TVector3 photonUnitVector(1,0,0);
  photonUnitVector.SetMag(1.0);
  double dTheta = drFSR / getCosect();
  //  photonUnitVector.SetTheta(drFSR); // set theta = drFSR
  photonUnitVector.SetTheta(dTheta); // set dtheta = drFSR / cosecTheta
  photonUnitVector.SetPhi(flatPhi); // set phi randomly

  // now rotate photon unit vector to lepton direction
  photonUnitVector.RotateY(getTheta()); // rotate about CDF y axis by lepton theta
  photonUnitVector.RotateZ(getPhi0()); // rotate about CDF z axis by lepton phi
 
  // check that photon is close to lepton
  // create unit vector for lepton
  TVector3 leptonUnitVector(1,0,0);
  leptonUnitVector.SetMag(1.0);
  leptonUnitVector.SetTheta(getTheta()); 
  leptonUnitVector.SetPhi(getPhi0()); 

  // angle between lepton and photon should be drFSR
  //  cout <<  drFSR  << " " << leptonUnitVector.Angle(photonUnitVector) - drFSR << std::endl;

  // compute photon energy after FSR
  double eGamma = yFSR * getE();

  // set photon parameters
  double pphi = photonUnitVector.Phi();
  double photonTheta = photonUnitVector.Theta();
  double sinPhotonTheta = sin(photonTheta);
  double cosPhotonTheta = cos(photonTheta);
  double ptp = eGamma * sinPhotonTheta;
  double cp = 0.00211593 / ptp;
  double dp = getD();
  double cottp = cosPhotonTheta/sinPhotonTheta;
  double zp = getZ0();  
  setPhoton(dp,pphi,cp,cottp,zp);

  //set new lepton energy, require pt>1 after radiation
  double radfac = 1.0 - yFSR;
  double pt = getPt();
  if (radfac*pt<1.0) {radfac=1.0/pt;}
  curv = curv / radfac ;

  return;
}

            // ********************************** //
/*
Helix::Helix(Helix* g, HepVector t, HepMatrix H){
  d=g->getD()+t(1);
  g->setPhi0(g->getPhi0()+t(2));
  curv=g->getCurv()+t(3);
  cott=g->getCott()+t(4);
  z0=g->getZ0()+t(5);
  if(cov!=0) delete cov;
  cov=new HepMatrix(H);
}
*/
            // **********************************//
Helix::~Helix(){}

            // **********************************//
double Helix::getPar(int i) {
  switch(i) {
  case 0: return getD();
  case 1: return getPhi0();
  case 2: return getCurv();
  case 3: return getCott();
  case 4: return getZ0();
  case 5: return getPt();
  default: return -999.0;
  }
}

            // **********************************//
double Helix::getTowerX0(double zatcal) {
  int ieta = iEtaAtCal(zatcal);
  int absIeta = ieta<0 ? abs(ieta)-1 : ieta;
  double towerX0 = 18.0;
  switch (absIeta) {
    /*
2/fb tunes
  case 0: towerX0 =  17.9; break;
  case 1: towerX0 =  18.2; break;
  case 2: towerX0 =  18.2; break;
  case 3: towerX0 =  17.8; break;
  case 4: towerX0 =  18.0; break;
  case 5: towerX0 =  17.7; break;
  case 6: towerX0 =  18.1; break;
  case 7: towerX0 =  17.7; break;
  case 8: towerX0 =  18.0; break;
    */

    // 9/fb tunes
  case 0: towerX0 =  17.9; break;
  case 1: towerX0 =  17.95; break;
  case 2: towerX0 =  18.15; break;
  case 3: towerX0 =  18.10; break;
  case 4: towerX0 =  18.12; break;
  case 5: towerX0 =  17.85; break;
  case 6: towerX0 =  18.10; break;
  case 7: towerX0 =  17.45; break;
  case 8: towerX0 =  18.20; break;
  }

  double intraTower = 1.0;

  // compute path length to tower center from origin 
  double distToLowerEdge, distToUpperEdge;
  zEdgeDistanceAtCal(zatcal, distToLowerEdge, distToUpperEdge);
  double lowerEdge = zatcal - distToLowerEdge;
  double upperEdge = distToUpperEdge + zatcal;
  double zTowerCenter = (lowerEdge + upperEdge)/2.0;
  double plToCenter = sqrt(zTowerCenter*zTowerCenter + rCal2);

  // compute path length in CEM from actual z0 to actual zatcal
  double dZ = zatcal - z0Orig;
  double pl = sqrt(dZ*dZ + rCal2);

  intraTower = pl / plToCenter;
  //  if (fabs(intraTower-1.0)>0.02 && fabs(zatcal)<230.0) std::cout << zatcal << " " << zTowerCenter << " " << intraTower << std::endl;

  double numAcrylic = 0.0;
  if (absIeta==3 || absIeta==4) numAcrylic = 1.0;
  if (absIeta==5 || absIeta==6) numAcrylic = 2.0;
  if (absIeta==7 || absIeta==8) numAcrylic = 3.0;
  towerX0 += numAcrylic*fudgeUpstreamCemMaterial*pl/rCal; // AVL 29 July 2010

  towerX0 *= intraTower;    
  towerX0 -= 0.05;
  return towerX0;
}

            // **********************************//
SpacePoint Helix::pointAtR(double r) {

  SpacePoint p;

  //if the radius asked for is beyond the outermost point of the circle
  double phi = phiAtR(r);
  double z = zAtR(r);
  if(z<-998.0 || phi<-998.0) {
    p.r = -1.0;
    return p;
  }
  p.r = r;
  p.phi = phi;
  p.z = z;
  p.findXY();
  return p;
}

            // **********************************//

void Helix::setHelix(double dd, double pphi0, double ccurv, double ccott,
        double zz0) {

  d=dd; phi0=pphi0; curv=ccurv; cott=ccott; z0=zz0;
  if (phi0>2.0*M_PI){phi0 -= 2.0*M_PI;}
  if (phi0<0.0     ){phi0 += 2.0*M_PI;}
  if (phi0>2.0*M_PI){phi0 -= 2.0*M_PI;}
  if (phi0<0.0     ){phi0 += 2.0*M_PI;}

  dOrig = d;
  phi0Orig = phi0;
  curvOrig = curv;
  cottOrig = cott;
  z0Orig = z0;
  // compute calorimeter tower phi index
  PhiClusOrig = phiAtR(184.0) ; //OSC AVK dec 2004
  iPhiClus = iPhiAtCal( PhiClusOrig ) ;
  iPhiLowerHalf = (iPhiClus<0) ;
  iPhiClus = abs(iPhiClus);
 
  // compute calorimeter tower eta index
  iEtaClus = iEtaAtCal( zAtR(184.0) ) ;
  iEtaLowerHalf = iEtaAtCalLowerHalf( zAtR(184.0) ) ;

  //nbcd = 0;

  return;
}

            // **********************************//

void Helix::setPhoton(double dd, double pphi0, double ccurv, double ccott,
        double zz0) {

  dPhoton=dd; phi0Photon=pphi0; curvPhoton=ccurv; cottPhoton=ccott; z0Photon=zz0;
  if (phi0Photon>2.0*M_PI){phi0Photon -= 2.0*M_PI;}
  if (phi0Photon<0.0     ){phi0Photon += 2.0*M_PI;}
  if (phi0Photon>2.0*M_PI){phi0Photon -= 2.0*M_PI;}
  if (phi0Photon<0.0     ){phi0Photon += 2.0*M_PI;}

  dPhotonOrig = dPhoton;
  phi0PhotonOrig = phi0Photon;
  curvPhotonOrig = curvPhoton;
  cottPhotonOrig = cottPhoton;
  z0PhotonOrig = z0Photon;

  return;
}

            // **********************************//

void Helix::setPhotonFromList(int iPhoton) {

  if (iPhoton > nExternalPhotons-1) { 
    std::cout << "!!! iPhoton exceeds nExternalPhotons !!!" << std::endl; 
    return; 
  }

  setPhoton(dPhotonList[iPhoton], phi0PhotonList[iPhoton], curvPhotonList[iPhoton], cottPhotonList[iPhoton], z0PhotonList[iPhoton]);

  return;
}

            // **********************************//

void Helix::getPhotonListForRecoilPxPy(double & externalPhotonListForRecoilPx, double & externalPhotonListForRecoilPy) {

  double px = 0;
  double py = 0;
  double pt = 0;

  for (int iGamma=0; iGamma<nExternalPhotons; iGamma++) {
    pt = 0.00211593 / fabs(curvPhotonList[iGamma]);
    double photonZatCal = z0PhotonList[iGamma] + cottPhotonList[iGamma]*184.0;
    double photonphi0 = phi0PhotonList[iGamma];
    double cosecTheta = sqrt(1 + cottPhotonList[iGamma]*cottPhotonList[iGamma]);
    double photonE = pt * cosecTheta; 
    double etloss = CoilEtLoss(pt, photonE, true, photonZatCal) + LeakageCaptureForRecoilPhoton * LeakageEtLoss(pt, photonE, true, photonphi0, photonZatCal); 
    pt -= etloss;
    if (pt<0.0) pt = 0.0;
    px += pt * cos(phi0PhotonList[iGamma]);
    py += pt * sin(phi0PhotonList[iGamma]);
  }

  externalPhotonListForRecoilPx = px;
  externalPhotonListForRecoilPy = py;

  return;
}

            // **********************************//

void Helix::setPhotonList(int iPhoton, double dd, double pphi0, double ccurv, double ccott, double zz0) {

  if (iPhoton > nExternalPhotons-1) { 
    std::cout << "!!! iPhoton exceeds nExternalPhotons !!!" << std::endl; 
    return; 
  }
  dPhotonList[iPhoton]=dd; phi0PhotonList[iPhoton]=pphi0; curvPhotonList[iPhoton]=ccurv; cottPhotonList[iPhoton]=ccott; z0PhotonList[iPhoton]=zz0;
  if (phi0PhotonList[iPhoton]>2.0*M_PI) {phi0PhotonList[iPhoton] -= 2.0*M_PI;}
  if (phi0PhotonList[iPhoton]<0.0     ) {phi0PhotonList[iPhoton] += 2.0*M_PI;}
  if (phi0PhotonList[iPhoton]>2.0*M_PI) {phi0PhotonList[iPhoton] -= 2.0*M_PI;}
  if (phi0PhotonList[iPhoton]<0.0     ) {phi0PhotonList[iPhoton] += 2.0*M_PI;}

  return;
}

            // **********************************//

void Helix::setPhotonListCurvPhi0(int iPhoton, double ccurv, double phi0) {

  if (iPhoton > nExternalPhotons-1) { 
    std::cout << "!!! iPhoton exceeds nExternalPhotons !!!" << std::endl; 
    return; 
  }

  curvPhotonList[iPhoton]=ccurv; 
  phi0PhotonList[iPhoton]=phi0; 

  return;
}

            // **********************************//

double Helix::CesX(double phiAtCal){
  //return local X (local Ces X i.e. Ces r-phi coordinate from center of tower) 

  int iPhi = int ( floor( 24.0 * phiAtCal / (2.0*M_PI) ) ); 
  if (iPhi>23) iPhi -= 24; 
  if (iPhi<0) iPhi += 24; 

  double phiAtTowerCenter = double (iPhi) + 0.5;
  phiAtTowerCenter *= 2.0*M_PI / 24.0;

  double localX = 184.0 * (phiAtCal - phiAtTowerCenter);

  return localX;
}

            // **********************************//

double Helix::CesXMuon(double phiAtCal, int cesNwedgesMuon) {
  //return local X (local Ces X i.e. Ces r-phi coordinate from center of tower) 

  int iPhi = int ( floor( float(cesNwedgesMuon) * phiAtCal / (2.0*M_PI) ) ); 
  if (iPhi>(cesNwedgesMuon-1)) iPhi -= cesNwedgesMuon; 
  if (iPhi<0) iPhi += cesNwedgesMuon; 

  double phiAtTowerCenter = double (iPhi) + 0.5;
  phiAtTowerCenter *= 2.0*M_PI / float(cesNwedgesMuon);

  double phiAtTowerEdge = M_PI / float(cesNwedgesMuon);
  double localX = fabs(phiAtCal - phiAtTowerCenter) - phiAtTowerEdge;
  localX = 184.0 * fabs(localX);

  return localX;
}

            // **********************************//

int Helix::iPhiAtCal(double phiAtCal){
  //return calorimeter wedge, negative means lower half of wedge

  int iPhi = int ( floor( 24.0 * phiAtCal / (2.0*M_PI) ) ); 
  if (iPhi>23) iPhi -= 24; 
  if (iPhi<0) iPhi += 24; 

  int iPhiHalf = int ( floor( 24.0 * phiAtCal / M_PI ) ) ; 
  if (iPhiHalf>47) iPhiHalf -= 48; 
  if (iPhiHalf<0) iPhiHalf += 48; 

  if ( (iPhiHalf%2) == 0 ) iPhi = -iPhi;

  return iPhi;
}

            // **********************************//

int Helix::iEtaAtCal(double zAtCal){

  int iEta = int ( floor ( (zAtCal-zOffset) / zWidth ) );

  return iEta;
}

            // **********************************//

int Helix::zEdgeAtCal(double zAtCal){
  // is track near tower edge in Z? edge means within 1.58 cm (number from Chris)
  // used to define two-tower muon clusters
  // define global variable for zCrackWidth = 1.58 cm or other value, in lepton-recoil-cuts.h

  double distToLowerEdge, distToUpperEdge;
  zEdgeDistanceAtCal(zAtCal, distToLowerEdge, distToUpperEdge);

  int zEdge = 0;
  if (distToLowerEdge < zCrackWidth) zEdge = -1;
  if (distToUpperEdge < zCrackWidth) zEdge =  1;
  
  return zEdge;
}

            // **********************************//

void Helix::zEdgeDistanceAtCal(double zAtCal, double & distToLowerEdge, double & distToUpperEdge){
  // is track near tower edge in Z? 

  int iEta = iEtaAtCal (zAtCal) ;
  float lowerEdge = zOffset + float(iEta) * zWidth;
  float upperEdge = zOffset + float(iEta+1) * zWidth;

  distToLowerEdge = zAtCal - lowerEdge;
  distToUpperEdge = upperEdge - zAtCal;

  return ;
}

            // **********************************//

bool Helix::iEtaAtCalLowerHalf(double zAtCal){

  int iEta = int ( floor ( zAtCal / 12.08 ) ) ;
  bool lowerHalf = false;
  if ( (iEta%2) == 0 ) lowerHalf = true;
  //  if (fabs(zAtCal)<5.0) cout << zAtCal << " " << lowerHalf << std::endl;

  return lowerHalf;
}

            // **********************************//

void Helix::setPhi0(double pphi){

  phi0=pphi; 
  if (phi0>2.0*M_PI){phi0 -= 2.0*M_PI;}
  if (phi0<0.0     ){phi0 += 2.0*M_PI;}
  return;
 }

            // **********************************//

double Helix::getTheta(){

  double t = (cott > 0) ? myasin(getSint()) : (M_PI-myasin(getSint()));
  return t;
}
            // **********************************//

double Helix::getPhi0(){

  if (phi0>2.0*M_PI){phi0 -= 2.0*M_PI;}
  if (phi0<0.0     ){phi0 += 2.0*M_PI;}
  return phi0;
 }

            // **********************************//

void Helix::makeEloss1(double radlen, double radius, double radiusPrev, double dx, double dedxconst, 
                       double dedxi0, double ygamma, double yconv, double rconv, double comptonReduction, double gausparm) {

  // set initial position
  if (radius < 1.25) {
    pp = SpacePoint(d*cos(phi0),d*sin(phi0),0.,phi0);
    //std::cout << "x " << pp.x << " y " << pp.y << " r " << pp.r << " phi " << pp.phi << " d " << d << " phi0 " << phi0 << " pT " <<
    // 0.00211593/curv << std::endl;
  }
  if (radius < 140.5) {
    // propagate from previous position
    double q = curv > 0.0 ? 1.0 : -1.0 ;
    double radiusCurvature = 0.5/fabs(curv);
    double localphi0 = pp.phi;
    double phiToCenter = localphi0 + q * M_PI/2.0;
    double pointCenterX = pp.x + radiusCurvature * cos ( phiToCenter );
    double pointCenterY = pp.y + radiusCurvature * sin ( phiToCenter );
    double d2center = pointCenterX*pointCenterX + pointCenterY*pointCenterY;
    double num = d2center + radiusCurvature*radiusCurvature - radius*radius;
    double denom = 2 * sqrt(d2center) * radiusCurvature; 
    double impactParameter = q * ( sqrt(d2center) - radiusCurvature );
    if (fabs(num/denom) < 1.) {
      double alpha = acos(num/denom);
      double basePhi = atan2(pointCenterY, pointCenterX) + M_PI;
      double phi3_A = basePhi + alpha;
      double phi3_B = basePhi - alpha;

      double xA = pointCenterX + radiusCurvature * cos(phi3_A);
      double yA = pointCenterY + radiusCurvature * sin(phi3_A);
      double xB = pointCenterX + radiusCurvature * cos(phi3_B);
      double yB = pointCenterY + radiusCurvature * sin(phi3_B);

      double phi2 = atan2(pp.y - pointCenterY, pp.x - pointCenterX);
      double dphiA = atan2(sin(phi3_A - phi2), cos(phi3_A - phi2));
      double dphiB = atan2(sin(phi3_B - phi2), cos(phi3_B - phi2));
      
      double chosenX = 0.0, chosenY = 0.0;
      if (q * dphiA > 0) {
        chosenX = xA; chosenY = yA;
      } else {
        chosenX = xB; chosenY = yB;
      }
      double dx = chosenX - pointCenterX;
      double dy = chosenY - pointCenterY;
      double tx = -q * dy;
      double ty = q * dx;
      pp = SpacePoint(chosenX, chosenY, 0., atan2(ty, tx));
    }
    //std::cout << "x " << pp.x << " y " << pp.y << " r " << pp.r << " dphi " << q*acos(num/denom) << " phi " << pp.phi << " pT " << 0.00211593/curv << " ip " << impactParameter << " sqrt(d2center) " << sqrt(d2center) << " rcurv: " << radiusCurvature << std::endl;
  }
  
// changes curvature due to energy loss in material of % radiation length=radlen
// and dx is layer thickness in cm
// radius is of layer where energy loss occurs
// comptonReduction scales the photon energy down by ratio determined from compton scattering 

  const double mec2 = 0.5109989;                    // electron mass in MeV
  const double zsq = 1.0;                           // particle charge^2

  const int nmat = 3;    // number of materials
  const double A[nmat] = {28.0855, 9.012, 55.845} ;      // mass number
  const double Z[nmat] = {14.0, 4.0, 26};         // atomic number  
  const double density[nmat] = {2.33,1.848, 7.87};          // in g/cc

  const int mat = 0;   // choose material, 0=silicon, 1=beryllium, 2=iron 
  if (mat > (nmat-1)) {std::cout << " !!! invalid material chosen !!! " << std::endl;}

  double plasma = 28.816 * sqrt (density[mat] * Z[mat] / A[mat] ) ;  // plasma energy in eV
  // determine plasma frequency from dE/dx coefficient rho K Z / A 
  plasma = 28.816 * sqrt(dedxconst/0.000307); // K = 0.307 MeV cm^2 / mole
  double I = dedxi0 ;                                // excitation energy in eV
  //double I = dedxi0 * 1.13 ; // for compounds
  double J = 0.200  ;
  const double delta_by_2_fixed =  log (plasma/I) - 0.5 ;

  double beta2 = getBeta2() ;  
  double betagamma2 = getBetaGamma2() ;  
  double logbetagamma = log (getBetaGamma()) ;

  double f1 =  dedxconst * zsq / beta2 ;  

  double num = 2.0 * mec2 * betagamma2 ;
  double Mmev = pmass * 1000.0;                // particle mass in MeV
  double den = 1.0 + 2.0 * getGamma() * mec2 / Mmev + (mec2 / Mmev) * (mec2 / Mmev);
  double Tmax = num / den;            // maximum energy loss per collision in MeV

  double x = 2.0E12 * mec2 * betagamma2 * Tmax / (I*I) ;

  double delta_by_2 = delta_by_2_fixed + logbetagamma ;
  // correction for intermediate energies
  if (logbetagamma/2.3 < 3.) {  // Eq A.4 (GMS below)
    double a = -2.*delta_by_2_fixed*0.2/(2.8*2.8*2.8);  // Eq A.6 (GMS below)
    delta_by_2 += a * pow(3. - logbetagamma/2.3,3.); // Eq (11) Groom Mokhov Striganov "Muon Stopping Power and Range"
    //delta_by_2 += 0.083 * pow(3. - logbetagamma/2.3,3.327); // Eq (11) Groom Mokhov Striganov "Muon Stopping Power and Range"
  }
  if (delta_by_2 < 0.) delta_by_2 = 0.;
  
  double f2 = 0.5 * log (x) - beta2 - delta_by_2; 

  double dedx = f1 * f2;  // Bethe-Bloch formula for energy loss in GeV/cm
  //  std::cout << "f2 = " << f2 << std::endl;

  double thickness = SecOmegaAtR(radius) * dx ;
  double deBB =  thickness * dedx ; // energy loss dE in GeV

  if (radlen>11110.07) std::cout << " logFactor in makeEloss1 = " << f2 << " deBB = " << deBB*1000.0/SecOmegaAtR(radius) << " dx = " << dx << std::endl;

  // bremsstrahlung for muons is Eq 13 of GMS, 2% at 100 GeV
  
  //  Landau calculation
  double ksi =  0.5 * f1 * thickness ; // ksi in GeV  
  double xLandau = 1.0E6 * num / I ; // num is in MeV, I in eV
  double nMottScatters = 1.0E9 * ksi / I ;
  double delta_betagamma = 2.0 * delta_by_2;
  double f2Landau = log (xLandau * nMottScatters) + J -  beta2 - delta_betagamma; 
  // 8.8/fb model based on Landau with ajustment for thin layers
  //double peakShift = log10(thickness/0.1); // AVK reduce most-probable dEdx for thin layers per PDG, increase Landau width
  //if (peakShift>0.0) peakShift = 0.0;
  //double peakShift = 0.;
  //if (radius < 10.7 || (radius > 22.5 && radius < 23.1)) peakShift = -0.2; // crude estimate for 300 micron silicon and 500 micron beampipe
  //if (peakShift < -f2Landau) peakShift = -f2Landau;
  //double deLandau = ksi * ran->Landau(f2Landau + 0.222783 + peakShift, 1.0-peakShift) ;
  double deLandau = ksi * ran->Landau(f2Landau + 0.222783, 1.) ;
  if (deLandau<0 || deLandau > Tmax/1000.0) deLandau = ksi * ran->Landau(f2Landau + 0.222783 , 1.0) ;
  if (deLandau<0 || deLandau > Tmax/1000.0) deLandau = deBB ;

  // add Gaussian broadening
  double k_shell     = 1.5;
  double I_GeV       = I * 1.0E-9;
  double shell_log   = std::log(1.021998E6 * beta2 / I);
  double sigma_shell = (shell_log > 0.0) ? std::sqrt(k_shell * (8.0 / 3.0) * ksi * I_GeV * shell_log) : 0.0;
  //std::cout << "deLandau: " << deLandau << " sigma_shell: " << sigma_shell << std::endl;
  deLandau += ran->Gaus(0.0, sigma_shell);

  // new model is a Landau convoluted with a Gaussian assuming 300 micron silicon wafers
  /*
  double deLandau = deBB;
  double convolution = -1.;
  if (radius < 10.7 || (radius > 22.5 && radius < 23.1)) {
    double smear = 0.3;
    double correction = TMath::Exp(smear*smear);
    double shiftedmpv = (f2Landau + 0.222783)*correction;
    double shiftedwidth = ksi * correction;

    convolution = shiftedwidth * ran->Landau(shiftedmpv, 1.0);

    double randgaus = ran->Gaus(0.,smear);
    double lognormal = TMath::Exp(randgaus);

    convolution *= lognormal;
    
  } else
    convolution = ksi * ran->Landau(f2Landau + 0.222783, 1.0);

  if (convolution >= 0. && convolution < Tmax/1000.) deLandau = convolution;
  */
  /*
  // alternatively use Vavilov distribution - but would need to cache Vavilovs otherwise it is VERY slow
  ROOT::Math::VavilovFast vavilov;
  double kappa = ksi/Tmax; 
  vavilov.SetKappaBeta2(kappa, beta2); 
  double flat = ran->Uniform();
  double deVavilov = vavilov.Quantile(flat); // kappa is ksi / Tmax
  */   
  double de = deBB; 
  if (f1>0.0) de = deLandau;
  //if (deVavilov>0.0) de = deVavilov;
  //  if (de>0.01) std::cout << " radius = " << radius << " de= " << de << std::endl; 

  //  de = 0;
  double e = getE();

  // add brem for muons
  double massratsq = 0.000511*0.000511/(pmass*pmass);
  double radlenmu = radlen * massratsq * 0.65;
  double eta_brem = (4.0 / 3.0) * radlenmu;
  double u_brem   = ran->Uniform();
  while (u_brem <= 0.0) u_brem = ran->Uniform();
  double z_brem  = std::exp(std::log(u_brem) / eta_brem);
  //std::cout << "de: " << de << " zbrem*e: " << z_brem*e << " de/e: " << (de + z_brem*e)/e << " eta_brem: " << eta_brem <<
  //" log(u): " << std::log(u_brem) << std::endl;
  de += z_brem * e;
  
  // now do bremsstrahlung for electrons only
  //  cout << ygamma << std::endl;
  bool trident = false;
   
  if (pmass<0.001 && ygamma>0.0) {
    double ePrimaryForTridentComparison = e*(1.-ygamma) * fudgeTridentComparison;
    double photone = comptonReduction*ygamma*e;
    if (yconv>=0.0 && rconv < 42.0 &&
        (photone * yconv > ePrimaryForTridentComparison 
	 || 
	 photone * (1.-yconv) > ePrimaryForTridentComparison 
	 )
        ) { // trident
      AddRadiationtoClus(photone,radius, phiAtR(radius), tanAlphaAtR(radius), 
			 zAtR(radius), zprimeAtR(radius), yconv, rconv, ygamma, gausparm);
      trident = true;
      isTrident = true;
    }
    else
      AddRadiationtoClus(photone,radius, phiAtR(radius), tanAlphaAtR(radius), 
			 zAtR(radius), zprimeAtR(radius), yconv, rconv, -1, gausparm);
  }
  else ygamma = 0;
  double pt = getPt();
  if (debugPrintHelix){
    std::cout<<"***Debug:"<<std::endl;
    std::cout<<"pt="<<pt<<std::endl;
    std::cout<<"de="<<de<<"  e="<<e<<std::endl;
    std::cout<<"ygamma="<<ygamma<<std::endl;
    std::cout<<"yconv="<<yconv<<std::endl<<std::endl;
  }
// require pt>1 after energy loss
//  cout << " dedxconst = " << dedxconst << " de = " << de << std::endl;

  double fr_eloss = 1.0 - de / e - ygamma;   
  if (trident) {
    fr_eloss = yconv > 0.5 ? 1 - de/(e*ygamma*yconv) : 1 - de/(e*ygamma*(1.-yconv));
    radius = rconv;
  }
  //  if (ygamma>0.1) {  cout << radius << " " << ygamma << " " << radlen << std::endl; }

  //double tanalpha = tanAlphaAtR(radius); // old
  //double phiatr = phiAtR(radius); // old
  //double localphi0 = phiatr + atan(tanalpha); // old

  // apply energy loss
  if (fr_eloss*pt<1.0) {fr_eloss=1.0/pt;}
  curv = curv /  fr_eloss ;

  // update phi0 and impact parameter at origin after going through silicon
  if (radius > 40.3) { // new 
    double q = curv > 0.0 ? 1.0 : -1.0 ;
    double radiusCurvature = 0.5/fabs(curv);
    //double phiToCenter = localphi0 + q * M_PI/2.0; // old
    double phiToCenter = pp.phi + q * M_PI/2.0; // new 
    //double pointConvX = radius * cos ( phiatr ) ; // old 
    //double pointConvY = radius * sin ( phiatr ) ; // old 
    //double pointCenterX = pointConvX + radiusCurvature * cos ( phiToCenter ); // old
    //double pointCenterY = pointConvY + radiusCurvature * sin ( phiToCenter ); // old
    double pointCenterX = pp.x + radiusCurvature * cos ( phiToCenter ); // new 
    double pointCenterY = pp.y + radiusCurvature * sin ( phiToCenter ); // new
    double impactParameter = q * ( sqrt(pointCenterX*pointCenterX + pointCenterY*pointCenterY) - radiusCurvature );
    double phi0AtOrigin = atan2(pointCenterY,pointCenterX);

    if (phi0AtOrigin<0.0) {phi0AtOrigin += 2*M_PI;}
    phi0AtOrigin -= q * M_PI/2.0;
    if (phi0AtOrigin<0.0) {phi0AtOrigin += 2*M_PI;}
    if (phi0AtOrigin>2*M_PI) {phi0AtOrigin -= 2*M_PI;}

    //  if (impactParameter>0.05 && fr_eloss<0.99 && fr_eloss>0.6 && pt>18.0 && q>0) std::cout << fr_eloss << " " << 10000.0*curv*radius*radius*(1.0 - fr_eloss)+10000.0*d-10000.0*impactParameter << " " << " " << 10000.0*d << " " << 10000.0*impactParameter << " " << phi0 << " " << phi0AtOrigin << " pt= " << pt << " r= " << radius << std::endl;

    //d = impactParameter; // old 
    d = dOrig + impactParameter; // new
    phi0 = phi0AtOrigin;
    //std::cout << "d " << d << " phi0 " << phi0 << std::endl;
  } // new
  //  cout <<  getE() << " " << EClus << " " <<  getE() + EClus << std::endl;

  return;
}

            // **********************************//
void Helix::makeQED(double yconv, double rconv) {

  // changes curvature due to QED radiation at Qscale
  // if photon converts, yconv gives electron energy fraction, else -1
  // attempt at NLL
  double L = 2.0 * std::log(Qscale / pmass);
  double a = 1.0 / (134. * PI); // alpha_MSbar(m_mu^2) / (2 * PI)
  double eulerconst = 0.57721566;
  // 1. Sampling parameter eta_samp = eta_LL(m_mu^2)
  double beta0 = -16.0 / 3.0;
  double beta1 = -32.0/3.;
  double K     = -40.0 / 9.0;
  double eta_samp = a * (L - 1.0) + a * a * (-0.5 * beta0 * L * L + 2.0 * K * L)
    + a * a * a * ((beta0 * beta0 / 6.0) * L * L * L - (0.25 * beta1 + beta0 * K) * L * L);

  // 2. Precision-safe sampling of z = 1 - radfac (avoids 1.0 - radfac == 0 -> NaN!)
  double u = ran->Uniform();
  while (u <= 0.0) u = ran->Uniform();
  double logonemrad = std::log(u) / eta_samp; // ln(1 - radfac), exact to 16 digits!
  double onemrad    = std::exp(logonemrad);   // 1 - radfac
  double radfac     = 1.0 - onemrad;          // x (momentum fraction retained by muon)
  
  // 3. Upgraded NLL radiator beta = 2 * eta_NLL (with correct 1/2 and 1/4 beta0, beta1 factors)
  double beta = 2. * eta_samp;  // was 2*eta_samp but google says that is for both legs
  double eta = 0.5 * beta;

  // 4. Analytic ratio (1 - radfac)^(eta - eta_samp) so pow() never overflows/underflows
  double ratio_pow = 1.;
  //double ratio_pow = std::exp((eta - eta_samp) * logonemrad);
  
  // 5. Soft-dressed LL + singular NLL pole (divided by sampling PDF eta_samp * onemrad^(eta_samp - 1))
  double w_soft = std::exp(eta * (0.75 - eulerconst)) / ROOT::Math::tgamma(1.0 + eta);
  //double prefactor = std::exp(eta * (0.75 - eulerconst)) / ROOT::Math::tgamma(1.0 + eta);
  //double w_soft = ratio_pow * prefactor * eta / eta_samp;
    // * ((eta - 4.0 * a * logonemrad) / eta_samp)
    // * std::exp(-2.0 * a * logonemrad * logonemrad);

  // 6. Hard-collinear LL terms (O(beta), O(beta^2), O(beta^3) from Eq. 67, divided by sampling PDF)
  double logradfac = (onemrad < 1e-6)
    ? (-onemrad * (1.0 + onemrad * (0.5 + onemrad * (1.0 / 3.0 + onemrad * 0.25))))
    : std::log(radfac);
  double lograd_over_z = (onemrad < 1e-6)
    ? (-1.0 - onemrad * (0.5 + onemrad * (1.0 / 3.0 + onemrad * 0.25)))
    : (logradfac / onemrad);

  double hc_1 = -0.25 * beta * (1.0 + radfac);
  double hc_2 = (beta * beta / 32.0) * (-4.0 * (1.0 + radfac) * logonemrad
					- (1.0 + 3.0 * radfac * radfac) * lograd_over_z
					- 5.0 - radfac);
  double Li2_x = TMath::DiLog(radfac); // Exact dilogarithm Li_2(radfac)
  double hc_3 = (beta * beta * beta / 384.0) * (-3.0 * (1.0 + radfac) * (4.0 * logonemrad * logonemrad - PI * PI + 2.0 * Li2_x)
						- 1.5 * (1.0 + 8.0 * radfac + 3.0 * radfac * radfac) * lograd_over_z
						- 6.0 * (radfac + 5.0) * logonemrad
						- 12.0 * (1.0 + radfac * radfac) * logonemrad * lograd_over_z
						+ 0.5 * (1.0 + 7.0 * radfac * radfac) * logradfac * lograd_over_z
						- 0.75 * (13.0 + 5.0 * radfac));
						/*
						-4.0 * (1.0 + radfac) * (3.0 * logonemrad * logonemrad - PI * PI + 6.0 * Li2_z)
						+ 6.0 * (1.0 + 3.0 * radfac * radfac) * logonemrad * lograd_over_z
						- 3.0 * (3.0 + radfac * radfac) * logradfac * lograd_over_z
						- 18.0 * (1.0 + radfac) * logonemrad
						+ 6.0 - 21.0 * onemrad);
						*/
  double w_hc_LL = (onemrad / eta_samp) * (hc_1 + hc_2 + hc_3);

  // 7. Finite O(a) NLL remainder (with fixed (eta+1)^2 and (eta+2)^2 normalization)
  //double c_rem = a * (2.0 / ((eta + 1.0) * (eta + 1.0))
  //			    - 1.0 / ((eta + 2.0) * (eta + 2.0)));
  //double w_nll_rem = ratio_pow * ((a / eta_samp) * (1.0 + radfac) * onemrad * logonemrad
  //				  + (eta / eta_samp) * c_rem);
  double c_rem = -a / (eta + 1.0);
  double w_nll_rem = ratio_pow * ((a / eta_samp) * onemrad + (eta / eta_samp) * c_rem);

  // add pair-production
  double me         = 0.00051099895;
  double Le         = 2.0 * std::log(Qscale / me);
  double z_pair_min = 4.0 * me / Qscale; // 2*m_e / (Qscale/2)
  double deta_pair  = (1.0 / 3.0) * a * a * Le * L;
  double virt_pair = -std::expm1(eta * std::log(z_pair_min));
  double real_pair = (onemrad > z_pair_min) ? 1.0 : 0.0;
  double w_pair    = ratio_pow * (deta_pair / eta_samp) * (real_pair - virt_pair);
  
  QEDweightFadinKuraev = w_soft + w_hc_LL + w_nll_rem + w_pair;

  /*
  double L = 2.0*log(Qscale/pmass);
  // use running alpha
  //double alpha = ((L-1.0)/PI/137.)*(1. + L/(137.*3.*PI));
  // use alpha(0)
  //double alpha = (L-1.0)/PI/137.0 ;
  double alpha = (L-1.0)/PI/134.0 ; // alpha(MJpsi)
  // include e+e- radiation
  // alpha *= 1. + L/(6.*PI*137.);
  double eulerconst = 0.57721566;

  // Precision-safe sampling of z = 1 - radfac (avoids 1.0 - radfac == 0 -> NaN!)
  double u = ran->Uniform();
  while (u <= 0.0) u = ran->Uniform();
  double logonemrad = std::log(u) / alpha; // ln(1 - radfac), exact to 16 digits!
  double onemrad    = std::exp(logonemrad);   // 1 - radfac
  double radfac     = 1.0 - onemrad;          // x (momentum fraction retained by muon)

  //  double alpha_inv = 1.0 / alpha ;
  //double flat = ran->Uniform();
  //double radfac = 1.0 - pow(1.0 - flat,alpha_inv) ;
  //  cout << Qscale << " pmass = " << pmass << " radfac = " << radfac << " " << flat << std::endl;
  //  if (count[0]>600) {cout << count[0] << " " << count[1] << " " << count[2] << " " << count[3] << " " << count[4] << " " << count[5] << " " << count[6] << " " << count[7] << " " << count[8] << " " << count[9] << " " << std::endl;}

  double beta = 2.0*alpha;
  // upgrade to NLL
  //double a = alpha/(2.*PI);
  //double beta0 = -8./3.; // muon and electron loops
  //double beta1 = -8.;
  //double K = -20./9.;
  //beta += a*a*(-beta0*L*L/2. + 2.*K*L) + a*a*a*(beta0*beta0*L*L*L/6. - beta1*L*L/4. - K*beta0*L*L);
  // add photon splitting
  //beta += L*(2*log(Qscale/0.000511)+2*log(Qscale/pmass))/(137*137*PI*PI*3);
  double betaSq = beta*beta;
  // different residue for hard radiation
  //double betaSH = 2.*L/PI/137.;
  //double betaSH = beta;
  //double betaSHSq = betaSH*betaSH;
  //double beta2F1 = betaSq*(L/144. + PI*PI/48. - 9.0/128.0);  // ref? - same as below but 47->27 (L term needs ref)
  //double beta2F1 = (betaSq/48.0)*(L/3.0 + PI*PI - 47.0/8.0); // science pub
  double beta2Ov32 = betaSq/32.0;

  radfac = std::min(radfac,0.9999999999);
  double logradfac = log(radfac);
  //double logonemrad = log(1.-radfac);
  double LO = alpha * pow(1.0-radfac, alpha - 1.0);
  //double LO = alpha*pow(1.0-radfac, alpha - 1.0);
  //double NLLcorr = alpha - 4*a*logonemrad;
  //LO *= NLLcorr*pow(1. - radfac,-2*a*logonemrad);
  
  // PLB 196, 551 (1987), eq 7; Nucl Phys B 357, 390 (1991); arXiv 1912.06823, eq 417
  double NNLObeta2 = -4.0*(1 + radfac)*logonemrad - (1.0 + 3.0*radfac*radfac)*logradfac/(1.0-radfac) - 5.0 - radfac;
  NNLObeta2 *= beta2Ov32;
  // published Fadin Kuraev
  //double NLO = LO * (1.0 + 0.375*beta - beta2F1) - 0.25 * beta * (1.0 + radfac) + NNLObeta2;

  // Fadin Kuraev with soft photon exponentiation
  //double eulerconst = 0.57721566;
  //double NLO = LO * exp(0.375*beta - beta*eulerconst/2.)/(1. - eulerconst*beta/2. + beta*beta*(eulerconst*eulerconst/2. + PI*PI/12.)/4.)
  //- 0.25 * beta * (1.0 + radfac) + NNLObeta2;
  // use ROOT Gamma function
  //double NLO = LO * exp(0.375*beta - beta*eulerconst/2.)/ROOT::Math::tgamma(1. + 0.5 * beta) - 0. * betaSH * (1.0 + radfac) + NNLObeta2;

  // phase space damping
  //double PS = 0.;
  //if ((1 - radfac) > (pmass*pmass)/(3.06969*3.06969)) PS = 1 - (pmass*pmass)/(3.06969*3.06969*(1 - radfac));
  //else PS = 0.;

  double NLO = LO * exp(0.375*beta - beta*eulerconst/2.)/ROOT::Math::tgamma(1. + 0.5 * beta) - 0.25 * beta * (1.0 + radfac);
  NLO += NNLObeta2;

  // Fadin Kuraev to NLL with leading terms and soft photon exponentiation at LO
  //double NLO = LO * (1. + 1. - 1./L - 2.*logonemrad/L) * exp(0.375*beta - beta*eulerconst/2.)/ROOT::Math::tgamma(0.5 + beta) - 0.25 * beta * (1.0 + radfac) + NNLObeta2;

  // N3LO: arXiv 1912.06823, eq 417 (LL to order alpha_s^3), hep-ph/9602351 eq 67
  // approximate dilogarithm for radfac ~ 1
  //double N3LO = (1. + radfac) * (6.*(PI*PI/6. + (1.-radfac)*logonemrad - (1. - radfac)) + 12.*logonemrad*logonemrad - 3.*PI*PI);
  double N3LO = (1. + radfac) * (6.*TMath::DiLog(radfac) + 12.*logonemrad*logonemrad - 3.*PI*PI);
  N3LO += (1.5*(1. + 8.*radfac + 3.*radfac*radfac)*logradfac + 6.*(radfac + 5)*(1. - radfac)*logonemrad 
	   + 12.*(1. + radfac*radfac)*logradfac*logonemrad - 0.5*(1 + 7.*radfac*radfac)*logradfac*logradfac
  	   + 0.25*(39. - 24.*radfac - 15.*radfac*radfac)
	   )/(1. - radfac);   
  N3LO *= -beta*betaSq/384.;

  NLO += N3LO;

  double hard = (onemrad - 0.5) * 0.5 * beta / (L - 1);
  NLO += hard;
  
  // NLL 
  //double NLL = a*pow(1. - radfac,beta)*(-2*(1+radfac*radfac)*logonemrad/(1-radfac)) -
  //2.*a*(2./(beta*beta) - 2./((beta+1)*(beta+1)) + 2./((beta+2)*beta+2))*beta*pow(1-radfac,beta-1);
  //  double NLL = 2*a*(1+radfac)*pow(1-radfac,alpha)*logonemrad +
  //2.*a*(2./((beta/2.+1)*(beta/2.+1)) - 1./((beta/2.+2)*(beta/2.+2))*alpha*pow(1-radfac,beta/2. - 1.);

  //NLO += NLL;
  
  // NNLO: add in gamma* -> ee
  //NLO += 2.*log(Qscale/0.000511)/(PI*PI*137.*137.*3.)*(L*(1+(1-radfac)*(1-radfac))/radfac + (1+radfac*radfac)/(1-radfac));
  
  // extra virtual and soft correction from https://doi.org/10.1007/BF01506543 with logarithmic term from google
  //double NLO = LO * (1.0 + (1.5*L + 2.*PI*PI/3. - 2.)/PI/137.) * (1. + 0.75*beta - beta2F1) - 0.25 * beta * (1.0 + radfac) + NNLObeta2;
  //double expfactor = exp((2.*PI*PI/3. - 2)/PI/137.);
  //double NLO = LO * expfactor * (1.0 + 0.75*beta) - 0.25 * beta * (1.0 + radfac) + NNLObeta2;
  // order alpha
  //double NLO = LO * (1.0 + 0.5 * (0.75-0.57721) * beta) - 0.25 * beta * (1 + radfac);
  // order alpha^2
  //double NLO = LO * (1.0 + 0.5 * (0.75-0.57721) * beta * (1 + beta/2. + 0.25 * (0.75-0.57721) * beta) - 0.25 * beta * (1 + radfac) + NNLObeta2;
  
  QEDweightFadinKuraev = NLO/LO;
  */
  // apply multi-photon phase space factor
  //std::cout << "QED weight: " << QEDweightFadinKuraev << " radfac: " << radfac << " phase space: " << pow(1-radfac,beta) << std::endl;
  //if (radfac < 0.999) QEDweightFadinKuraev *= pow(1-radfac,beta);
  // else QEDweightFadinKuraev *= pow(0.001,beta);
  //std::cout << "QED weight: " << QEDweightFadinKuraev << std::endl;
  
  //  std::cout << " radfac = " << radfac << " QEDweightFadinKuraev = " << QEDweightFadinKuraev << std::endl;

  // calculate NLL / LL weight
  //double NLLtoLL = 1 - (logonemrad + logradfac*(1 + 3.*radfac*radfac)/(2.*(1+radfac*radfac)) + radfac + 5./2.) / L;

  /*
  flat = ran->Uniform();
  double twomoverqsq = 2.*pmass*pmass/Qscale*Qscale;
  double costheta = 1. + twomoverqsq - (2. + moverqsq)*pow(twomoverqsq/(2. + twomoverqsq),flat);
  if (costheta > 1.) costheta = 1.;
  if (costheta < -1.) costheta = -1.;
  double num = 1. + radfac*radfac - twomoverqsq*(1.-radfac)*(1.-costheta);
  double denom = 1. + radfac*radfac;
				       
  double NLLtoLL = num/denom;
  
  QEDweightFadinKuraev *= NLLtoLL;
  */
//require pt>1 after radiation

  double pt = getPt();
  if (radfac*pt<1.0) {radfac=1.0/pt;}

// add radiated photon to cluster, assumed collinear radiation
  
  AddRadiationtoClus((1.0-radfac)*getE(),1.1,phiAtR(1.1), tanAlphaAtR(1.1), zAtR(1.1), zprimeAtR(1.1),yconv,rconv,-1,0.0);

  //curv = curv / radfac ;

  // scale energy, not momentum
  double qoverpt = curv / 0.00211593;
  curv = curv / sqrt(1 - onemrad*(2 - onemrad)*(1 + pmass*pmass*qoverpt*qoverpt/(1 + cott*cott) ));

  return;
}

            // **********************************//
double Helix::phiAtRNBC(double r) {
  // if r> rsolenoid, then helix extrapolation to rsolenoid, then straight line
  const double rsolenoid = 150.001;

  double phi;

  if (r<rsolenoid) {
    phi = helixphiAtRNBC(r);
  }
  else {
    phi = MovePhotonPhi( rsolenoid, r, helixphiAtR(rsolenoid), tanAlphaAtR(rsolenoid) ); 
  }

  if (phi<0.0) {phi += 2*M_PI;}
  if (phi>2*M_PI) {phi -= 2*M_PI;}
  if (phi<0.0) {phi += 2*M_PI;}
  if (phi>2*M_PI) {phi -= 2*M_PI;}
  return phi;
}

            // **********************************//
double Helix::phiAtR(double r) {
  // if r> rsolenoid, then helix extrapolation to rsolenoid, then straight line
  const double rsolenoid = 150.001;

  double phi;

  if (r<rsolenoid) {
    phi = helixphiAtR(r);
  }
  else {
    phi = MovePhotonPhi( rsolenoid, r, helixphiAtR(rsolenoid), tanAlphaAtR(rsolenoid) ); 
  }

  if (phi<0.0) {phi += 2*M_PI;}
  if (phi>2*M_PI) {phi -= 2*M_PI;}
  if (phi<0.0) {phi += 2*M_PI;}
  if (phi>2*M_PI) {phi -= 2*M_PI;}
  return phi;
}

            // **********************************//
double Helix::helixphiAtR(double r) {

  //if the radius asked for is beyond the outermost point of the circle
  //if(r>(1.0/fabs(curv)+fabs(d))) return -999.0;

  // if radius is less than impact parameter, return -999
  if ( r*r < d*d )  {
    if (debugPrintHelix)    std::cout << "helixphiAtR returns -999 because r2<d2" << std::endl;
    return -999.0;
  }
  double a=curv*d*d+curv*r*r+d;
  double b=r*(1.0+2.0*curv*d);
  if(fabs(b)<1.e-10) {
    if (debugPrintHelix)    std::cout << "helixphiAtR returns -999 because b is small" << std::endl;
    return -999.0;
  }
  double arg = a/b;
  if(fabs(arg)>0.999) {
    if (debugPrintHelix)    std::cout << "helixphiAtR returns -999 because |a/b|>0.999" << std::endl;
    return -999.0;
}
  double phi=phi0+myasin(arg);
  if(phi>2.0*M_PI) phi -= 2.0*M_PI;
  if(phi<0.0     ) phi += 2.0*M_PI;
  return phi;
}

            // **********************************//
double Helix::helixphiAtRNBC(double r) {

  //if the radius asked for is beyond the outermost point of the circle
  //if(r>(1.0/fabs(curv)+fabs(d))) return -999.0;

  // if radius is less than impact parameter, return -999
  if ( r*r < nbcd*nbcd )  {
    if (debugPrintHelix)    std::cout << "helixphiAtR returns -999 because r2<d2" << std::endl;
    return -999.0;
  }
  double a=nbcc*nbcd*nbcd+nbcc*r*r+nbcd;
  double b=r*(1.0+2.0*nbcc*nbcd);
  if(fabs(b)<1.e-10) {
    if (debugPrintHelix)    std::cout << "helixphiAtR returns -999 because b is small" << std::endl;
    return -999.0;
  }
  double arg = a/b;
  if(fabs(arg)>0.999) {
    if (debugPrintHelix)    std::cout << "helixphiAtR returns -999 because |a/b|>0.999" << std::endl;
    return -999.0;
}
  double phi=phi0+myasin(arg);
  if(phi>2.0*M_PI) phi -= 2.0*M_PI;
  if(phi<0.0     ) phi += 2.0*M_PI;
  return phi;
}

            // **********************************//
double Helix::zAtR(double r) {
  // if r> rsolenoid, then helix extrapolation to rsolenoid, then straight line
  const double rsolenoid = 150.001;

  double z;

  if (r<rsolenoid) {
    z = helixzAtR(r);
  }
  else {
    z = helixzAtR(rsolenoid) +  zprimeAtR(rsolenoid) * (r-rsolenoid);
  }

  return z;

}
            // **********************************//
double Helix::helixzAtR(double r) {
  double den = 1.0+2.0*curv*d;
  if(fabs(den)<1.e-20) {
    if (debugPrintHelix)    std::cout << "helixzAtR returns -999" << std::endl;
    return -999.0;
  }
  double num = r*r - d*d;
  double arg = num/den;
  if(arg<1.e-20) {
    if (debugPrintHelix)    std::cout << "helixzAtR returns -999" << std::endl;
    return -999.0;
  }
  double z;
  if(fabs(curv)<1.e-20) {
    z = cott*sqrt(arg);
  } else {
    z = (cott/curv)*myasin(curv*sqrt(arg));
  }
  return z0+z;
}

            // **********************************//
double Helix::zAtRNBC(double r) {
  // if r> rsolenoid, then helix extrapolation to rsolenoid, then straight line
  const double rsolenoid = 150.001;

  double z;

  if (r<rsolenoid) {
    z = helixzAtRNBC(r);
  }
  else {
    z = helixzAtRNBC(rsolenoid) +  zprimeAtRNBC(rsolenoid) * (r-rsolenoid);
  }

  return z;

}
            // **********************************//
double Helix::helixzAtRNBC(double r) {
  double den = 1.0+2.0*nbcc*nbcd;
  if(fabs(den)<1.e-20) {
    if (debugPrintHelix)    std::cout << "helixzAtR returns -999" << std::endl;
    return -999.0;
}
  double num = r*r - nbcd*nbcd;
  double arg = num/den;
  if(arg<1.e-20) {
    if (debugPrintHelix)    std::cout << "helixzAtR returns -999" << std::endl;
    return -999.0;
  }
  double z;
  if(fabs(nbcc)<1.e-20) {
    z = nbct*sqrt(arg);
  } else {
    z = (nbct/nbcc)*myasin(nbcc*sqrt(arg));
  }
  return z0+z;
}

            // **********************************//
double Helix::tanAlphaAtR(double r) {

  const double rsolenoid = 150.001;
  double num;
  double absd0 = fabs(d);

  if (r < absd0 + 0.01) {
    num = 10 * ( helixphiAtR(absd0 + 0.001) - helixphiAtR(absd0) );
  }    
  else if (r<rsolenoid) {
    num = helixphiAtR(r+0.005) - helixphiAtR(r-0.005);
  }
  else {
    num = helixphiAtR(rsolenoid+0.005) - helixphiAtR(rsolenoid-0.005);
  }

  if(num> M_PI) num -= 2.0*M_PI;
  if(num<-M_PI) num += 2.0*M_PI;
  return r*num/0.01;
}

            // **********************************//
double Helix::tanAlphaAtRNBC(double r) {

  const double rsolenoid = 150.001;
  double num;
  double absd0 = fabs(nbcd);

  if (r < absd0 + 0.01) {
    num = 10 * ( helixphiAtRNBC(absd0 + 0.001) - helixphiAtRNBC(absd0) );
  }    
  else if (r<rsolenoid) {
    num = helixphiAtRNBC(r+0.005) - helixphiAtRNBC(r-0.005);
  }
  else {
    num = helixphiAtRNBC(rsolenoid+0.005) - helixphiAtRNBC(rsolenoid-0.005);
  }

  if(num> M_PI) num -= 2.0*M_PI;
  if(num<-M_PI) num += 2.0*M_PI;
  return r*num/0.01;
}

            // **********************************//
double Helix::zprimeAtR(double r) {

  const double rsolenoid = 150.001;
  double num;

  if (r < fabs(d) + 0.1) {
    num = 0.1 * cott;
  }
  else if (r<rsolenoid) {
    num = helixzAtR(r+0.05) - helixzAtR(r-0.05);
  }
  else {
    num = helixzAtR(rsolenoid+0.05) - helixzAtR(rsolenoid-0.05);
  }

  return num/0.1;
}


            // **********************************//
double Helix::zprimeAtRNBC(double r) {

  const double rsolenoid = 150.001;
  double num;

  if (r < fabs(nbcd) + 0.1) {
    num = 0.1 * nbct;
  }
  else if (r<rsolenoid) {
    num = helixzAtRNBC(r+0.05) - helixzAtRNBC(r-0.05);
  }
  else {
    num = helixzAtRNBC(rsolenoid+0.05) - helixzAtRNBC(rsolenoid-0.05);
  }

  return num/0.1;
}

            // **********************************//
double Helix::SecOmegaAtR(double r) {
  double zprime = zprimeAtR(r);
  double rphiprime = tanAlphaAtR(r);
  return sqrt (1.0 + zprime*zprime + rphiprime*rphiprime); 
}
/*

void Helix::moveToR(double r) {
  pp.r =  r;
  pp.phi =  phiAtR(r);
  pp.z =  zAtR(r);
}


void Helix::moveToZ(double z) {
  double arg = (curv/cott)*(z-z0);
  if(fabs(arg)>M_PI/2.0) {
    pp.r = -1;
    pp.z = -999.0;
    return;
  }
  double l = sin(arg)/curv;
  double rsq = l*l*(1+2*curv*d) + d*d;
  if(rsq<1.0) {
    pp.r = -1;
    pp.z = -999.0;
    return;
  }
  pp.r = sqrt(rsq);
  pp.phi = phiAtR(pp.r);
  pp.z = z;
}
*/
         // **********************************//
/*
double Helix::sigmaD0AtR(double r) {
  //compute the uncertainty on the r-phi drection at radius r
  //use phi=phi0+asin(a/b) formula and propagate uncertainties

  //if the radius asked for is beyond the outermost point of the Helix
  //assuming d is small so sign doesn't matter
  if(r>(1.0/fabs(curv)-fabs(d))) {
    return -1.0;
  };

  //The transformation from one radius to another
  //- this hasn't been checked for sign errors
  //znew=zold+cott*r
  //cott=cott
  //c=c
  //phi=phi0+myasin( ()/() )
  //d0_new is not well defined!

  HepMatrix D(1,5);     // the derivatives of phi wrt d,phi,c
  //eventually can change this method to a use a d,phi,c submatirx
  //Matrix C3(3,3);  // the submatrix of d, phi, c
  double a=curv*d*d+curv*r*r+d;
  double b=r*(1.0+2.0*curv*d);
  double e=a/b;
  double f=1.0/sqrt(1.0-e*e);
  D(0,0)=f*( (-a/(b*b))*( 2.0*r*curv     ) +
	   (  1.0/b )*( 2.0*curv*d+1.0 ) );
  D(0,2)=f*( (-a/(b*b))*( 2.0*r*d ) +
	   (  1.0/b )*( d*d+r*r ) );
  D(0,1)=1.0; // wrt phi0

  D(0,3)=0.0; // cott and z dependence is zero
  D(0,4)=0.0;

  HepMatrix Sigmadsq=(D.T()*(*cov))*D;
  double sigmadsq=Sigmadsq(1,1);
  //D=D.T()*(*cov);

  return r*sqrt(sigmadsq);
}
*/

//subtract this helix from a hit
/*
Hit* Helix::subtractHit(Hit* h) {
  Hit* h2;

  Layer* lpt=h->laypt;
  double psi;
  psi=lpt->getPsi();

  h2=(Hit*) malloc(sizeof(Hit));
  SpacePoint p=pointAtR(h->r);
  h2->r=h->r;
  h2->phi=h->phi-(p.phi - psi*p.z);
  h2->phi0=h->phi0-(p.phi - psi*p.z);
  h2->z=h->z-p.z;
  h2->z0=h->z0-p.z;
  h2->sigmax=h->sigmax;
  h2->sigmaz=h->sigmaz;
  h2->laypt=h->laypt;
  return h2;
};
*/

void Helix::print() {
  std::ios_base::fmtflags iflsave = std::cout.flags(std::ios::showpoint|std::ios::fixed);
  int ipre = std::cout.precision(5);

  std::cout << "    d      phi0       curv       cott         z0          pt" 
       << std::endl;
  std::cout << std::setw(10) << std::setprecision(6) <<  d 
       << std::setw(10) << std::setprecision(6) <<  phi0 
       << std::setw(12) << std::setprecision(8) <<  curv 
       << std::setw(10) << std::setprecision(4) <<  cott 
       << std::setw(10) << std::setprecision(5) <<  z0 
       << std::setw(10) << std::setprecision(5) 
       << (fabs(curv)>1.0e-10 ?  0.00211593/curv : 0.0) << std::endl;

 std::cout.flags(iflsave);
 std::cout.precision(ipre);
}
