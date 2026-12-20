#include <iostream>
#include <iomanip>
#include "TMatrix.h"
#include "TVector.h"
#include "CotHit.hh"
#include "Det.hh"
#include "Track.hh"
#include "TrackFitter.hh"

//*************************************************//
//modes: 0 = 3-D, 1=2-D, 2=5-D, 3 = 5+field
// assumes pre is a good precursor
void TrackFitter::plainCotFit(Track& trk, Helix& pre, int mode, bool bc, bool ht) {

  if (mode >= 0) {
    // new code for hit dropping -- Chris 10/21/05
    subFit(trk, pre, mode, false, ht);

    std::vector<double> res = trk.getResiduals(det);

    CotHit* hits = trk.getHits();
    
    for(unsigned int i=0; i<res.size(); i++) {
      if (fabs(res[i]) > 0.06) 
	hits[i].wirePos.r = -1.0;
    }
    // end new code for hit dropping 
    
    // AVK 23 January 2014, add final NBC fit for saving NBC parameters
    subFit(trk, pre, mode, false, ht);
    
    // AVK, 23 January 2014, do it again only if beam-constraint is requested
    if (bc) subFit(trk, pre, mode, bc, ht);
  }

  //  if (mode == -1 && bc) { // do this every time
    std::vector<double> res = trk.getResiduals(det);
    CotHit* hits = trk.getHits();

    for(int i=0; abs(i)<res.size(); i++) {
      if (fabs(res[i]) > 0.03)
        hits[i].hitNoMissAl = -888.;
      //hits[i].wirePos.r = -1.0;
    }
    subFit(trk, pre, -2, bc, ht);
    //}

  // copy mass from gen to fit
  //  double m = trk.getGenHelix()->getMass();
  //  trk.getFitHelix()->setMass(m);

  // iteration can be installed here

  //Helix pre2 = *trk.getFitHelix();
  //subFit(trk, pre2, mode, bc);

  //Helix pre3 = *trk.getFitHelix();
  //subFit(trk, pre3, mode, bc);

  // add hook for curvature corrections: AVK and OSC, 30 september 2006  
  // this allows to propagate systematic due to curvature corrections
  bool makeCurvCorr = false;
  if (makeCurvCorr) {
    double c,t,p;
    c = trk.getFitHelix()->getCurv();
    t = trk.getFitHelix()->getCott();
    p = trk.getFitHelix()->getPhi0();
    //    c -= 0.000074 * t * 0.00211593; // fudge is taken as full size of the term linear in CotTheta
    //c -= 0.0001 * sin(p+0.1) * 0.00211593; // fudge is taken as full size of the sin(phi) term
    //    c += 0.00027 * sin(3*p+0.5) * 0.00211593; // fudge is taken as full size of the sin(3phi) term
    trk.getFitHelix()->setCurv(c);
    
    //    t += 0.0006; // 3sigma of BC Upsilon measurement, CDF note 10106, AVK 13 August 2011
    //    trk.getFitHelix()->setCott(t);
  }
}

void TrackFitter::subFit(Track& trk, Helix& pre, int mode, bool bc, bool ht) {

  static int nprint=0;
  bool fitOK = false;

  int npar;
  switch(mode) {
  case -2:   npar = 5; break;
  case 0:   npar = 3; break;
  case 1:   npar = 2; break;
  case 2:   npar = 5; break;
  case 3:   npar = 7; break;
  case 4:   npar = 6; break;
  default:  npar = 0;   break;
  }

  //set up transport matix
  const int nWiresPerSL = 12;
  int nfhit = 0;
  int nStereoHit = 0;
  int nAxialHit = 0;
  CotHit* hits = trk.getHits();
  for(int i=0; i<96; i++) {
    //    cout << i << " hits[i].wirePos.r = " << hits[i].wirePos.r << endl;
    if(hits[i].wirePos.r >0.0 && (mode > 0 || hits[i].hitNoMissAl != -888.)) {
      nfhit++;
      int nSL = i/nWiresPerSL;
      if (nSL%2 == 0) nStereoHit++;
      else nAxialHit++;
    }
  }

  if (nfhit > 29 && nStereoHit>nStereoHitCut && nAxialHit>nAxialHitCut) {
    // Chris: do track fit iff 30 hits in COT fiducial region
    // AVK 24 August 2009, add axial and stereo hit cuts

    if(bc) nfhit++;  // beam constraint measurement
    else if (ht) {
      nfhit++;
    }

  // order: phi,curv,d,z,cot
  TMatrix CI(nfhit,nfhit);  // hit covariance matrix inverted - no correlations
  TMatrix T(nfhit,npar);   // transport
  TVector X(nfhit); // matrix of measurements

  double r,dphi,alp;

  int ipt = 0;
  for(int ii=0; ii<96; ii++){
    r = hits[ii].wirePos.r;
    if(r>0.0 && (mode > 0 || hits[ii].hitNoMissAl != -888.)) {
      alp = det->getStereo(ii);

      //derivatives:
      double ppd = pre.getD();
      double ppc = pre.getCurv();  
      if(fabs(ppc)<1.0e-20) ppc=1.0e-20;
      double a = ppc*ppd*ppd+ppc*r*r+ppd;
      double b = r*(1+2*ppc*ppd);
      double dpda = 1.0/(b*sqrt(1.0-(a/b)*(a/b)));
      double dpdb = dpda*(-a/b);
      double dpdd = dpda*(1+2*ppc*ppd) + dpdb*(2*r*ppc);
      double dpdc = dpda*(ppd*ppd+r*r) + dpdb*(2*r*ppd);

      double zHitPre = pre.zAtR(r);
      dphi = hits[ii].wirePos.phi + alp*zHitPre/r - pre.phiAtR(r);
      if(dphi> M_PI) dphi -= 2*M_PI;
      if(dphi<-M_PI) dphi += 2*M_PI;

      X(ipt) = dphi*r + hits[ii].hit;

      if(mode==0) {  // d,phi,c
	T(ipt,0) = 1.0;
	T(ipt,1) = r;
	T(ipt,2) = r*r;
      }
      if(mode==1) {  // phi,c
	T(ipt,1) = r;
	T(ipt,2) = r*r;
      }
      if(abs(mode)==2 || mode==3 || mode==4) {  // d,phi,c,cott,z
	//T(ipt,0) = 1.0;
	T(ipt,0) = r*dpdd;
	T(ipt,1) = r;
	//T(ipt,2) = r*r;
	T(ipt,2) = r*dpdc;
	//T(ipt,3) = -alp*r;
	T(ipt,3) = -alp*asin(ppc*sqrt((r*r-ppd*ppd)/(1+2.0*ppc*ppd)))/ppc;
	T(ipt,4) = -alp;
      }
      if(mode==3) {  // sin(dphi) and cos(dphi) terms
	float pc = pre.getCurv();
	T(ipt,5) = asin(pc*r)*r;
	T(ipt,6) = asin(pc*r)*sqrt(1.0-(pc*pc*r*r))/pc;
      }
      if(mode==4) {  // cos(dphi) term only
	float pc = pre.getCurv();
	T(ipt,5) = asin(pc*r)*sqrt(1.0-(pc*pc*r*r))/pc;
      }

      //      CI(ipt,ipt) = 1.0/(hits[ii].sigma*hits[ii].sigma);
      CI(ipt,ipt) = 1.0/(0.014*0.014); // Chris says constant resolution assumed in data track fitting of 140 microns
      ipt++;
    }
  } // end hit loop

  // now add in beam constraint
  if(bc) {
    for(int i=0; i<npar; i++) T(ipt,i) = 0.0;
    X(ipt) = -pre.getD();    // beam constrain to 0,0
    //    std::cout << -10000*beamSpotD0 << " " << 10000*pre.getD() << " " <<10000*( -beamSpotD0 - pre.getD() )<< std::endl;
    T(ipt,0) = 1.0;  // beam constraint only predicts d
    CI(ipt,ipt) = 1.0/beamVariance(pre.getZ0());  
    ipt++;
    //    printf("bc is set \n");
  } else {
    if (ht) {
      for(int i=0; i<npar; i++) T(ipt,i) = 0.0;
      X(ipt) = -pre.getD();    // beam constrain to 0,0
      T(ipt,0) = 1.0;  // beam constraint only predicts d
      CI(ipt,ipt) = 1.0/(0.035*0.035);
      ipt++;
    }
  }

  // transport * hit covariance inverted
  TMatrix TC(T,TMatrix::kTransposeMult,CI);

  // error matrix inverted
  TMatrix HI(TC, TMatrix::kMult, T);

  // create a new vector by copying the measurement vector, X
  TVector V(X);
  // multiply mesurement vector by transport
  V *= TC;

  // the fit parameter error matrix
  TMatrix* pH = new TMatrix(TMatrix::kInverted, HI);

  // find the fit results
  TVector tpar(V);
  tpar *= *pH;

  double d=0,p=0,c=0,t=0,z=0;
  switch(mode) {
  case -2:
    d = tpar(0); p = tpar(1); c = tpar(2); t=tpar(3); z=tpar(4);
    break;
  case 0:
    d = tpar(0); p = tpar(1); c = tpar(2); t=0; z=0;
    break;
  case 1:
    d = 0; p = tpar(0); c = tpar(1); t=0; z=0;
    break;
  case 2:
    d = tpar(0); p = tpar(1); c = tpar(2); t=tpar(3); z=tpar(4);
    break;
  case 3:
    d = tpar(0); p = tpar(1); c = tpar(2); t=tpar(3); z=tpar(4);
    break;
  case 4:
    d = tpar(0); p = tpar(1); c = tpar(2); t=tpar(3); z=tpar(4);
    break;
  }

  // the fit was for the difference from the precursor track,
  // now add backin the precursor
  d+=pre.getD();
  p+=pre.getPhi0();
  c+=pre.getCurv();
  t+=pre.getCott();
  z+=pre.getZ0();

  if (mode > 0) {
    // put the results back in the track
    trk.getFitHelix()->setHelix(d,p,c,t,z);
    
    if(mode==3) {
      trk.setFieldSlope(tpar(5),tpar(6));
    }
    if(mode==4) {
      trk.setFieldSlope(0.0,tpar(5));
    }
    
    trk.setCov(pH);

    // compute chi**2 and nTransitions, also save NBC impact parameter, AVK 23 January 2014
    double chi2=0;
    int nTransitions = 0;
    if(true) {
      TVector dx(tpar);
      dx *= T;
      dx -= X;
      chi2 = dx*dx;
      chi2 *= 1.0/(0.0147*0.0147);
      Int_t nHits = dx.GetNoElements();
      //    std::cout << " nHits = " << nHits << std::endl;
      for(int hit=1; hit<nHits; hit++) {
	//      std::cout << hit << " hit residual (microns) = " << int(10000.0*dx[hit]) << std::endl;
	if (dx[hit]*dx[hit-1]<0.0000035) nTransitions++;
      }
      //    std::cout << " nTransitions = " << nTransitions << std::endl;
    }
    trk.setChi2(chi2);
    if (!bc) {
      trk.setNBCChi2(chi2);
      trk.setTransitions(nTransitions);
      double nbcd = trk.getFitHelix()->getD();
      trk.getFitHelix()->setNBCD(nbcd);
      double nbcc = trk.getFitHelix()->getCurv();
      trk.getFitHelix()->setNBCCurv(nbcc);
      double nbcp = trk.getFitHelix()->getPhi0();
      trk.getFitHelix()->setNBCPhi0(nbcp);
      double nbct = trk.getFitHelix()->getCott();
      trk.getFitHelix()->setNBCCott(nbct);
      double nbcz = trk.getFitHelix()->getZ0();
      trk.getFitHelix()->setNBCZ0(nbcz);
    }
  } else if (mode == -2) {
    trk.getFitHelix()->setFinalD(d);
    trk.getFitHelix()->setFinalCurv(c);
    trk.getFitHelix()->setFinalPhi0(p);
    trk.getFitHelix()->setFinalCott(t);
    trk.getFitHelix()->setFinalZ0(z);
  }
  if(nprint<1) {
    printf("\n");
    for(int i=0;i<npar;i++) {
      for(int j=0;j<npar;j++) {
	printf(" %8.4f",HI(i,j)/sqrt(HI(i,i)*HI(j,j)));
      }
      printf("\n");
    }
  }
  nprint++;
  fitOK = true;
  } 
  else {
    // Chris: dont do fit, save generator-level parameters as default fit output
    //trk.getFitHelix()->setHelix(pre.getD(),pre.getPhi0(),pre.getCurv(),pre.getCott(),pre.getZ0());
    //std::cout << "fit failed! " << nStereoHit << " " << nAxialHit << " " << nfhit << std::endl;
     trk.getFitHelix()->setHelix(-99.,-99.,-99.,-99.,-99.);
  }  

  // counts hits in each Superlayer, AVK 20 August 2009
  int nHitsSL[8];
  for(int i=0; i<8; i++) {
    nHitsSL[i] = 0;
  }

  for(int i=0; i<96; i++) {
    int nSL = i/nWiresPerSL;
    if(hits[i].wirePos.r >0.0) nHitsSL[nSL]++;
  }

  int nAxialSLpass = 0;
  int nStereoSLpass = 0;
  // require at least 6 hits per superlayer
  for(int i=0; i<4; i++) {
    if(nHitsSL[2*i] >5) nStereoSLpass++;
    if(nHitsSL[2*i+1] >5) nAxialSLpass++;
  }

  // AVK add chi2 and Transitions cuts for Decays in Flight (DIF), 11 August 2016
  int ncothit = trk.getNHits();
  float chi2dof = trk.getNBCChi2()/float(ncothit-5);
  float nTransitions = float(trk.getTransitions())+0.1;
  trk.passDIFCuts = ( (chi2dof<chi2CutMax) && (nTransitions > (transitionsCut+2.0*chi2dof) ) );

  trk.passHitCuts = (fitOK && (nAxialSLpass>nAxialSLCut) && (nStereoSLpass>nStereoSLCut));

}

//*************************************************//
double TrackFitter::beamVariance(double z) {
  // return the variance of the beam spot for use as weight in track fitting beam constraint 

  // this gives a fixed 30 micron sigma
  const double beamSpotSigma = 0.0030; // 30um beam constraint
  const double beamSpotVariance = beamSpotSigma*beamSpotSigma; 
  double beamVar = beamSpotVariance;

  // this returns a z-vertex dependent sigma, sum of two components
  // a beamline fitting error component and an  intrinsic beam profile component

 // statistical errors on beam position fit
  const double sqrtFitCov00 = 0.00087;
  const double sqrtFitCov22 = sqrtFitCov00*0.05;

  const double fitCov00 = sqrtFitCov00 * sqrtFitCov00;
  const double fitCov22 = sqrtFitCov22 * sqrtFitCov22;

  const double fitCov = fitCov00 + z*z*fitCov22;

  // beam profile parameters
  const double emittance = 1.26e-7;
  const double betaStar = 38.6;

  const double beamVar0 = fitCov + emittance*(betaStar + 14.2*14.2/betaStar);

  const double yplus =  fitCov + emittance*(betaStar + 13.2*13.2/betaStar);
  const double yminus =  fitCov + emittance*(betaStar + 15.2*15.2/betaStar);
  const double beamVar1 = (yplus - yminus)/2.;
  const double beamVar2 = yplus - beamVar0 - beamVar1;

  beamVar = beamVar0 + z*(beamVar1 + z*beamVar2);

  //  std::cout << "z = " << z << " beamSigma (microns) = " << 10000.0*sqrt(beamVar) << std::endl;
  
  return beamVar;
}


