
#include <iostream>
#include <iomanip>
#include "Track.hh"

void Track::print() {
  genHelix.print();
  fitHelix.print();  

  std::ios_base::fmtflags iflsave = std::cout.flags(std::ios::showpoint|std::ios::fixed);
  int ipre = std::cout.precision(5);
  std::cout << "        hitTrue    hit         r         phi" << std::endl;
  for(int i=0; i<96; i++) {
    std::cout << std::setw(3) << i 
	 << std::setw(10) << std::setprecision(4) << hits[i].hitTrue << " "
	 << std::setw(10) << std::setprecision(4) << hits[i].hit << " "
	 << std::setw(10) << std::setprecision(5) << hits[i].trkPos.r << " "
	 << std::setw(10) << std::setprecision(5) << hits[i].trkPos.phi << std::endl;
  }
 std::cout.flags(iflsave);
 std::cout.precision(ipre);
};

            // **********************************//

void Track::makeCoordatMuon(int genrec) {

  bool usebc = true;
  Helix& h = *(getFitHelix()); 
  if (genrec==0) { h = *(getGenHelix()); }
  if (genrec==2) usebc = false;

  const double rsolenoid = 150.001;
  const double rmuon = 347.0;
  const double XofMuon = 347.0;
  const double YofMuon = 347.0;

  double PhiatSolenoid = usebc ? h.phiAtR(rsolenoid) : h.phiAtRNBC(rsolenoid);
  double tanalpha = usebc ? h.tanAlphaAtR(rsolenoid) : h.tanAlphaAtRNBC(rsolenoid);
  double PhiofLine = PhiatSolenoid + atan ( tanalpha ); 

  double XatSolenoid = rsolenoid * cos ( PhiatSolenoid ) ;
  double Xprime = cos (PhiofLine);
  if (fabs(Xprime)<0.000001) {Xprime = 0.000001;}

  double YatSolenoid = rsolenoid * sin ( PhiatSolenoid ) ;
  double Yprime = sin (PhiofLine);
  if (fabs(Yprime)<0.000001) {Yprime = 0.000001;}

  double phinearmu = PhiatSolenoid + tanalpha * (rmuon-rsolenoid) / rmuon;
  if (phinearmu<0.0) {phinearmu += 2*M_PI;}
  if (phinearmu>2*M_PI) {phinearmu -= 2*M_PI;}
  double xnearmu = rmuon * cos (phinearmu);
  double ynearmu = rmuon * sin (phinearmu);
  double xmuon = XofMuon;
  if (xnearmu<0) {xmuon = - XofMuon;}
  double ymuon = YofMuon;
  if (ynearmu<0) {ymuon = - YofMuon;}
  
  double XatMuonPredicted = XatSolenoid + Xprime * (ymuon-YatSolenoid)/Yprime ;
  double YatMuonPredicted = YatSolenoid + Yprime * (xmuon-XatSolenoid)/Xprime ;

  YatMuon = YatMuonPredicted;
  XatMuon = xmuon;
  if ( fabs(YatMuon) > fabs(YofMuon) ) {
    XatMuon = XatMuonPredicted;
    YatMuon = ymuon;
  }

  double RatMuon = sqrt ( XatMuon*XatMuon + YatMuon*YatMuon ) ;
  ZatMuon = usebc ? h.zAtR(RatMuon) : h.zAtRNBC(RatMuon);

  if (fabs(XatMuon)<0.000001) {XatMuon = 0.000001;}
  PhiatMuon = atan2(YatMuon,XatMuon);
  if (PhiatMuon<0) PhiatMuon += 2*M_PI;
  if (PhiatMuon>2*M_PI) PhiatMuon -= 2*M_PI;

  //  cout << XatMuon << " " << YatMuon << " " << ZatMuon << " " << PhiatMuon << std::endl;

};

void Track::makeCoordatCal(int genrec) {

  Helix& h = *(getFitHelix()); 
  if (genrec==0) { h = *(getGenHelix()); }

  const double rsolenoid = 150.001;
  const double rcal = 184.0;

  double PhiatSolenoid = h.phiAtR(rsolenoid);
  double tanalpha = h.tanAlphaAtR(rsolenoid);
  //  cout << tanalpha << " " << PhiatSolenoid << " " << genrec << std::endl;

  //  PhiatCal = PhiatSolenoid + tanalpha * (rcal-rsolenoid) / rcal;
  
  double cotalpha = 1.0 / tanalpha;
  double a = cotalpha*cotalpha + 1.0;
  double b = 2.0 * rsolenoid * cotalpha / rcal;
  double c = rsolenoid / rcal;
  c = c*c - 1.0;
  double u = ( -b + sqrt ( b*b - 4.0 * a * c ) ) / (2.0 * a) ;
  if (b<0.0) { u = ( -b - sqrt ( b*b - 4.0 * a * c ) ) / (2.0 * a) ; }
  PhiatCal = PhiatSolenoid + asin ( u ) ;
 
  if (PhiatCal<0.0) {PhiatCal += 2*M_PI;}
  if (PhiatCal>2*M_PI) {PhiatCal -= 2*M_PI;}

  ZatCal = h.zAtR(rcal);

  //  cout << PhiatSolenoid << " " << tanalpha << " " << PhiatCal << " " << std::endl;

};


std::vector<double> Track::getResidualsFinal(Det* det) {

  double r,dphi,alp,res,zHit,phi;

  CotHit* hits = getHits();
  Helix&  fit = *(getFitHelix());

  std::vector<double> residuals;

  for(int i=0; i<96; i++) {
    r = hits[i].wirePos.r;
    bool droppedHit = (hits[i].hitNoMissAl == -888.);
    if(r>0.0 && !droppedHit) {
 
      alp = det->getStereo(i);

      double zHit = -999.;
      double d0 = fit.getFinalD();
      double curv = fit.getFinalCurv();
      double cott = fit.getFinalCott();
      double den = 1.0+2.0*curv*d0;
      if(fabs(den)>1.e-20) {
	double num = r*r - d0*d0;
	double arg = num/den;
	if(arg>1.e-20) {

	  double z;
	  if(fabs(curv)<1.e-20) {
	    z = cott*sqrt(arg);
	  } else {
	    z = (cott/curv)*asin(curv*sqrt(arg));
	  }
	  zHit = fit.getFinalZ0()+z;
	}
      }

      double phi = -999.;
      double a=curv*d0*d0+curv*r*r+d0;
      double b=r*(1.0+2.0*curv*d0);
      if(fabs(b)>1.e-10) {
	double arg = a/b;
	if(fabs(arg)<0.999) {
	  
	  phi=fit.getFinalPhi0()+asin(arg);
	  if(phi>2.0*M_PI) phi -= 2.0*M_PI;
	  if(phi<0.0     ) phi += 2.0*M_PI;
	}
      }

      dphi = hits[i].wirePos.phi + alp*zHit/r - phi;
      if(dphi> M_PI) dphi -= 2*M_PI;
      if(dphi<-M_PI) dphi += 2*M_PI;
      res = dphi*r + hits[i].hit;

      residuals.push_back(res);
    } else {
      residuals.push_back(-999.);
    }
  }
  return residuals;
}

std::vector<double> Track::getResiduals(Det* det) {

  double r,dphi,alp,res,zHit,phi;

  CotHit* hits = getHits();
  Helix&  fit = *(getFitHelix());

  std::vector<double> residuals;

  for(int i=0; i<96; i++) {
    r = hits[i].wirePos.r;
    if(r>0.0) {
      alp = det->getStereo(i);
      zHit = fit.zAtR(r);
      phi = fit.phiAtR(r);
      dphi = hits[i].wirePos.phi + alp*zHit/r - phi;
      if(dphi> M_PI) dphi -= 2*M_PI;
      if(dphi<-M_PI) dphi += 2*M_PI;
      res = dphi*r + hits[i].hit;

      residuals.push_back(res);
    } else {
      residuals.push_back(-999.);
    }
  }
  return residuals;
}
