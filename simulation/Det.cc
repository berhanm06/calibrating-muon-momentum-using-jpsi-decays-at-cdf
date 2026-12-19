
#include <cmath>
#include <iostream>
#include <iomanip>
#include "TRandom.h"
#include "CotHit.hh"
#include "Det.hh"

Det::Det()
{
  wireDr = new double*[96];  // misalignment in r direction in cm 
  wireDp = new double*[96];  // in phi direction in cm 
  wireSp = new double*[96];  // slope  d_phi/d_z       
  wireSr = new double*[96];  // slope  d_r/d_z 
  wireSg = new double*[96]; 
  for (int i=0; i<96; ++i) {
    wireDr[i] = new double[500];
    wireDp[i] = new double[500];
    wireSp[i] = new double[500];
    wireSr[i] = new double[500];
    wireSg[i] = new double[500];
  }
}
Det::~Det()
{
  for (int i=0; i<96; ++i) {
    delete [] wireDr[i];
    delete [] wireDp[i];
    delete [] wireSp[i];
    delete [] wireSr[i];
    delete [] wireSg[i];
  }
  delete [] wireDr;
  delete [] wireDp;
  delete [] wireSp;
  delete [] wireSr;
  delete [] wireSg;
}

void Det::init(){

  //float dc = 1.71;     // nominal cm between wires in phi direction - 
  for(int il=0; il<8; il++) {
    //float r0 = 46+float(131-46)*il/8.0; // modified for more accurate SL r CH 2/05
    float r0 = 46.7+float(129.1-46.7)*il/7.0; // also fix bug in chamber radius CH
    std::cout << r0 << std::endl;
    float angle = 0;
    if(il%2==0) {
      angle = 0.0349;
      if(il==2 || il== 6) angle = -0.0349;
    }
    for(int i=0; i<12; i++) {
      int ipt = il*12+i;
      //rad0[ipt] = r0 + 0.76*float(i-6); // wire spacing too large CH 2/05 (should be 0.7112 cos 35)
      rad0[ipt] = r0 + 0.58*float(i-6+0.5);
      if (il == 0)
	ncell[ipt] = 168;
      else
	ncell[ipt] = 192 + 48*(il-1);
      //ncell[ipt] = int(2*M_PI*r0/dc); // use actual # cells CH 2/05
      dphil[ipt] = 2*M_PI/double(ncell[ipt]);
      ster[ipt] = angle;
      // test modification of stereo angle
      //ster[ipt] *= 0.98;
    } 
  }
  for(int i=0; i<96; i++) {
    for(int j=0; j<500; j++) {
      wireDr[i][j] = 0.0;
      wireDp[i][j] = 0.0;
      wireSr[i][j] = 0.0;
      wireSp[i][j] = 0.0;
      wireSg[i][j] = 0.0;
    }
  }

}

void Det::misAlignWire(int mode) {
  if(mode<=0) return;
  if(mode==1) {     // random misalignments of wires
  // size of misalignment in cm
    float dr = 0.0200; 
    float dp = 0.0200; 
    for(int i=0; i<96; i++) {
      for(int j=0; j<500; j++) {
	wireDr[i][j] = dr*ran->Gaus();
	wireDp[i][j] = dp*ran->Gaus();
      }
    }
  } //end if mode=1
  if(mode==2) {     // sag
  // size of misalignment in cm
    float ds = 0.0250;
    for(int i=0; i<96; i++) {
      for(int j=0; j<500; j++) {
	wireSg[i][j] = ds;
      }
    }
  } //end if mode=2
}

SpacePoint Det::getWire(int l, int w){
  double phi0 = (w+0.5)*dphil[l];
  if(phi0<0.0) phi0 += 2*M_PI;
  if(phi0>2.0*M_PI) phi0 -= 2*M_PI;
  return SpacePoint(rad0[l],phi0,0.0);
}

//SpacePoint Det::getWire(int l, int w, double z){
//  double phi0 = (w+0.5)*dphil[l]+ster[l]*z/rad0[l];
//  if(phi0<0.0) phi0 += 2*M_PI;
//  if(phi0>2.0*M_PI) phi0 -= 2*M_PI;
//  return SpacePoint(rad0[l],phi0,z);
//}

void Det::print() {
  std::ios_base::fmtflags iflsave = std::cout.flags(std::ios::showpoint|std::ios::fixed);
  int ipre = std::cout.precision(5);
  std::cout << " Det:   radius      nCell       dPhi  " << std::endl;
  for(int i=0; i<96; i++) {
    std::cout << std::setw(3) << i 
	 << std::setw(10) << std::setprecision(4) << rad0[i] << " "
	 << std::setw(10) << std::setprecision(4) << ncell[i] << " "
	 << std::setw(10) << std::setprecision(5) << dphil[i] << std::endl;
  }
 std::cout.flags(iflsave);
 std::cout.precision(ipre);
}






