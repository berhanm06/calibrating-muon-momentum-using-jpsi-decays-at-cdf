
#ifndef DET_HH
#define DET_HH (1)

#include "SpacePoint.hh"
#include "Math/Math.h"

class TRandom;


class Det {

public:
  Det();
  ~Det();
  void init();
  void misAlignWire(int mode);
  void print();

  double getRadius(int l) { return rad0[l]; }
  int    getNCell(int l)  { return ncell[l]; }
  double getDPhiL(int l)  { return dphil[l]; }
  double getStereo(int l)  { return ster[l]; }
  bool   isStereo(int l)  { return int(l/12)%2 == 0; }
  double getDr(int l, int w) { return wireDr[l][w]; }
  double getDp(int l, int w) { return wireDp[l][w]; }
  double getSr(int l, int w) { return wireSr[l][w]; }
  double getSp(int l, int w) { return wireSp[l][w]; }
  double getSg(int l, int w) { return wireSg[l][w]; }
  // wire position as fcn(z), without misalignments
  SpacePoint getWire(int l, int w);

private:
  double rad0[96];   // nominal radius of a layer
  int    ncell[96];  // number of cells in layer
  double dphil[96];  // delta phi between wire in a layer
  double ster[96];   // stereo angle 
  /*
  double wireDr[96][500];  // misalignment in r direction in cm
  double wireDp[96][500];  // in phi direction in cm
  double wireSp[96][500];  // slope  d_phi/d_z
  double wireSr[96][500];  // slope  d_r/d_z
  double wireSg[96][500];  // sag as cm droop in center (0.0250 nominal)
  */
  TRandom* ran;
  double **wireDr;  // misalignment in r direction in cm 
  double **wireDp;  // in phi direction in cm
  double **wireSp;  // slope  d_phi/d_z 
  double **wireSr;  // slope  d_r/d_z 
  double **wireSg;  // sag as cm droop in center (0.0250 nominal) 
};

#endif


