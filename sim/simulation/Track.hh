#ifndef TRACK
#define TRACK (1)

#include "Helix.hh"
#include "CotHit.hh"
#include "Det.hh"
#include "TMatrix.h"
#include "TMath.h"

class Track {

public:
  Track():cov(NULL){}
  ~Track(){}

  Helix* getFitHelix() { return &fitHelix; }
  Helix* getGenHelix() { return &genHelix; }
  CotHit* getHits() { return hits; }
  TMatrix*  getCov() {return cov; }
  double    getFieldSlopeS() {return as; }
  double    getFieldSlopeC() {return ac; }
  double    getChi2() {return chi2; }
  double    getNBCChi2() {return nbcchi2; }
  int    getTransitions() {return nTransitions; }
  int    getTransitionsForPlot() {return fmax(nTransitions - int(2.0*nbcchi2/float(getNHits()-5)),1.0); }
  void  setGenHelix(Helix& g) { genHelix = g; }
  void  setFitHelix(Helix& h) { fitHelix = h; }
  void  setHits(CotHit* phits) { for(int i=0; i<96; i++) hits[i]=phits[i]; }
  int   getNHits() { int nhit = 0; for(int i=0; i<96; i++) {if(hits[i].wirePos.r >0) nhit++;} return nhit; }
  int   getNHits(int SL) { int nhit = 0; for(int i=SL*12; i<(SL+1)*12; i++) {if(hits[i].wirePos.r >0) nhit++;} return nhit; }
  void  setCov(TMatrix* mat) {delete cov; cov = mat; }
  void  setFieldSlope(double aas, double aac) { as=aas; ac=aac; }
  void  setChi2(double c) {chi2 = c; }
  void  setNBCChi2(double c) {nbcchi2 = c; }
  void  setTransitions(int c) {nTransitions = c; }
  void  makeCoordatMuon(int genrec); 
  void  makeCoordatCal(int genrec); 
  void print();
  double getXatMuon() {return XatMuon;}
  double getYatMuon() {return YatMuon;}
  double getZatMuon() {return ZatMuon;}
  double getPhiatMuon() {return PhiatMuon;}
  double getZatCal() {return ZatCal;}
  double getPhiatCal() {return PhiatCal;}
  std::vector<double> getResiduals(Det* det);
  std::vector<double> getResidualsFinal(Det* det);
  bool passHitCuts, passDIFCuts;

private:
  CotHit hits[96];
  Helix genHelix;
  Helix fitHelix;
  double as,ac;  // fit field slopes
  double chi2, nbcchi2;
  int nTransitions;
  TMatrix* cov;
  double XatMuon;
  double YatMuon;
  double ZatMuon;
  double PhiatMuon;
  double ZatCal;
  double PhiatCal;
};

#endif

