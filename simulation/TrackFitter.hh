#ifndef TRACKFITTER
#define TRACKFITTER (1)

class CotHit;
class Helix;
class Det;
class Track;

class TrackFitter {
public:
  TrackFitter(){}
  ~TrackFitter(){}
  void setDet(Det* d) {det = d;}
  //modes: 0 = 3-D, 1=2-D, 2=5-D, 3 = 5+field
  // assumes pre is a good precursor, a good guess at the track parameters
  void plainCotFit(Track& trk, Helix& pre, int mode, bool bc = false, bool ht=false);
  void subFit(Track& trk, Helix& pre, int mode, bool bc = false, bool ht=false);
  double beamVariance(double z);
private:
  Det* det;
};

#endif

