{
gSystem->Exec("ls *.so");
gSystem->Exec("rm *.so");
gSystem->Load("libPhysics.so"); 
gROOT->ProcessLine(".L Det.cc++");
gROOT->ProcessLine(".L Helix.cc++");
gROOT->ProcessLine(".L Track.cc++");
gROOT->ProcessLine(".L TrackFitter.cc++");
gROOT->ProcessLine(".L CotSim.cc++");
gROOT->ProcessLine(".L CotTest.cc++");
gROOT->ProcessLine("gRandom = new TRandom3");
gROOT->ProcessLine("gRandom->SetSeed(0)");
//gROOT->ProcessLine(".files");
}
