//void runupsv7(int count, bool BC, char * vectorFile, char * outputRootFile, bool isJpsi)
void runpsiv7()
{
  gROOT->ProcessLine(".X load.C");

 gROOT->ProcessLine("bool BC = true;");
 // gROOT->ProcessLine("bool isJpsi = false;");
 gROOT->ProcessLine("CotTest c");
 gROOT->ProcessLine("c.setMode(2)");
 gROOT->ProcessLine("c.setScaleLoop(800,-0.0022,-0.0006)");
 gROOT->ProcessLine("c.getCotSim().setMcs(true)");
 gROOT->ProcessLine("c.getCotSim().setEloss(true)");
 gROOT->ProcessLine("c.getCotSim().setSLEff(0.98,0.99)");
 gROOT->ProcessLine("c.setWithPhoton(false)");
 gROOT->ProcessLine("c.getCotSim().setQED(true)");
 gROOT->ProcessLine("c.getCotSim().setWgradFsr(false)");
 gROOT->ProcessLine("c.getCotSim().setHitSigPars(1.02,0.0030,0.0)"); 
 gROOT->ProcessLine("c.getCotSim().setScaleMaterial(1.032)"); //  BC - CPH 10/3/26
 // gROOT->ProcessLine("c.getCotSim().setScaleMaterial(1.044)"); // NBC - CPH 10/3/26
 //gROOT->ProcessLine("c.getCotSim().setScaleMaterial(1.1)"); // layer 21 only
 //gROOT->ProcessLine("c.getCotSim().setScaleMaterial(0.974)"); // published
 //gROOT->ProcessLine("c.getCotSim().setScaleMaterial(1.06)"); // upsilons
//gROOT->ProcessLine("c.getCotSim().setMCSlogxThreshold(0.02)");
 gROOT->ProcessLine("c.getCotSim().setMCSlogxThreshold(0.044)");
 gROOT->ProcessLine("c.getCotSim().setMCSlogxThresholdVsCotT(0.0)");
 gROOT->ProcessLine("c.getCotSim().setScaleRadLen(1.004)");
 gROOT->ProcessLine("c.getCotSim().setApplyCosmicZScan(false)");
 gROOT->ProcessLine("c.getDet().misAlignWire(0)");
 gROOT->ProcessLine("c.cot.setField(0.0,0.0)");
 gROOT->ProcessLine("c.cot.setHitEff(0.924,0.85,0.4)");
 gROOT->ProcessLine("c.setBC(BC)");
 gROOT->ProcessLine("c.setbeamSpotSize(30.)"); // in microns
 gROOT->ProcessLine("c.setSaveRootFile((char*)\"/data/atlas/atlasdata2/hays/berhan/simulate/psi_1.root\")");
 gROOT->ProcessLine("c.setPromptPsiFile((char*)\"/data/atlas/atlasdata2/hays/ntuples/jpsi/pythiaphotos_psi_1.txt\")"); // photos
 // gROOT->ProcessLine("c.setPromptPsiFile((char*)\"/data/atlas/atlasdata2/hays/ntuples/jpsi/pythia_psi_1.txt\")");
 gROOT->ProcessLine("c.setDecayPsiFile((char*)\"pythia_psi_decay.txt\")");

 //c.setSaveRootFile(outputRootFile);
 /*if (isJpsi) {
   c.getCotSim().setSLEff(1.0,1.0);
   c.cot.setHitEff(0.918,0.864,0.1);
   c.getCotSim().setJpsi(true);
   c.setPromptPsiFile(vectorFile);
   c.setDecayPsiFile("psi_mu_vectors_decay.txt");
   //   gROOT->ProcessLine("c.loopPsi(700000,0.0,100)");
   gROOT->ProcessLine("c.loopPsi(700000,0.0,1)");
   c.SaveHists();
 }
 else {
 */
 //gROOT->ProcessLine("c.loopPsi(250,0,3)"); // for testing  
 //gROOT->ProcessLine("c.loopPsi(907575,0,3)");  
 //gROOT->ProcessLine("c.loopPsi(1421741,0,3)");  
 //gROOT->ProcessLine("c.loopPsi(1832243,0,3)");  
 //gROOT->ProcessLine("c.loopPsi(8546289,0,3)");  
 //gROOT->ProcessLine("c.loopPsi(9367482,0,6)");  
 gROOT->ProcessLine("c.loopPsi(1486728,0,6)");  
 //gROOT->ProcessLine("c.loopPsi(1486728,0,36)");  
 gROOT->ProcessLine("c.SaveHists()");
   // }
   gROOT->ProcessLine("gStyle->SetOptStat(1111111)");
   gROOT->ProcessLine(".q") ;
   //gROOT->ProcessLine(".x upsmc_plot.C");
}
