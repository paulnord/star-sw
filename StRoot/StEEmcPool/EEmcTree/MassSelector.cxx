/* 
 * See header.
 *Modified by Keith Krueger
 */

#include "TROOT.h"
#include "TChain.h"
#include "TFile.h"
#include "TSelector.h"
#include "TH1.h"
#include "TH2.h"
#include "TClonesArray.h"
#include "TList.h"
#include "TVector3.h"
#include "assert.h"
#include <TMath.h>

#include "MassSelector.h"

// spinifo is not in SimpleMC #include "EEmcTreeContainers/StSpinInfo.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcEnergy.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include <string>
#include <sstream>
#include <iostream>
using std::cout;
using std::endl;


// Constructor: initialize all the pointers to zero and set the default values
MassSelector::MassSelector(TTree*) :
   mPart1(0), mPart2(0), mPart3(0),
   mPi0Branch(0), mHitBranch(0), mClusBranch(0), mEnergyBranch(0),
   mSpinBranch(0),VertexBranch(0),//new KK
   mPi0Arr(0), mHitArr(0), mClusArr(0), mEnergy(0),
   mDidInit(0), mDidBegin(0),
// Spinifo not in our SimpleMC   mSpinInfo(0),Vertex(0) { //new KK
   Vertex(0) { //new KK

   for( Int_t i=0; i<NUMHISTS; ++i )
      hMass[i] = 0;

};

// initialization function
void MassSelector::Init( TTree* part3 ){
   if( !mDidInit ){
      mDidInit = 1;

      mPart3 = part3;

      mPart1 = mPart3->GetFriend("part1");
      mPart2 = mPart3->GetFriend("part2");

      mPart3->SetBranchAddress("pi0",         &mPi0Arr,  &mPi0Branch );
      mPart2->SetBranchAddress("eemcClusArr", &mClusArr, &mClusBranch );
      mPart2->SetBranchAddress("eemcHitArr",  &mHitArr,  &mHitBranch );
      mPart1->SetBranchAddress("eemcEnergy",  &mEnergy,  &mEnergyBranch );
      mPart1->SetBranchAddress("vertex",  &Vertex,  &VertexBranch );//added KK
//not in our SimpleMC      mPart1->SetBranchAddress("spinInfo",    &mSpinInfo,&mSpinBranch );// new KK
   };

   // call slave begin, if not yet done
   if( !mDidBegin )
      SlaveBegin(0);
}

// begin function--create histograms
void MassSelector::SlaveBegin(TTree* part3 ){
   if( !mDidBegin ){
      mDidBegin = 1;

      std::stringstream ss;

      static const Char_t title[NUMHISTS][100] = { "P_{T} >4 GeV",
                                                   "P_{T} #in 4-5 GeV",
                                                   "P_{T} #in 5-6 GeV",
                                                   "P_{T} #in 6-7 GeV",
                                                   "P_{T} #in 7-8 GeV",
                                                   "P_{T} #in 8-10 GeV",
                                                   "P_{T} #in 10-12 GeV",
                                                  "P_{T} #in 12-25 GeV" };

      // create the histograms and add to fOutput
      for( Int_t i=0; i<NUMHISTS; ++i ){
         ss.str("");
         ss.clear();
         ss << "hMass_" << i;

	 //         hMass[i] = new TH1F( ss.str().data(), "", 50, 0, 0.3 );
//for high mass searches
//         hMass[i] = new TH1F( ss.str().data(), "", 100, 0.3, 1.6 );
// more normal stuff   
      hMass[i] = new TH1F( ss.str().data(), "", 50, 0, 1. );

         ss.str("");
         ss.clear();
         ss << title[i] << "; M_{#gamma#gamma} [GeV]";
         hMass[i]->SetTitle( ss.str().data());

	 // add to output list
         fOutput->AddLast( hMass[i] );
      };
  // Create chisquared histograms
  hDataEnergyCorr = new TH2F("hDataEnergyCorr", ";Data E_{u} [GeV];Data E_{v} [GeV]", 40, 0, 0.4, 40, 0, 0.4);
	fOutput-> AddLast(hDataEnergyCorr);
  hDataEnergyAsym = new TH1F("hDataEnergyAsym", "Data (E_{u}-E_{v})/(E_{u}+E_{v})", 40, -1, 1);
	fOutput-> AddLast(hDataEnergyAsym);
  hDataMeanEnergy = new TH1F("hDataMeanEnergy", "Mean U and V Energy", 50, 0, 1.);
	fOutput-> AddLast(hDataMeanEnergy);
  hUShowerShape = new TH1F("hUShowerShape", "Distance from Mean (strips)", 25, -12, 12);
	fOutput-> AddLast(hUShowerShape);
  hVShowerShape = new TH1F("hVShowerShape", "Distance from Mean (strips)", 25, -12, 12);
	fOutput-> AddLast(hVShowerShape);
  hChiSquared1 = new TH1F("hChiSquared photon1", "Will's Chi-Squared no preshwr conditions", 100, 0, 20);
	fOutput-> AddLast(hChiSquared1);
  hChiSquared1A = new TH1F("hChiSquared photon1A", "Will's Chi-Squared Epre1=0,Epre2=0", 100, 0, 5);
	fOutput-> AddLast(hChiSquared1A);
  hChiSquared1B = new TH1F("hChiSquared photon1B", "Will's Chi-Squared Epre1=0,Epre2>0", 100, 0, 5);
	fOutput-> AddLast(hChiSquared1B);
  hChiSquared1C = new TH1F("hChiSquared photon1C", "Will's Chi-Squared 0<Epre1<5Mev,Epre2>0", 100, 0, 5);
	fOutput-> AddLast(hChiSquared1C);
  hChiSquared1D = new TH1F("hChiSquared photon1D", "Will's Chi-Squared 5MeV<Epre1<10MeV,Epre2>0", 100, 0, 5);
	fOutput-> AddLast(hChiSquared1D);
  hChiSquared1E = new TH1F("hChiSquared photon1E", "Will's Chi-Squared 10< Epre1<20,Epre2>0", 100, 0, 5);
	fOutput-> AddLast(hChiSquared1E);
  hChiSquared1F = new TH1F("hChiSquared photon1F", "Will's Chi-Squared Epre1>20MeV,Epre2>0", 100, 0, 5);
	fOutput-> AddLast(hChiSquared1F);
  hChiSquared2 = new TH1F("hChiSquared photon2", "Will's Chi-Squared no preshwer conditions", 100, 0, 20);
	fOutput-> AddLast(hChiSquared2);

//

// krueger's histos
	hPreshwr =new TH2F("hPreshwr","Epre2 vs. Epre1",100,0.,.05,100,0.,.1);
	fOutput-> AddLast(hPreshwr);
	hallmass = new TH1F("hallmass","m_gamma_gamma no PT cuts",50,0.0,1.);
	fOutput-> AddLast(hallmass);
	h5Gevblowup = new TH1F("hblowup","m_gamma_gamma restricted cuts",100,0.2,.8);
	fOutput ->AddLast(h5Gevblowup);
	hEtower =new TH1F("hEtower","Etower",100,0,40);
	fOutput->AddLast(hEtower);
	hEsmd =new TH1F("hEsmd","Esmd",100,0,.5);
	fOutput->AddLast(hEsmd);
	hEsmdtower =new TH1F("hEsmdtower","Esmd/Etower",100,0,.05);
	fOutput->AddLast(hEsmdtower);
	hxyhighmass = new TH2F("hxyhighmass","xy gamma position at z=280cm",100,-250.,250.,100,-250.,250.);
	fOutput->AddLast(hxyhighmass);
	hzvhighmass = new TH2F("hzvhighmass","z vert. vs. m_gam_gam",100,1.,11.,100,-200.,200.);
	fOutput->AddLast(hzvhighmass);
	hE1vE2 = new TH2F("hE1vE2","E1_gamma vs E2_gamma",100,0.,25.,100,0.,50.);
	fOutput->AddLast(hE1vE2);
	hxypi0 = new TH2F("hxypi0","reconstructed xy-position of particle at z=280cm",100,-250.,250.,100,-250.,250.);
	fOutput->AddLast(hxypi0);
	hDvmass =new TH2F("hDvmass","D vs m_gamma_gamma high mass events",100,2.,12.,100,0,600.);
	fOutput->AddLast(hDvmass);
	//
	//*********** TDSS Histograms*****************
	//
   hIM_Pi0clean = new TH1F("hIM_Pi0clean","Invariant mass of Clean Pi0s", 100, 0, 1.0);
   hIM_Pi0clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_Pi0clean );

   hIM_Etaclean = new TH1F("hIM_Etaclean","Invariant mass of Clean Etas", 100, 0, 1.0);
   hIM_Etaclean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_Etaclean );

   hIM_Allclean = new TH1F("hIM_Allclean","Invariant mass of Clean Pi0s and Etas", 100, 0, 1.0);
   hIM_Allclean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_Allclean );

   hIM_bgd = new TH1F("hIM_bgd","Invariant Mass of Background Events", 100, 0, 1.0);
   hIM_bgd->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_bgd );

   hIM_all = new TH1F("hIM_all","Invariant Mass of Clean + Background Events", 100, 0, 1.0);
   hIM_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_all );

   hIM_zcut = new TH1F("hIM_zcut","Invariant Mass of Clean (zcut) Events", 100, 0, 1.0);
   hIM_zcut->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_zcut );

   hIM_EG1cut = new TH1F("hIM_EG1cut","Invariant Mass of Clean (EG1 cut)Events", 100, 0, 1.0);
   hIM_EG1cut->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_EG1cut );

   hIM_EG2cut = new TH1F("hIM_EG2cut","Invariant Mass of Clean (EG2 cut)Events", 100, 0, 1.0);
   hIM_EG2cut->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_EG2cut );

   hIM_OAcut = new TH1F("hIM_OAcut","Invariant Mass of Clean (OA cut)Events", 100, 0, 1.0);
   hIM_OAcut->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_OAcut );

   hOpen_Angle = new TH1F("hOpen_Angle","Opening_Angle between 2 photons", 100, 0, 20.0);
   hOpen_Angle->GetXaxis()->SetTitle("Angle in deg");
   fOutput->Add( hOpen_Angle );

   hEta_OA_clean = new TH1F("hEta_OA_clean","Opening_Angle between 2 photons (clean etas)", 100, 0, 10.0);
   hEta_OA_clean->GetXaxis()->SetTitle("Angle in deg");
   fOutput->Add( hEta_OA_clean );

   hPi0_OA_clean = new TH1F("hPi0_OA_clean","Opening_Angle between 2 photons (clean Pi0s)", 100, 0, 10.0);
   hPi0_OA_clean->GetXaxis()->SetTitle("Angle in deg");
   fOutput->Add( hPi0_OA_clean );

   hRatio = new TH1F("hRatio","Energy Asymmetery between the 2 photons", 100, 0, 1);
   hRatio->GetXaxis()->SetTitle("Ratio");
   fOutput->Add( hRatio );

   hRatio_clean = new TH1F("hRatio_clean","Energy Asymmetery between the 2 photons (clean eta)", 100, 0, 1);
   hRatio->GetXaxis()->SetTitle("Ratio");
   fOutput->Add( hRatio_clean );

   hRatio_bgd = new TH1F("hRatio_bgd","Energy Asymmetery between the 2 photons (bgd)", 100, 0, 1);
   hRatio->GetXaxis()->SetTitle("Ratio");
   fOutput->Add( hRatio_bgd );

   hEGamma1 = new TH1F("hEGamma1","Energy of the High Energy Photon", 100, 0, 50.0);
   hEGamma1->GetXaxis()->SetTitle("Energy in GeV/c^2");
   fOutput->Add( hEGamma1 );

   hEGamma2 = new TH1F("hEGamma2","Energy of the Low Energy Photon", 100, 0, 50.0);
   hEGamma2->GetXaxis()->SetTitle("Energy in GeV/c^2");
   fOutput->Add( hEGamma2 );

   hEGamma1_cl = new TH1F("hEGamma1_cl","Energy of the High Energy Photon", 100, 0, 50.0);
   hEGamma1_cl->GetXaxis()->SetTitle("Energy in GeV/c^2");
   fOutput->Add( hEGamma1_cl );

   hEGamma2_cl = new TH1F("hEGamma2_cl","Energy of the Low Energy Photon", 100, 0, 50.0);
   hEGamma2_cl->GetXaxis()->SetTitle("Energy in GeV/c^2");
   fOutput->Add( hEGamma2_cl );

   hZvertex = new TH1F("hZvertex","Interaction vertex", 100, -200., 200.0);
   hZvertex->GetXaxis()->SetTitle("Z(cm)");
   fOutput->Add( hZvertex );

   hZvertex_cl = new TH1F("hZvertex_cl","Interaction vertex - clean eta", 100, -200., 200.0);
   hZvertex_cl->GetXaxis()->SetTitle("Z(cm)");
   fOutput->Add( hZvertex_cl );

   //  Define 2D histograms

   h2_M_OA = new TH2F("h2_M_OA"," Invariant Mass vs. Opening angle",100,0,10.,100,0,1.0);
   h2_M_OA->GetXaxis()->SetTitle("Opening Angle (Deg)");
   h2_M_OA->GetYaxis()->SetTitle("Invariant Mass (GeV)");
   h2_M_OA->SetOption("COLZ");
   fOutput->Add( h2_M_OA );

   h2_M_EG1 = new TH2F("h2_M_EG1"," Invariant Mass vs. Energy of Gamma1",100,0,20.,100,0,1.0);
   h2_M_EG1->GetXaxis()->SetTitle("Energy (GeV)");
   h2_M_EG1->GetYaxis()->SetTitle("Invariant Mass (GeV)");
   h2_M_EG1->SetOption("COLZ");
   fOutput->Add( h2_M_EG1 );

   h2_M_EG2 = new TH2F("h2_M_EG2"," Invariant Mass vs. Energy of Gamma2",100,0,10.,100,0,1.0);
   h2_M_EG2->GetXaxis()->SetTitle("Energy (GeV)");
   h2_M_EG2->GetYaxis()->SetTitle("Invariant Mass (GeV)");
   h2_M_EG2->SetOption("COLZ");
   fOutput->Add( h2_M_EG2 );

   h2_M_zv = new TH2F("h2_M_zv"," Invariant Mass vs. z of the vertex",100,-200,200.,100,0,1.0);
   h2_M_zv->GetXaxis()->SetTitle("Opening Angle (Deg)");
   h2_M_zv->GetYaxis()->SetTitle("Invariant Mass (GeV)");
   h2_M_zv->SetOption("COLZ");
   fOutput->Add( h2_M_zv );

   h2_M_OA_clean = new TH2F("h2_M_OA_clean"," Invariant Mass vs. Opening angle (clean)",100,0,10.,100,0,1.0);
   h2_M_OA_clean->GetXaxis()->SetTitle("Opening Angle (Deg)");
   h2_M_OA_clean->GetYaxis()->SetTitle("Invariant Mass (GeV)");
   h2_M_OA_clean->SetOption("COLZ");
   fOutput->Add( h2_M_OA_clean );
   //
   // Define Individual Etabin histograms - clean Etas
   //
   hIM1_clean = new TH1F("hIM1_clean","Invariant mass of Clean Etas - Etabin 1", 100, 0, 1.0);
   hIM1_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM1_clean );

   hIM2_clean = new TH1F("hIM2_clean","Invariant mass of Clean Etas - Etabin 2", 100, 0, 1.0);
   hIM2_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM2_clean );

   hIM3_clean = new TH1F("hIM3_clean","Invariant mass of Clean Etas - Etabin 3", 100, 0, 1.0);
   hIM3_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM3_clean );

   hIM4_clean = new TH1F("hIM4_clean","Invariant mass of Clean Etas - Etabin 4", 100, 0, 1.0);
   hIM4_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM4_clean );

   hIM5_clean = new TH1F("hIM5_clean","Invariant mass of Clean Etas - Etabin 5", 100, 0, 1.0);
   hIM5_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM5_clean );

   hIM6_clean = new TH1F("hIM6_clean","Invariant mass of Clean Etas - Etabin 6", 100, 0, 1.0);
   hIM6_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM6_clean );

   hIM7_clean = new TH1F("hIM7_clean","Invariant mass of Clean Etas - Etabin 7", 100, 0, 1.0);
   hIM7_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM7_clean );

   hIM8_clean = new TH1F("hIM8_clean","Invariant mass of Clean Etas - Etabin 8", 100, 0, 1.0);
   hIM8_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM8_clean );

   hIM9_clean = new TH1F("hIM9_clean","Invariant mass of Clean Etas - Etabin 9", 100, 0, 1.0);
   hIM9_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM9_clean );

   hIM10_clean = new TH1F("hIM10_clean","Invariant mass of Clean Etas - Etabin 10", 100, 0, 1.0);
   hIM10_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM10_clean );

   hIM11_clean = new TH1F("hIM11_clean","Invariant mass of Clean Etas - Etabin 11", 100, 0, 1.0);
   hIM11_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM11_clean );

   hIM12_clean = new TH1F("hIM12_clean","Invariant mass of Clean Etas - Etabin 12", 100, 0, 1.0);
   hIM12_clean->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM12_clean );
   //
   // Define Individual Etabin histograms - all (background + clean)
   //
   hIM1_all = new TH1F("hIM1_all","Invariant mass of all events - Etabin 1", 100, 0, 1.0);
   hIM1_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM1_all );

   hIM2_all = new TH1F("hIM2_all","Invariant mass of all events - Etabin 2", 100, 0, 1.0);
   hIM2_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM2_all );

   hIM3_all = new TH1F("hIM3_all","Invariant mass of all events - Etabin 3", 100, 0, 1.0);
   hIM3_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM3_all );

   hIM4_all = new TH1F("hIM4_all","Invariant mass of all events - Etabin 4", 100, 0, 1.0);
   hIM4_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM4_all );

   hIM5_all = new TH1F("hIM5_all","Invariant mass of all events - Etabin 5", 100, 0, 1.0);
   hIM5_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM5_all );

   hIM6_all = new TH1F("hIM6_all","Invariant mass of all events - Etabin 6", 100, 0, 1.0);
   hIM6_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM6_all );

   hIM7_all = new TH1F("hIM7_all","Invariant mass of all events - Etabin 7", 100, 0, 1.0);
   hIM7_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM7_all );

   hIM8_all = new TH1F("hIM8_all","Invariant mass of all events - Etabin 8", 100, 0, 1.0);
   hIM8_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM8_all );

   hIM9_all = new TH1F("hIM9_all","Invariant mass of all events - Etabin 9", 100, 0, 1.0);
   hIM9_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM9_all );

   hIM10_all = new TH1F("hIM10_all","Invariant mass of all events - Etabin 10", 100, 0, 1.0);
   hIM10_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM10_all );

   hIM11_all = new TH1F("hIM11_all","Invariant mass of all events - Etabin 11", 100, 0, 1.0);
   hIM11_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM11_all );

   hIM12_all = new TH1F("hIM12_all","Invariant mass of all events - Etabin 12", 100, 0, 1.0);
   hIM12_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM12_all );

   };

   // Initialize if not yet done
   if( !mDidInit )
      Init( part3 );
};

// process function--called on every entry in the trees
Bool_t MassSelector::Process(Long64_t entry) {

   mPi0Branch->GetEntry(entry);
   mHitBranch->GetEntry(entry);
   mClusBranch->GetEntry(entry);
   mEnergyBranch->GetEntry(entry);
// spin not in SimpleMC   mSpinBranch->GetEntry(entry);//new KK
	VertexBranch->GetEntry(entry);//new KK
   // count how many clusters per u,v layer and per sector
   Int_t numClusU[12] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Int_t numClusV[12] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };

   // iterate over the clusters
   TIter clusIter( mClusArr );
   EEmcSmdCluster_t *clus = 0;
   Int_t maxNumClus = 0;
   while( (clus = (EEmcSmdCluster_t*)clusIter.Next() ) ){
      if( clus->inLayerV ) {
         numClusV[ clus->sector ]++;

         // update maximum
         if( numClusV[ clus->sector ] > maxNumClus )
            maxNumClus = numClusV[ clus->sector ];
      } else {
         numClusU[ clus->sector ]++;

         // update maximum
         if( numClusU[ clus->sector ] > maxNumClus )
            maxNumClus = numClusU[ clus->sector ];
      };
   };

   if( entry % 10000 == 1 )
// spininfo not in our simpleMC      cout << "On entry " << entry << " mSpin4=" << mSpinInfo->getSpin4() << endl;
      cout << "On entry " << entry << endl;

   TIter pi0Iter( mPi0Arr );
   EEmc2ParticleCandidate_t *pi0 = 0;
   while( (pi0 = (EEmc2ParticleCandidate_t*)pi0Iter.Next() ) ){
      EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( pi0->hitIdx1 );
      EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( pi0->hitIdx2 );

      EEmcSmdCluster_t *clus1u = (EEmcSmdCluster_t*)mClusArr->At( hit1->uClusIdx );
      EEmcSmdCluster_t *clus1v = (EEmcSmdCluster_t*)mClusArr->At( hit1->vClusIdx );
      EEmcSmdCluster_t *clus2u = (EEmcSmdCluster_t*)mClusArr->At( hit2->uClusIdx );
      EEmcSmdCluster_t *clus2v = (EEmcSmdCluster_t*)mClusArr->At( hit2->vClusIdx );
      //
      // ************* Define some TDSS parameters  ****************
      //
      Double_t pT= pi0->PT;
      Double_t M = pi0->M;
      Double_t E = pi0->E;
      Double_t Z = pi0->Z;
      Double_t Egam1 = hit1->eTow;
      Double_t Egam2 = hit2->eTow;
      Double_t Zv = Vertex->Z();
      Double_t eta = pi0->momentum.Eta();
      Double_t phi = pi0->momentum.Phi();
      Double_t alpha = (2*TMath::ASin( M/E/sqrt(1-Z*Z)) )*57.3; // easiest way to get opening angle 
      Double_t R = (Egam1-Egam2)/(Egam1+Egam2);
      
      // Define Cut to be applied for pi0 event selection

      Double_t theta_max1 = 0.135/(2*Egam1);
      Double_t theta_max2 = 0.135/(2*Egam2);
      Double_t relaxation_big = 1.2; //change cuts here *** satisfied with 1.20
      Double_t relaxation_small = 0.77; // change cuts here *** satisfied with 0.77
      Double_t alpha_max = (theta_max1 + theta_max2)*57.3*relaxation_big;
      Double_t alpha_min = 2*(TMath::ATan(0.135/E))*57.3*relaxation_small;
      Double_t Elo1 = 5.0;
      Double_t Ehi1 = 20.0;
      Double_t Elo2 = 2.0;
      Double_t Ehi2 = 6.0;
      Double_t R_cut = 1.0; //Apr10_full 0.55
      Double_t Z_lo = -100; // last -130 -- -120 -110
      Double_t Z_hi = 0; // last 20 -- 10

      // Define Cut to be applied for eta event selection

      Double_t eta_max1 = 0.545/(2*Egam1);
      Double_t eta_max2 = 0.545/(2*Egam2);
      //     Double_t relaxation_big = 1.20; //change cuts here *** satisfied with 1.20
      //Double_t relaxation_small = 0.77; // change cuts here *** satisfied with 0.77
      Double_t eta_max = (eta_max1 + eta_max2)*57.3*1.15;
      Double_t eta_min = 2*(TMath::ATan(0.545/E))*57.30*0.9;  // last was 0.95
      Double_t eElo1 = 3.0;// was 8.0
      Double_t eEhi1 = 20.0;
      Double_t eElo2 = 2.0;
      Double_t eEhi2 = 10.0; // was 8.0
      Double_t eR_cut = 1.0; //Apr10_full 0.55
      Double_t eZhi_cut = 10; // was 20
      Double_t eZlo_cut = -120; // was -140


      // apply cuts
      Bool_t passes = 1;
// 	NOT CURRENTLY DONE
// apply polarization cuts
//	if(mSpinInfo->getSpin4()==5 || mSpinInfo->getSpin4()==10)// parallel spins
//	if(mSpinInfo->getSpin4()==6 || mSpinInfo->getSpin4()==9)// anti-parallel spins
//	passes =1; 
//	else
//	passes =0;
//
      // general energy/pT/range cuts
      if( passes )
	//	 passes = hit1->eTow > 3 && hit2->eTow > 3 && pi0->PT >4 && pi0->M > 0.7;
//for high mass searches  
	//      passes = hit1->eTow > 3 && hit2->eTow > 3 && pi0->PT >4 && pi0->M > 1.0;
	passes = hit1->eTow > 3 && hit2->eTow > 3 && pi0->PT >4 ;
//	NOT CURRENTLY DONE
      // removeed D cut distance cuts
//      if( passes )
//         passes = ( pi0->D > 4 && pi0->D < 25 && pi0->M > 0.005+0.007*pi0->D );
// testing what this distance cut does   
//	      passes = ( pi0->D > 10 );//new kk-the lower cut is like Will's 20 strip cut in famous 50 pager
//          passes = ( pi0->D > 10 && pi0-> D<200 );//new kk-the lower cut is like Will's 20 strip cut in famous 50 pager
//
      // cut on seed energy of clusters
      if( passes )
         passes = ( mEnergy->eSmd.sec[ clus1u->sector ].layer[ 0 ].strip[ clus1u->seedStripIdx ].energy > 0.005 );
      if( passes )
         passes = ( mEnergy->eSmd.sec[ clus1v->sector ].layer[ 1 ].strip[ clus1v->seedStripIdx ].energy > 0.005 );
      if( passes )
         passes = ( mEnergy->eSmd.sec[ clus2u->sector ].layer[ 0 ].strip[ clus2u->seedStripIdx ].energy > 0.005 );
      if( passes )
         passes = ( mEnergy->eSmd.sec[ clus2v->sector ].layer[ 1 ].strip[ clus2v->seedStripIdx ].energy > 0.005 );
//
      // cut on maximum number of clusters per layer and sector
      if( passes )
	passes = ( maxNumClus < 3 );
	//         passes = ( maxNumClus < 2 );
//


// ISOLATION CUT
      if( passes ){
         // compute energy +/- 5 around each seed: Note this seems to work best for finding what looks like an eta peak
         Float_t u1Eclose = computeEsmdEnergy( clus1u->seedStripIdx, 5, mEnergy->eSmd.sec[ clus1u->sector ].layer[ 0 ].strip );
         Float_t v1Eclose = computeEsmdEnergy( clus1v->seedStripIdx, 5, mEnergy->eSmd.sec[ clus1v->sector ].layer[ 1 ].strip );
         Float_t u2Eclose = computeEsmdEnergy( clus2u->seedStripIdx, 5, mEnergy->eSmd.sec[ clus2u->sector ].layer[ 0 ].strip );
         Float_t v2Eclose = computeEsmdEnergy( clus2v->seedStripIdx, 5, mEnergy->eSmd.sec[ clus2v->sector ].layer[ 1 ].strip );
        // New June 2013 chisquared calculations and tests 
	// compute chisquared +/- 12 around each seed
         Float_t chisq1u = computeChisq( clus1u->seedStripIdx, mEnergy->eSmd.sec[ clus1u->sector ].layer[ 0 ].strip );
         Float_t chisq1v = computeChisq( clus1v->seedStripIdx, mEnergy->eSmd.sec[ clus1v->sector ].layer[ 1 ].strip );
         Float_t chisq2u = computeChisq( clus2u->seedStripIdx, mEnergy->eSmd.sec[ clus2u->sector ].layer[ 0 ].strip );
         Float_t chisq2v = computeChisq( clus2v->seedStripIdx, mEnergy->eSmd.sec[ clus2v->sector ].layer[ 1 ].strip );
//error check     	cout << "chisq1u,chisq1v,chisq2u,chisq2v " << chisq1u<<chisq1v<<chisq2u<<chisq2v << endl;

	 hChiSquared1 ->Fill(chisq1u+chisq1v);
	 hChiSquared2->Fill(chisq2u+chisq2v);
        //
	// 
	// compute energy +/- 20 around each seed: Note this seems to work best for finding what looks like an eta peak
         Float_t u1Efar = computeEsmdEnergy( clus1u->seedStripIdx, 20, mEnergy->eSmd.sec[ clus1u->sector ].layer[ 0 ].strip );
         Float_t v1Efar = computeEsmdEnergy( clus1v->seedStripIdx, 20, mEnergy->eSmd.sec[ clus1v->sector ].layer[ 1 ].strip );
         Float_t u2Efar = computeEsmdEnergy( clus2u->seedStripIdx, 20, mEnergy->eSmd.sec[ clus2u->sector ].layer[ 0 ].strip );
         Float_t v2Efar = computeEsmdEnergy( clus2v->seedStripIdx, 20, mEnergy->eSmd.sec[ clus2v->sector ].layer[ 1 ].strip );
         // compute energy +/- for a total of 24 centered around each seed
//         Float_t u1Efar = computeEsmdEnergy( clus1u->seedStripIdx, 12, mEnergy->eSmd.sec[ clus1u->sector ].layer[ 0 ].strip );
//         Float_t v1Efar = computeEsmdEnergy( clus1v->seedStripIdx, 12, mEnergy->eSmd.sec[ clus1v->sector ].layer[ 1 ].strip );
//         Float_t u2Efar = computeEsmdEnergy( clus2u->seedStripIdx, 12, mEnergy->eSmd.sec[ clus2u->sector ].layer[ 0 ].strip );
//         Float_t v2Efar = computeEsmdEnergy( clus2v->seedStripIdx, 12, mEnergy->eSmd.sec[ clus2v->sector ].layer[ 1 ].strip );
//
// comment out these lines to  eliminate the isolation cut: TDSS uncommented these for etas
         passes &= ( u1Eclose / u1Efar > 0.7 );
         passes &= ( v1Eclose / v1Efar > 0.7 );
         passes &= ( u2Eclose / u2Efar > 0.7 );
         passes &= ( v2Eclose / v2Efar > 0.7 );
//special plots of chisq with preshower cuts
	Float_t Epre1=hit1->ePre1;
	Float_t Epre2=hit1->ePre2;
	 if(Epre1==0 && Epre2==0)hChiSquared1A ->Fill(chisq1u+chisq1v);
	 if(Epre1==0 && Epre2>0)hChiSquared1B ->Fill(chisq1u+chisq1v);
	 if((0<Epre1) && (Epre1<.005) && Epre2>0)hChiSquared1C ->Fill(chisq1u+chisq1v);
	 if((.005<Epre1) && (Epre1<.01) && Epre2>0)hChiSquared1D ->Fill(chisq1u+chisq1v);
	 if((.010<Epre1) && (Epre1<.02) && Epre2>0)hChiSquared1E ->Fill(chisq1u+chisq1v);
	 if(Epre1>.02 && Epre2>0)hChiSquared1F ->Fill(chisq1u+chisq1v);
	hPreshwr->Fill(hit1->ePre1,hit1->ePre2);
	hPreshwr->Fill(hit2->ePre1,hit2->ePre2);

      };

      // preshower cuts---wide to remove the messiest events
      if( passes ){
        passes = hit1->ePre1 < 0.04 && hit2->ePre1 < 0.04;
//eplus eminus test for decay of neutral to charged
//         passes = (hit1->ePre1 < hit1->ePre2)&& (hit1->ePre1+hit2->ePre1>.004)&&(hit2->ePre2+hit2->ePre1>.004) 
//         && (hit2->ePre1 < hit2->ePre2);//new
	
      };


      // SMD energy cuts--helps remove hadronic messs
         float ratio1 = (clus1u->energy + clus1v->energy)/(hit1->eTow) ;
         float ratio2 = (clus2u->energy + clus2v->energy)/(hit2->eTow) ;
	 if( passes ){
//         passes = (clus1u->energy + clus1v->energy)/hit1->eTow > 0.012;
         passes = (clus1u->energy + clus1v->energy)/hit1->eTow > 0.003;
//         passes &= (clus2u->energy + clus2v->energy)/hit2->eTow > 0.012;
         passes &= (clus2u->energy + clus2v->energy)/hit2->eTow > 0.003;
	 };
// fill tower energy if passes all cuts
      if( passes ){
	hallmass->Fill(pi0->M);

        if(pi0->PT >4) hMass[0]->Fill( pi0->M );

         if( pi0->PT > 4 && pi0->PT < 5 )
            hMass[1]->Fill( pi0->M );
         else if( pi0->PT > 5 && pi0->PT < 6 )
            hMass[2]->Fill( pi0->M );
         else if( pi0->PT > 6 && pi0->PT < 7 )
            hMass[3]->Fill( pi0->M );
         else if( pi0->PT > 7 && pi0->PT < 8 )
            hMass[4]->Fill( pi0->M );
         else if( pi0->PT > 8 && pi0->PT < 10 )
            hMass[5]->Fill( pi0->M );
         else if( pi0->PT > 10 && pi0->PT < 12 )
            hMass[6]->Fill( pi0->M );
         else if( pi0->PT > 12 && pi0->PT < 25 )
            hMass[7]->Fill( pi0->M );

	 hIM_all->Fill( pi0->M );
	 hOpen_Angle->Fill(alpha);
	 h2_M_OA->Fill(alpha,M);
	 h2_M_EG1->Fill(Egam1,M);
	 h2_M_EG2->Fill(Egam2,M);
	 h2_M_zv->Fill(Zv,M);
	 hEGamma1->Fill(Egam1);
	 hEGamma2->Fill(Egam2);
	 hZvertex->Fill(Zv);
	 hRatio->Fill( R );
	if (eta >= 1.086 && eta < 1.162){ //bin 12
	  hIM12_all->Fill( M );
	}//eta bin 12
	
	if (eta >= 1.162 && eta < 1.238){ //bin 11
	  hIM11_all->Fill( M );
	}//bin 11
	
	if (eta >= 1.238 && eta < 1.314){ //bin 10 
	  hIM10_all->Fill( M );
	} //bin 10
	
	if (eta >= 1.314 && eta < 1.390){ //bin 9                                                                         
	  hIM9_all->Fill( M );
	}//bin 9
	
	if (eta >= 1.390 && eta < 1.466){ //bin 8                                                                         
	  hIM8_all->Fill( M );
	} //bin 8
	
	if(eta >= 1.466 && eta < 1.542){ //bin 7                                                           
	  hIM7_all->Fill( M );
	}//bin 7
	
	if (eta >= 1.542 && eta < 1.618){ //bin 6                                                         
	  hIM6_all->Fill( M );
	}//bin 6
	
	if (eta >= 1.618 && eta < 1.694){ //bin 5                                                            
	  hIM5_all->Fill( M );
	}//bin 5
	
	if (eta >= 1.694 && eta < 1.770){ //bin 4                                                       
	  hIM4_all->Fill( M );
	}//bin4
	
	if (eta >= 1.770 && eta < 1.846){ //bin 3                                                                   
	  hIM3_all->Fill( M );
	}//bin 3
	
	if (eta >= 1.846 && eta < 1.922){ //bin 2                                                                  
	  hIM2_all->Fill( M );
	}//bin 2
	
	if (eta >= 1.922 && eta < 2.000){ //bin 1 which is 0.002 larger than the others                               
	  hIM1_all->Fill( M );
	}//bin 1

	if(alpha <= alpha_max && alpha >= alpha_min){
	  hIM_Pi0clean->Fill( pi0->M );
	  hPi0_OA_clean->Fill(alpha);
	}
	 if(Egam1 <= eEhi1 && Egam1 >= eElo1)hIM_EG1cut->Fill(M);
	 if(Egam2 <= eEhi2 && Egam2 >= eElo2)hIM_EG2cut->Fill(M);
	 if(Zv <= Z_hi && Zv >= Z_lo)hIM_zcut->Fill(M);

	 if(alpha <= eta_max && alpha >= eta_min)hIM_OAcut->Fill( pi0->M );
 	
	 if(alpha <= eta_max && alpha >= eta_min && Egam1 <= eEhi1 && Egam1 >= eElo1 && Egam2 <= eEhi2 && Egam2 >= eElo2 && Zv <= Z_hi && Zv >= Z_lo ){
	   hIM_Etaclean->Fill( pi0->M );
	   hEGamma1_cl->Fill(Egam1);
	   hEGamma2_cl->Fill(Egam2);
	   hZvertex_cl->Fill(Zv);
	   hRatio_clean->Fill( R );
	   hEta_OA_clean->Fill(alpha);		 }
	 else {
	   hIM_bgd->Fill( pi0->M );
	   hRatio_bgd->Fill( R );
	 }


	 if(alpha <= eta_max && alpha >= eta_min && Egam1 <= eEhi1 && Egam1 >= eElo1 && Egam2 <= eEhi2 && Egam2 >= eElo2 && Zv <= Z_hi && Zv >= Z_lo ){

	if (eta >= 1.086 && eta < 1.162){ //bin 12
	  hIM12_clean->Fill( M );
	}//eta bin 12
	
	if (eta >= 1.162 && eta < 1.238){ //bin 11
	  hIM11_clean->Fill( M );
	}//bin 11
	
	if (eta >= 1.238 && eta < 1.314){ //bin 10 
	  hIM10_clean->Fill( M );
	} //bin 10
	
	if (eta >= 1.314 && eta < 1.390){ //bin 9                                                                         
	  hIM9_clean->Fill( M );
	}//bin 9
	
	if (eta >= 1.390 && eta < 1.466){ //bin 8                                                                         
	  hIM8_clean->Fill( M );
	} //bin 8
	
	if(eta >= 1.466 && eta < 1.542){ //bin 7                                                           
	  hIM7_clean->Fill( M );
	}//bin 7
	
	if (eta >= 1.542 && eta < 1.618){ //bin 6                                                         
	  hIM6_clean->Fill( M );
	}//bin 6
	
	if (eta >= 1.618 && eta < 1.694){ //bin 5                                                            
	  hIM5_clean->Fill( M );
	}//bin 5
	
	if (eta >= 1.694 && eta < 1.770){ //bin 4                                                       
	  hIM4_clean->Fill( M );
	}//bin4
	
	if (eta >= 1.770 && eta < 1.846){ //bin 3                                                                   
	  hIM3_clean->Fill( M );
	}//bin 3
	
	if (eta >= 1.846 && eta < 1.922){ //bin 2                                                                  
	  hIM2_clean->Fill( M );
	}//bin 2
	
	if (eta >= 1.922 && eta < 2.000){ //bin 1 which is 0.002 larger than the others                               
	  hIM1_clean->Fill( M );
	}//bin 1

	   /*
	   if(M <= 0.4){
	   cout << Egam1 <<" "<< Egam2 << " " << E << " " << M << endl;
	   cout << alpha <<" "<< eta_min << " " <<eta_max << endl;
	   };
	   */
	 }
	 //	 if(alpha <= eta_max && alpha >= eta_min)hEta_OA_clean->Fill(alpha);

	 if((alpha <= alpha_max && alpha >= alpha_min) || (alpha <= eta_max && alpha >= eta_min && Egam1 <= eEhi1 && Egam1 >= eElo1 && Egam2 <= eEhi2 && Egam2 >= eElo2 && Zv <= Z_hi && Zv >= Z_lo )){
	   hIM_Allclean->Fill( pi0->M );
	   h2_M_OA_clean->Fill(alpha,M);
	 }

	 /*
	 if(M <= 0.136 && M >= 0.134){
	   cout << Egam1 <<" "<< Egam2 << " " << E << " " << M << endl;
	   cout << alpha <<" "<< alpha_min << " " <<alpha_max << endl;
	   };
	 */
      
//
// was high mass histograms now everything
	h5Gevblowup ->Fill(pi0->M);
//	hxypi0->Fill(pi0->position.fX,pi0->position.fY);
	hE1vE2-> Fill(hit2->eTow,hit1->eTow);
	hDvmass->Fill(pi0->M,pi0->D);
	hEtower->Fill(hit2->eTow);
	hEtower->Fill(hit1->eTow);
	hEsmdtower->Fill(ratio1);
	hEsmdtower->Fill(ratio2);
	hEsmd->Fill(clus1u->energy+clus1v->energy);
	hEsmd->Fill(clus2u->energy+clus2v->energy);
	hxyhighmass->Fill(hit1->x,hit1->y);
	hxyhighmass->Fill(hit2->x,hit2->y);
	hzvhighmass->Fill(pi0->M,Vertex->Z());}

   };

   return kTRUE;
};

// terminate function
void MassSelector::Terminate() {
   // nothing to do here.  Resulting histograms are available to the
   // calling macro via TSelector::GetOutputList.
};

Float_t MassSelector::computeEsmdEnergy( Int_t seedIdx, Int_t width, EEmcElement_t* strips ){

  Int_t start = std::max( 0, seedIdx - width );
  Int_t stop  = std::min( 288, seedIdx + width + 1 );
  assert( stop > start );

  Float_t energy = 0;
  for( Int_t i=start; i<stop; ++i )
    energy += strips[i].energy;

  return energy;
};
// code to compute Chisq of shower shape assuming a photon
Float_t MassSelector::computeChisq(Int_t seedIdx,EEmcElement_t* strips){
	Int_t width = 12;
	Int_t xmin =std::max(0,seedIdx-width);
	Int_t xmax =std::min(288,seedIdx+width+1);
// Input Shower Shapes and Uncertainties

//static const float SSWill[25] = { .0015,.0038,.0043,.0082,.0111,.0109,.0141,.0202,.0308,.0532,.0935,.1491,.1942,
Float_t SSWill[25] = { .0015,.0038,.0043,.0082,.0111,.0109,.0141,.0202,.0308,.0532,.0935,.1491,.1942,
				  .1491,.0935,.0532,.0308,.0202,.0141,.0109,.0111,.0082,.0043,.0038,.0015 };

Float_t SSWillErr[25] = { .0054,.0091,.0098,.0176,.0225,.0187,.0232,.027,.0357,.0492,.0833,.1011,.1189,
				     .1011,.0833,.0492,.0357,.027,.0232,.0187,.0225,.0176,.0098,.0091,.0054 };


  // Create output ROOT file
//  mFile = new TFile("photons.root", "recreate");
//  assert(mFile && !mFile->IsZombie());


    Float_t energyk = 0;
    Float_t energy = 0;
    for (Int_t k = xmin; k <= xmax; ++k) {
      	energy += strips[k].energy;
	energyk += strips[k].energy*k;     
	//temp output to check code
 //	    cout << k << "stripenergy/" << strips[k].energy << "totalenergy/" << energy << " ";
    }
    Int_t kUmean = int((energyk+energy/2.)/energy+0.5);
    Float_t ChiSquaredVal = 0.;
    for (Int_t k = xmin; k<= xmax; ++k) {
      Int_t iii = k - kUmean + 12;
	if(iii>=0 && iii<25){ //bounds check for SSWill
      if (strips[k].energy>0) {
	hUShowerShape->Fill(k - kUmean, strips[k].energy/energy);
	ChiSquaredVal += 0.02*(SSWill[iii] - strips[k].energy/energy)*
	  (SSWill[iii] - strips[k].energy/energy)/(SSWillErr[iii]*SSWillErr[iii]);
      }
      else {
	ChiSquaredVal += 0.02*SSWill[iii]*SSWill[iii]/(SSWillErr[iii]*SSWillErr[iii]);
      }
    }
	}// end bounds check for SSWill
//     	cout << "fromcomputeChiSquaredVal= " << ChiSquaredVal<<"kUmean"<<kUmean << endl;
    // 	cout << endl;

  return ChiSquaredVal;
}

ClassImp( MassSelector );

/*
 * $Id:  $
 * $Log:  $
 *
 */
