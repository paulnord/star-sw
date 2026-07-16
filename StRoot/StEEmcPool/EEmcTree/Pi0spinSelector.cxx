/* 
 * \author S. Gliske, Aug 2012
 *
 * For description, see header.
 *
 */

//#define DEBUG

#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TSelector.h>
#include <TGraph.h>
#include <TClonesArray.h>
#include <TList.h>
#include <assert.h>
#include <TMath.h>
#include <TVector3.h>

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcParticleCandidate.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "StRoot/StEEmcPool/EEmcTreeContainers/StSpinInfo.h"

#include "Pi0Merger.h"

#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "Pi0spinSelector.h"
#include "Pi0selector.h"

// constants

// Constructor: initialize all the pointers to zero.
Pi0spinSelector::Pi0spinSelector( TTree *) :
   TriggerUser(), Pi0user(), mRootS( 200 ) {

   requireBxingCut(1);

   // nothing else to do
};

Pi0spinSelector::~Pi0spinSelector(){
   // nothing to do
};

// Initialize
void Pi0spinSelector::Init( TTree* tree1 ){
  //   cout << "Pi0spinSelector::Init( TTree* tree1 )" << endl;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initilize the trigger portion
   initTriggers( tree1 );

   // initialize the pi0 portion
   initPi0s( tree1, fOption );

   // construct the histograms
   const Char_t spinName[5][10] = { "tot", "s5", "s6", "s9", "s10" };
   Double_t halfPi = TMath::Pi() * 0.5;

   std::stringstream ss;

   hMpTA   = new TH2F( "hMpTA", "M_{#gamma#gamma} vs. P_{T};M_{#gamma#gamma} [GeV];P_{T} [GeV]", 120, 0, 0.6, 100, 0, 10 );
   hMpTB   = new TH2F( "hMpTB", "M_{#gamma#gamma} vs. P_{T};M_{#gamma#gamma} [GeV];P_{T} [GeV]", 120, 0, 0.6, 100, 10, 25 );
   hMxF    = new TH2F( "hMxF", "M_{#gamma#gamma} vs. x_{F};M_{#gamma#gamma} [GeV];x_{F}", 120, 0, 0.6, 100, 0, 1 );
   fOutput->Add( hMpTA );
   fOutput->Add( hMpTB );
   fOutput->Add( hMxF );

   hIM_pi0_tot = new TH1F("hIM_pi0_tot","Invariant Mass - pi0s", 100, 0.0, 0.5);
   hIM_pi0_tot->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_tot );

   hIM_pi0_s5 = new TH1F("hIM_pi0_s5","Invariant Mass - pi0s", 100, 0.0, 0.5);
   hIM_pi0_s5->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5 );

   hIM_pi0_s6 = new TH1F("hIM_pi0_s6","Invariant Mass - pi0s", 100, 0.0, 0.5);
   hIM_pi0_s6->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6 );

   hIM_pi0_s9 = new TH1F("hIM_pi0_s9","Invariant Mass - pi0s", 100, 0.0, 0.5);
   hIM_pi0_s9->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9 );

   hIM_pi0_s10 = new TH1F("hIM_pi0_s10","Invariant Mass - pi0s", 100, 0.0, 0.5);
   hIM_pi0_s10->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10 );

   // Hitograms in pT Bins

   hIM_pi0_s5_pT3 = new TH1F("hIM_pi0_s5_pT3","Invariant Mass - pi0s - pT = 3.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT3->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT3 );

   hIM_pi0_s6_pT3 = new TH1F("hIM_pi0_s6_pT3","Invariant Mass - pi0s - pT = 3.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT3->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT3 );

   hIM_pi0_s9_pT3 = new TH1F("hIM_pi0_s9_pT3","Invariant Mass - pi0s - pT = 3.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT3->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT3 );

   hIM_pi0_s10_pT3 = new TH1F("hIM_pi0_s10_pT3","Invariant Mass - pi0s - pT = 3.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT3->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT3 );

   hIM_pi0_s1_pT3 = new TH1F("hIM_pi0_s1_pT3","Invariant Mass - pi0s - pT = 3.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT3->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT3 );

   hIM_pi0_s2_pT3 = new TH1F("hIM_pi0_s2_pT3","Invariant Mass - pi0s - pT = 3.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT3->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT3 );

   hIM_pi0_pT3 = new TH1F("hIM_pi0_pT3","Invariant Mass - pi0s - pT = 3.5", 100, 0.0, 0.5);
   hIM_pi0_pT3->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT3 );

   hIM_pi0_s5_pT4 = new TH1F("hIM_pi0_s5_pT4","Invariant Mass - pi0s - pT = 4.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT4->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT4 );

   hIM_pi0_s6_pT4 = new TH1F("hIM_pi0_s6_pT4","Invariant Mass - pi0s - pT = 4.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT4->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT4 );

   hIM_pi0_s9_pT4 = new TH1F("hIM_pi0_s9_pT4","Invariant Mass - pi0s - pT = 4.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT4->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT4 );

   hIM_pi0_s10_pT4 = new TH1F("hIM_pi0_s10_pT4","Invariant Mass - pi0s - pT = 4.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT4->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT4 );

   hIM_pi0_s1_pT4 = new TH1F("hIM_pi0_s1_pT4","Invariant Mass - pi0s - pT = 4.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT4->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT4 );

   hIM_pi0_s2_pT4 = new TH1F("hIM_pi0_s2_pT4","Invariant Mass - pi0s - pT = 4.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT4->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT4 );

   hIM_pi0_pT4 = new TH1F("hIM_pi0_pT4","Invariant Mass - pi0s - pT = 4.5", 100, 0.0, 0.5);
   hIM_pi0_pT4->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT4 );

   hIM_pi0_s5_pT5 = new TH1F("hIM_pi0_s5_pT5","Invariant Mass - pi0s - pT = 5.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT5->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT5 );

   hIM_pi0_s6_pT5 = new TH1F("hIM_pi0_s6_pT5","Invariant Mass - pi0s - pT = 5.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT5->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT5 );

   hIM_pi0_s9_pT5 = new TH1F("hIM_pi0_s9_pT5","Invariant Mass - pi0s - pT = 5.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT5->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT5 );

   hIM_pi0_s10_pT5 = new TH1F("hIM_pi0_s10_pT5","Invariant Mass - pi0s - pT = 5.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT5->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT5 );

   hIM_pi0_s1_pT5 = new TH1F("hIM_pi0_s1_pT5","Invariant Mass - pi0s - pT = 5.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT5->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT5 );

   hIM_pi0_s2_pT5 = new TH1F("hIM_pi0_s2_pT5","Invariant Mass - pi0s - pT = 5.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT5->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT5 );

   hIM_pi0_pT5 = new TH1F("hIM_pi0_pT5","Invariant Mass - pi0s - pT = 5.5", 100, 0.0, 0.5);
   hIM_pi0_pT5->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT5 );

   hIM_pi0_s5_pT6 = new TH1F("hIM_pi0_s5_pT6","Invariant Mass - pi0s - pT = 6.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT6->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT6 );

   hIM_pi0_s6_pT6 = new TH1F("hIM_pi0_s6_pT6","Invariant Mass - pi0s - pT = 6.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT6->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT6 );

   hIM_pi0_s9_pT6 = new TH1F("hIM_pi0_s9_pT6","Invariant Mass - pi0s - pT = 6.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT6->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT6 );

   hIM_pi0_s10_pT6 = new TH1F("hIM_pi0_s10_pT6","Invariant Mass - pi0s - pT = 6.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT6->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT6 );

   hIM_pi0_s1_pT6 = new TH1F("hIM_pi0_s1_pT6","Invariant Mass - pi0s - pT = 6.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT6->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT6 );

   hIM_pi0_s2_pT6 = new TH1F("hIM_pi0_s2_pT6","Invariant Mass - pi0s - pT = 6.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT6->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT6 );

   hIM_pi0_pT6 = new TH1F("hIM_pi0_pT6","Invariant Mass - pi0s - pT = 6.5", 100, 0.0, 0.5);
   hIM_pi0_pT6->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT6 );

   hIM_pi0_s5_pT7 = new TH1F("hIM_pi0_s5_pT7","Invariant Mass - pi0s - pT = 7.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT7->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT7 );

   hIM_pi0_s6_pT7 = new TH1F("hIM_pi0_s6_pT7","Invariant Mass - pi0s - pT = 7.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT7->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT7 );

   hIM_pi0_s9_pT7 = new TH1F("hIM_pi0_s9_pT7","Invariant Mass - pi0s - pT = 7.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT7->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT7 );

   hIM_pi0_s10_pT7 = new TH1F("hIM_pi0_s10_pT7","Invariant Mass - pi0s - pT = 7.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT7->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT7 );

   hIM_pi0_s1_pT7 = new TH1F("hIM_pi0_s1_pT7","Invariant Mass - pi0s - pT = 7.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT7->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT7 );

   hIM_pi0_s2_pT7 = new TH1F("hIM_pi0_s2_pT7","Invariant Mass - pi0s - pT = 7.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT7->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT7 );

   hIM_pi0_pT7 = new TH1F("hIM_pi0_pT7","Invariant Mass - pi0s - pT = 7.5", 100, 0.0, 0.5);
   hIM_pi0_pT7->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT7 );

   hIM_pi0_s5_pT8 = new TH1F("hIM_pi0_s5_pT8","Invariant Mass - pi0s - pT = 8.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT8->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT8 );

   hIM_pi0_s6_pT8 = new TH1F("hIM_pi0_s6_pT8","Invariant Mass - pi0s - pT = 8.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT8->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT8 );

   hIM_pi0_s9_pT8 = new TH1F("hIM_pi0_s9_pT8","Invariant Mass - pi0s - pT = 8.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT8->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT8 );

   hIM_pi0_s10_pT8 = new TH1F("hIM_pi0_s10_pT8","Invariant Mass - pi0s - pT = 8.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT8->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT8 );

   hIM_pi0_s1_pT8 = new TH1F("hIM_pi0_s1_pT8","Invariant Mass - pi0s - pT = 8.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT8->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT8 );

   hIM_pi0_s2_pT8 = new TH1F("hIM_pi0_s2_pT8","Invariant Mass - pi0s - pT = 8.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT8->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT8 );

   hIM_pi0_pT8 = new TH1F("hIM_pi0_pT8","Invariant Mass - pi0s - pT = 8.5", 100, 0.0, 0.5);
   hIM_pi0_pT8->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT8 );

   hIM_pi0_s5_pT9 = new TH1F("hIM_pi0_s5_pT9","Invariant Mass - pi0s - pT = 9.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT9->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT9 );

   hIM_pi0_s6_pT9 = new TH1F("hIM_pi0_s6_pT9","Invariant Mass - pi0s - pT = 9.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT9->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT9 );

   hIM_pi0_s9_pT9 = new TH1F("hIM_pi0_s9_pT9","Invariant Mass - pi0s - pT = 9.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT9->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT9 );

   hIM_pi0_s10_pT9 = new TH1F("hIM_pi0_s10_pT9","Invariant Mass - pi0s - pT = 9.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT9->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT9 );

   hIM_pi0_s1_pT9 = new TH1F("hIM_pi0_s1_pT9","Invariant Mass - pi0s - pT = 9.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT9->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT9 );

   hIM_pi0_s2_pT9 = new TH1F("hIM_pi0_s2_pT9","Invariant Mass - pi0s - pT = 9.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT9->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT9 );

   hIM_pi0_pT9 = new TH1F("hIM_pi0_pT9","Invariant Mass - pi0s - pT = 9.5", 100, 0.0, 0.5);
   hIM_pi0_pT9->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT9 );

   hIM_pi0_s5_pT10 = new TH1F("hIM_pi0_s5_pT10","Invariant Mass - pi0s - pT = 10.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT10->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT10 );

   hIM_pi0_s6_pT10 = new TH1F("hIM_pi0_s6_pT10","Invariant Mass - pi0s - pT = 10.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT10->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT10 );

   hIM_pi0_s9_pT10 = new TH1F("hIM_pi0_s9_pT10","Invariant Mass - pi0s - pT = 10.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT10->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT10 );

   hIM_pi0_s10_pT10 = new TH1F("hIM_pi0_s10_pT10","Invariant Mass - pi0s - pT = 10.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT10->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT10 );

   hIM_pi0_s1_pT10 = new TH1F("hIM_pi0_s1_pT10","Invariant Mass - pi0s - pT = 10.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT10->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT10 );

   hIM_pi0_s2_pT10 = new TH1F("hIM_pi0_s2_pT10","Invariant Mass - pi0s - pT = 10.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT10->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT10 );

   hIM_pi0_pT10 = new TH1F("hIM_pi0_pT10","Invariant Mass - pi0s - pT = 10.5", 100, 0.0, 0.5);
   hIM_pi0_pT10->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT10 );

   hIM_pi0_s5_pT11 = new TH1F("hIM_pi0_s5_pT11","Invariant Mass - pi0s - pT = 11.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT11->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT11 );

   hIM_pi0_s6_pT11 = new TH1F("hIM_pi0_s6_pT11","Invariant Mass - pi0s - pT = 11.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT11->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT11 );

   hIM_pi0_s9_pT11 = new TH1F("hIM_pi0_s9_pT11","Invariant Mass - pi0s - pT = 11.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT11->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT11 );

   hIM_pi0_s10_pT11 = new TH1F("hIM_pi0_s10_pT11","Invariant Mass - pi0s - pT = 11.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT11->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT11 );

   hIM_pi0_s1_pT11 = new TH1F("hIM_pi0_s1_pT11","Invariant Mass - pi0s - pT = 11.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT11->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT11 );

   hIM_pi0_s2_pT11 = new TH1F("hIM_pi0_s2_pT11","Invariant Mass - pi0s - pT = 11.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT11->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT11 );

   hIM_pi0_pT11 = new TH1F("hIM_pi0_pT11","Invariant Mass - pi0s - pT = 11.5", 100, 0.0, 0.5);
   hIM_pi0_pT11->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT11 );

   hIM_pi0_s5_pT12 = new TH1F("hIM_pi0_s5_pT12","Invariant Mass - pi0s - pT = 12.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT12->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT12 );

   hIM_pi0_s6_pT12 = new TH1F("hIM_pi0_s6_pT12","Invariant Mass - pi0s - pT = 12.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT12->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT12 );

   hIM_pi0_s9_pT12 = new TH1F("hIM_pi0_s9_pT12","Invariant Mass - pi0s - pT = 12.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT12->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT12 );

   hIM_pi0_s10_pT12 = new TH1F("hIM_pi0_s10_pT12","Invariant Mass - pi0s - pT = 12.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT12->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT12 );

   hIM_pi0_s1_pT12 = new TH1F("hIM_pi0_s1_pT12","Invariant Mass - pi0s - pT = 12.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT12->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT12 );

   hIM_pi0_s2_pT12 = new TH1F("hIM_pi0_s2_pT12","Invariant Mass - pi0s - pT = 12.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT12->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT12 );

   hIM_pi0_pT12 = new TH1F("hIM_pi0_pT12","Invariant Mass - pi0s - pT = 12.5", 100, 0.0, 0.5);
   hIM_pi0_pT12->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT12 );

   hIM_pi0_s5_pT13 = new TH1F("hIM_pi0_s5_pT13","Invariant Mass - pi0s - pT = 13.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT13->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT13 );

   hIM_pi0_s6_pT13 = new TH1F("hIM_pi0_s6_pT13","Invariant Mass - pi0s - pT = 13.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT13->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT13 );

   hIM_pi0_s9_pT13 = new TH1F("hIM_pi0_s9_pT13","Invariant Mass - pi0s - pT = 13.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT13->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT13 );

   hIM_pi0_s10_pT13 = new TH1F("hIM_pi0_s10_pT13","Invariant Mass - pi0s - pT = 13.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT13->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT13 );

   hIM_pi0_s1_pT13 = new TH1F("hIM_pi0_s1_pT13","Invariant Mass - pi0s - pT = 13.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT13->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT13 );

   hIM_pi0_s2_pT13 = new TH1F("hIM_pi0_s2_pT13","Invariant Mass - pi0s - pT = 13.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT13->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT13 );

   hbunches = new TH1F("hbunches","Bunches", 130, -10.0, 120.0);
   hbunches->GetXaxis()->SetTitle("bunches");
   fOutput->Add( hbunches );

   hbunches5 = new TH1F("hbunches5","Bunches-s5", 130, -10.0, 120.0);
   hbunches5->GetXaxis()->SetTitle("bunches-s5");
   fOutput->Add( hbunches5 );

   hbunches6 = new TH1F("hbunches6","Bunches-s6", 130, -10.0, 120.0);
   hbunches6->GetXaxis()->SetTitle("bunches-s6");
   fOutput->Add( hbunches6 );

   hbunches9 = new TH1F("hbunches9","Bunches-s9", 130, -10.0, 120.0);
   hbunches9->GetXaxis()->SetTitle("bunches-s9");
   fOutput->Add( hbunches9 );

   hbunches10 = new TH1F("hbunches10","Bunches-s10", 130, -10.0, 120.0);
   hbunches10->GetXaxis()->SetTitle("bunches-s10");
   fOutput->Add( hbunches10 );

   hIM_pi0_pT13 = new TH1F("hIM_pi0_pT13","Invariant Mass - pi0s - pT = 13.5", 100, 0.0, 0.5);
   hIM_pi0_pT13->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT13 );

   hIM_pi0_s5_pT14 = new TH1F("hIM_pi0_s5_pT14","Invariant Mass - pi0s - pT = 14.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT14->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT14 );

   hIM_pi0_s6_pT14 = new TH1F("hIM_pi0_s6_pT14","Invariant Mass - pi0s - pT = 14.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT14->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT14 );

   hIM_pi0_s9_pT14 = new TH1F("hIM_pi0_s9_pT14","Invariant Mass - pi0s - pT = 14.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT14->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT14 );

   hIM_pi0_s10_pT14 = new TH1F("hIM_pi0_s10_pT14","Invariant Mass - pi0s - pT = 14.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT14->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT14 );

   hIM_pi0_s1_pT14 = new TH1F("hIM_pi0_s1_pT14","Invariant Mass - pi0s - pT = 14.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT14->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT14 );

   hIM_pi0_s2_pT14 = new TH1F("hIM_pi0_s2_pT14","Invariant Mass - pi0s - pT = 14.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT14->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT14 );

   hIM_pi0_pT14 = new TH1F("hIM_pi0_pT14","Invariant Mass - pi0s - pT = 14.5", 100, 0.0, 0.5);
   hIM_pi0_pT14->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT14 );

   hIM_pi0_s5_pT15 = new TH1F("hIM_pi0_s5_pT15","Invariant Mass - pi0s - pT = 15.5", 100, 0.0, 0.5);
   hIM_pi0_s5_pT15->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s5_pT15 );

   hIM_pi0_s6_pT15 = new TH1F("hIM_pi0_s6_pT15","Invariant Mass - pi0s - pT = 15.5", 100, 0.0, 0.5);
   hIM_pi0_s6_pT15->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s6_pT15 );

   hIM_pi0_s9_pT15 = new TH1F("hIM_pi0_s9_pT15","Invariant Mass - pi0s - pT = 15.5", 100, 0.0, 0.5);
   hIM_pi0_s9_pT15->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s9_pT15 );

   hIM_pi0_s10_pT15 = new TH1F("hIM_pi0_s10_pT15","Invariant Mass - pi0s - pT = 15.5", 100, 0.0, 0.5);
   hIM_pi0_s10_pT15->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s10_pT15 );

   hIM_pi0_s1_pT15 = new TH1F("hIM_pi0_s1_pT15","Invariant Mass - pi0s - pT = 15.5", 100, 0.0, 0.5);
   hIM_pi0_s1_pT15->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s1_pT15 );

   hIM_pi0_s2_pT15 = new TH1F("hIM_pi0_s2_pT15","Invariant Mass - pi0s - pT = 15.5", 100, 0.0, 0.5);
   hIM_pi0_s2_pT15->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_s2_pT15 );

   hIM_pi0_pT15 = new TH1F("hIM_pi0_pT15","Invariant Mass - pi0s - pT = 15.5", 100, 0.0, 0.5);
   hIM_pi0_pT15->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_pT15 );

   hIM_eta = new TH1F("hIM_eta","Invariant Mass - etas", 100, 0.3, 1.1);
   hIM_eta->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_eta );

   hIM_eta_pT5 = new TH1F("hIM_eta_pT5","Invariant Mass - etas", 100, 0.3, 1.1);
   hIM_eta_pT5->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_eta_pT5 );

   hIM_eta_pT7 = new TH1F("hIM_eta_pT7","Invariant Mass - etas", 100, 0.3, 1.1);
   hIM_eta_pT7->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_eta_pT7 );

   hIM_eta_pT9 = new TH1F("hIM_eta_pT9","Invariant Mass - etas", 100, 0.3, 1.1);
   hIM_eta_pT9->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_eta_pT9 );

   hIM_eta_pT11 = new TH1F("hIM_eta_pT11","Invariant Mass - etas", 100, 0.3, 1.1);
   hIM_eta_pT11->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_eta_pT11 );

   hIM_eta_pT13 = new TH1F("hIM_eta_pT13","Invariant Mass - etas", 100, 0.3, 1.1);
   hIM_eta_pT13->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_eta_pT13 );

   hIM_eta_pT15 = new TH1F("hIM_eta_pT15","Invariant Mass - etas", 100, 0.3, 1.1);
   hIM_eta_pT15->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_eta_pT15 );

   hIM_eta_pT17 = new TH1F("hIM_eta_pT17","Invariant Mass - etas", 100, 0.3, 1.1);
   hIM_eta_pT17->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_eta_pT17 );

   hspin = new TH1F("hspin","Spin", 15, 0.0, 15.0);
   hspin->GetXaxis()->SetTitle("spin bin");
   fOutput->Add( hspin );

   hEgam_pT3 = new TH1F("hEgam_pT3","Energy of the high energy photon - pT = 3.5", 100, 0.0, 20.);
   hEgam_pT3->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT3 );

   hEgam_pT4 = new TH1F("hEgam_pT4","Energy of the high energy photon - pT = 4.5", 100, 0.0, 20.);
   hEgam_pT4->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT4 );

   hEgam_pT5 = new TH1F("hEgam_pT5","Energy of the high energy photon - pT = 5.5", 100, 0.0, 20.);
   hEgam_pT5->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT5 );

   hEgam_pT6 = new TH1F("hEgam_pT6","Energy of the high energy photon - pT = 6.5", 100, 0.0, 20.);
   hEgam_pT6->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT6 );

   hEgam_pT7 = new TH1F("hEgam_pT7","Energy of the high energy photon - pT = 7.5", 100, 0.0, 20.);
   hEgam_pT7->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT7 );

   hEgam_pT8 = new TH1F("hEgam_pT8","Energy of the high energy photon - pT = 8.5", 100, 0.0, 20.);
   hEgam_pT8->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT8 );

   hEgam_pT9 = new TH1F("hEgam_pT9","Energy of the high energy photon - pT = 9.5", 100, 0.0, 20.);
   hEgam_pT9->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT9 );

   hEgam_pT10 = new TH1F("hEgam_pT10","Energy of the high energy photon - pT = 10.5", 100, 0.0, 20.);
   hEgam_pT10->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT10 );

   hEgam_pT11 = new TH1F("hEgam_pT11","Energy of the high energy photon - pT = 11.5", 100, 0.0, 20.);
   hEgam_pT11->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT11 );

   hEgam_pT12 = new TH1F("hEgam_pT12","Energy of the high energy photon - pT = 12.5", 100, 0.0, 20.);
   hEgam_pT12->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT12 );

   hEgam_pT13 = new TH1F("hEgam_pT13","Energy of the high energy photon - pT = 13.5", 100, 0.0, 20.);
   hEgam_pT13->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT13 );

   hEgam_pT14 = new TH1F("hEgam_pT14","Energy of the high energy photon - pT = 14.5", 100, 0.0, 20.);
   hEgam_pT14->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT14 );

   hEgam_pT15 = new TH1F("hEgam_pT15","Energy of the high energy photon - pT = 15.5", 100, 0.0, 20.);
   hEgam_pT15->GetXaxis()->SetTitle("Photon Energy in GeV");
   fOutput->Add( hEgam_pT15 );

   cout << "Defined pi0 histogram - tdss" << endl; 

   //cout << "-----> COMPLETED Pi0spinSelector::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t Pi0spinSelector::Process(Long64_t entry) {

   // check trigger and jump out now (with no error) if it fails
    if( !eventPassesTrigger( entry ) )
      return kTRUE;

   // get pi0s
   assert( getPi0s(entry) == 0 );

   // jump out now if no pi0s this event
   if( mPairVec.empty() )
      return kTRUE;

   // iterate over rec pairs and fill histograms
   std::vector< std::pair< const EEmc2ParticleCandidate_t*, Int_t > >::iterator pairIter;

   for( pairIter = mPairVec.begin(); pairIter != mPairVec.end(); ++pairIter ){
      const EEmc2ParticleCandidate_t* recPair = pairIter->first;

      //   std::list< EEmc2ParticleCandidate_t >::iterator recPairIter, recPairIter2;
      //            EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx1 );
      //            EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx2 );
      Double_t M = recPair->M;
      Double_t pT = recPair->PT;
      Double_t xF = recPair->momentum.Pz() * 2 / mRootS;
      Double_t eta = recPair->momentum.Eta();
      Double_t phi = recPair->momentum.Phi();
      Int_t pTBin = pairIter->second;

      //      Double_t Egam1 = hit1->eTow;
 
      //     cout << "Pi0 mass - tdss " << M << endl; 

      Int_t xFBin = 0;
      while( xFBin <= nBinsXF && mXFbins[xFBin] < xF )
         ++xFBin;
      --xFBin;  // want 1st valid bin to be 0th bin

      // set range of phi to +/- Pi
      if (phi >  TMath::Pi()) phi -= 2*TMath::Pi();
      if (phi < -TMath::Pi()) phi += 2*TMath::Pi();

      Int_t hemi = 0;
      TVector3 spinVec; // spin vector
      if (phi>0&&phi<=TMath::Pi()) {
         spinVec.SetXYZ(0, 1, 0); // always calculate as "spin-up"
         hemi = 0;
      } else {
         spinVec.SetXYZ(0,-1,0);  // always calculate as "spin-down"
         hemi = 1;
      };

      // compute phi_S
      spinVec.RotateZ(-1*phi);
      Double_t phiS = spinVec.Phi();

      // set range of phiS to +/- Pi
      if (phiS >  TMath::Pi()) phiS -= 2*TMath::Pi();
      if (phiS < -TMath::Pi()) phiS += 2*TMath::Pi();

      Int_t spinBin = TOT;
      Int_t spintest = 0;
      if( mSpinInfo->getSpin4() == 5 ){
	spinBin = S5;
	spintest = 5;}
      else if( mSpinInfo->getSpin4() == 6 ){
	spinBin = S6;
	spintest = 6;}
      else if( mSpinInfo->getSpin4() == 9 ){
	spinBin = S9;
	spintest = 9;}
      else if( mSpinInfo->getSpin4() == 10 ){
	spinBin = S10;
	spintest = 10;}

      //   	cout << "Spin = " << spintest << endl;


      // start filling
      hMpTA->Fill( M, pT );
      hMpTB->Fill( M, pT );
      hMxF->Fill( M, xF );
      hIM_pi0_tot->Fill( M );     //tdss
      if(M > 0.3)hIM_eta->Fill( M );     //tdss
      if(pT>=3.0 && pT<5.0 && M>0.3)hIM_eta_pT5->Fill( M );
      if(pT>=5.0 && pT<7.0 && M>0.3)hIM_eta_pT7->Fill( M );
      if(pT>=7.0 && pT<10.0 && M>0.3)hIM_eta_pT9->Fill( M );
      if(pT>=9.0 && pT<11.0 && M>0.3)hIM_eta_pT11->Fill( M );
      if(pT>=11.0 && pT<13.0 && M>0.3)hIM_eta_pT13->Fill( M );
      if(pT>=13.0 && pT<15.0 && M>0.3)hIM_eta_pT15->Fill( M );
      if(pT>=15.0 && pT<17.0 && M>0.3)hIM_eta_pT17->Fill( M );
      
      hspin->Fill( spintest );

      // grab the spin info and throw out if in the abort gaps
      assert( mSpinInfoBranch );
      mSpinInfoBranch->GetEntry( entry );
      UShort_t bXing = mSpinInfo->getBunchCrossing7bit();
      hbunches->Fill( bXing );
      if(spintest ==5)hbunches5->Fill( bXing );
      if(spintest ==6)hbunches6->Fill( bXing );
      if(spintest ==9)hbunches9->Fill( bXing );
      if(spintest ==10)hbunches10->Fill( bXing );

      /*     if(pT>=3.0 && pT<4.0)hEgam_pT3->Fill( Egam1 );
      if(pT>=4.0 && pT<5.0)hEgam_pT4->Fill( Egam1 );
      if(pT>=5.0 && pT<6.0)hEgam_pT5->Fill( Egam1 );
      if(pT>=6.0 && pT<7.0)hEgam_pT6->Fill( Egam1 );
      if(pT>=7.0 && pT<8.0)hEgam_pT7->Fill( Egam1 );
      if(pT>=8.0 && pT<9.0)hEgam_pT8->Fill( Egam1 );
      if(pT>=9.0 && pT<10.0)hEgam_pT9->Fill( Egam1 );
      if(pT>=10.0 && pT<11.0)hEgam_pT10->Fill( Egam1 );
      if(pT>=11.0 && pT<12.0)hEgam_pT11->Fill( Egam1 );
      if(pT>=12.0 && pT<13.0)hEgam_pT12->Fill( Egam1 );
      if(pT>=13.0 && pT<14.0)hEgam_pT13->Fill( Egam1 );
      if(pT>=14.0 && pT<15.0)hEgam_pT14->Fill( Egam1 );
      if(pT>=15.0 && pT<16.0)hEgam_pT15->Fill( Egam1 );

      */      // only fill if valid polarization

      //	cout << "Spin All" << spintest << endl;

      if(spintest == 5){
	hIM_pi0_s5->Fill( M ); 
	if(pT>=3.0 && pT<4.0){
	  hIM_pi0_s5_pT3->Fill( M );
	  hIM_pi0_s1_pT3->Fill( M );
	  hIM_pi0_pT3->Fill( M );
	}
	  
	if(pT>=4.0 && pT<5.0){
	  hIM_pi0_s5_pT4->Fill( M );
	  hIM_pi0_s1_pT4->Fill( M );
	  hIM_pi0_pT4->Fill( M );
	}
	if(pT>=5.0 && pT<6.0){
	  hIM_pi0_s5_pT5->Fill( M );
	  hIM_pi0_s1_pT5->Fill( M );
	  hIM_pi0_pT5->Fill( M );
	}
	if(pT>=6.0 && pT<7.0){
	  hIM_pi0_s5_pT6->Fill( M );
	  hIM_pi0_s1_pT6->Fill( M );
	  hIM_pi0_pT6->Fill( M );
	}
	if(pT>=7.0 && pT<8.0){
	  hIM_pi0_s5_pT7->Fill( M );
	  hIM_pi0_s1_pT7->Fill( M );
	  hIM_pi0_pT7->Fill( M );
	}
	if(pT>=8.0 && pT<9.0){
	  hIM_pi0_s5_pT8->Fill( M );
	  hIM_pi0_s1_pT8->Fill( M );
	  hIM_pi0_pT8->Fill( M );
	}
	if(pT>=9.0 && pT<10.0){
	  hIM_pi0_s5_pT9->Fill( M );
	  hIM_pi0_s1_pT9->Fill( M );
	  hIM_pi0_pT9->Fill( M );
	}
	if(pT>=10.0 && pT<11.0){
	  hIM_pi0_s5_pT10->Fill( M );
	  hIM_pi0_s1_pT10->Fill( M );
	  hIM_pi0_pT10->Fill( M );
	}
	if(pT>=11.0 && pT<12.0){
	  hIM_pi0_s5_pT11->Fill( M );
	  hIM_pi0_s1_pT11->Fill( M );
	  hIM_pi0_pT11->Fill( M );
	}
	if(pT>=12.0 && pT<13.0){
	  hIM_pi0_s5_pT12->Fill( M );
	  hIM_pi0_s1_pT12->Fill( M );
	  hIM_pi0_pT12->Fill( M );
	}
	if(pT>=13.0 && pT<14.0){
	  hIM_pi0_s5_pT13->Fill( M );
	  hIM_pi0_s1_pT13->Fill( M );
	  hIM_pi0_pT13->Fill( M );
	}
	if(pT>=14.0 && pT<15.0){
	  hIM_pi0_s5_pT14->Fill( M );
	  hIM_pi0_s1_pT14->Fill( M );
	  hIM_pi0_pT14->Fill( M );
	}
	if(pT>=15.0 && pT<16.0){
	  hIM_pi0_s5_pT15->Fill( M );
	  hIM_pi0_s1_pT15->Fill( M );
	  hIM_pi0_pT15->Fill( M );
	}
      }
      if(spintest == 6){
	hIM_pi0_s6->Fill( M ); 
	if(pT>=3.0 && pT<4.0){
	  hIM_pi0_s6_pT3->Fill( M );
	  hIM_pi0_s2_pT3->Fill( M );
	  hIM_pi0_pT3->Fill( M );
	}
	if(pT>=4.0 && pT<5.0){
	  hIM_pi0_s6_pT4->Fill( M );
	  hIM_pi0_s2_pT4->Fill( M );
	  hIM_pi0_pT4->Fill( M );
	}
	if(pT>=5.0 && pT<6.0){
	  hIM_pi0_s6_pT5->Fill( M );
	  hIM_pi0_s2_pT5->Fill( M );
	  hIM_pi0_pT5->Fill( M );
	}
	if(pT>=6.0 && pT<7.0){
	  hIM_pi0_s6_pT6->Fill( M );
	  hIM_pi0_s2_pT6->Fill( M );
	  hIM_pi0_pT6->Fill( M );
	}
	if(pT>=7.0 && pT<8.0){
	  hIM_pi0_s6_pT7->Fill( M );
	  hIM_pi0_s2_pT7->Fill( M );
	  hIM_pi0_pT7->Fill( M );
	}
	if(pT>=8.0 && pT<9.0){
	  hIM_pi0_s6_pT8->Fill( M );
	  hIM_pi0_s2_pT8->Fill( M );
	  hIM_pi0_pT8->Fill( M );
	}
	if(pT>=9.0 && pT<10.0){
	  hIM_pi0_s6_pT9->Fill( M );
	  hIM_pi0_s2_pT9->Fill( M );
	  hIM_pi0_pT9->Fill( M );
	}
	if(pT>=10.0 && pT<11.0){
	  hIM_pi0_s6_pT10->Fill( M );
	  hIM_pi0_s2_pT10->Fill( M );
	  hIM_pi0_pT10->Fill( M );
	}
	if(pT>=11.0 && pT<12.0){
	  hIM_pi0_s6_pT11->Fill( M );
	  hIM_pi0_s2_pT11->Fill( M );
	  hIM_pi0_pT11->Fill( M );
	}
	if(pT>=12.0 && pT<13.0){
	  hIM_pi0_s6_pT12->Fill( M );
	  hIM_pi0_s2_pT12->Fill( M );
	  hIM_pi0_pT12->Fill( M );
	}
	if(pT>=13.0 && pT<14.0){
	  hIM_pi0_s6_pT13->Fill( M );
	  hIM_pi0_s2_pT13->Fill( M );
	  hIM_pi0_pT13->Fill( M );
	}
	if(pT>=14.0 && pT<15.0){
	  hIM_pi0_s6_pT14->Fill( M );
	  hIM_pi0_s2_pT14->Fill( M );
	  hIM_pi0_pT14->Fill( M );
	}
	if(pT>=15.0 && pT<16.0){
	  hIM_pi0_s6_pT15->Fill( M );
	  hIM_pi0_s2_pT15->Fill( M );
	  hIM_pi0_pT15->Fill( M );
	}
      }

      if(spintest == 9){
	hIM_pi0_s9->Fill( M ); 
	if(pT>=3.0 && pT<4.0){
	  hIM_pi0_s9_pT3->Fill( M );
	  hIM_pi0_s2_pT3->Fill( M );
	  hIM_pi0_pT3->Fill( M );
	}
	if(pT>=4.0 && pT<5.0){
	  hIM_pi0_s9_pT4->Fill( M );
	  hIM_pi0_s2_pT4->Fill( M );
	  hIM_pi0_pT4->Fill( M );
	}
	if(pT>=5.0 && pT<6.0){
	  hIM_pi0_s9_pT5->Fill( M );
	  hIM_pi0_s2_pT5->Fill( M );
	  hIM_pi0_pT5->Fill( M );
	}
	if(pT>=6.0 && pT<7.0){
	  hIM_pi0_s9_pT6->Fill( M );
	  hIM_pi0_s2_pT6->Fill( M );
	  hIM_pi0_pT6->Fill( M );
	}
	if(pT>=7.0 && pT<8.0){
	  hIM_pi0_s9_pT7->Fill( M );
	  hIM_pi0_s2_pT7->Fill( M );
	  hIM_pi0_pT7->Fill( M );
	}
	if(pT>=8.0 && pT<9.0){
	  hIM_pi0_s9_pT8->Fill( M );
	  hIM_pi0_s2_pT8->Fill( M );
	  hIM_pi0_pT8->Fill( M );
	}
	if(pT>=9.0 && pT<10.0){
	  hIM_pi0_s9_pT9->Fill( M );
	  hIM_pi0_s2_pT9->Fill( M );
	  hIM_pi0_pT9->Fill( M );
	}
	if(pT>=10.0 && pT<11.0){
	  hIM_pi0_s9_pT10->Fill( M );
	  hIM_pi0_s2_pT10->Fill( M );
	  hIM_pi0_pT10->Fill( M );
	}
	if(pT>=11.0 && pT<12.0){
	  hIM_pi0_s9_pT11->Fill( M );
	  hIM_pi0_s2_pT11->Fill( M );
	  hIM_pi0_pT11->Fill( M );
	}
	if(pT>=12.0 && pT<13.0){
	  hIM_pi0_s9_pT12->Fill( M );
	  hIM_pi0_s2_pT12->Fill( M );
	  hIM_pi0_pT12->Fill( M );
	}
	if(pT>=13.0 && pT<14.0){
	  hIM_pi0_s9_pT13->Fill( M );
	  hIM_pi0_s2_pT13->Fill( M );
	  hIM_pi0_pT13->Fill( M );
	}
	if(pT>=14.0 && pT<15.0){
	  hIM_pi0_s9_pT14->Fill( M );
	  hIM_pi0_s2_pT14->Fill( M );
	  hIM_pi0_pT14->Fill( M );
	}
	if(pT>=15.0 && pT<16.0){
	  hIM_pi0_s9_pT15->Fill( M );
	  hIM_pi0_s2_pT15->Fill( M );
	  hIM_pi0_pT15->Fill( M );
	}
      }
      if(spintest == 10){
	hIM_pi0_s10->Fill( M );
	if(pT>=3.0 && pT<4.0){
	  hIM_pi0_s10_pT3->Fill( M );
	  hIM_pi0_s1_pT3->Fill( M );
	  hIM_pi0_pT3->Fill( M );
	}
	if(pT>=4.0 && pT<5.0){
	  hIM_pi0_s10_pT4->Fill( M );
	  hIM_pi0_s1_pT4->Fill( M );
	  hIM_pi0_pT4->Fill( M );
	}
	if(pT>=5.0 && pT<6.0){
	  hIM_pi0_s10_pT5->Fill( M );
	  hIM_pi0_s1_pT5->Fill( M );
	  hIM_pi0_pT5->Fill( M );
	}
	if(pT>=6.0 && pT<7.0){
	  hIM_pi0_s10_pT6->Fill( M );
	  hIM_pi0_s1_pT6->Fill( M );
	  hIM_pi0_pT6->Fill( M );
	}
	if(pT>=7.0 && pT<8.0){
	  hIM_pi0_s10_pT7->Fill( M );
	  hIM_pi0_s1_pT7->Fill( M );
	  hIM_pi0_pT7->Fill( M );
	}
	if(pT>=8.0 && pT<9.0){
	  hIM_pi0_s10_pT8->Fill( M );
	  hIM_pi0_s1_pT8->Fill( M );
	  hIM_pi0_pT8->Fill( M );
	}
	if(pT>=9.0 && pT<10.0){
	  hIM_pi0_s10_pT9->Fill( M );
	  hIM_pi0_s1_pT9->Fill( M );
	  hIM_pi0_pT9->Fill( M );
	}
	if(pT>=10.0 && pT<11.0){
	  hIM_pi0_s10_pT10->Fill( M );
	  hIM_pi0_s1_pT10->Fill( M );
	  hIM_pi0_pT10->Fill( M );
	}
	if(pT>=11.0 && pT<12.0){
	  hIM_pi0_s10_pT11->Fill( M );
	  hIM_pi0_s1_pT11->Fill( M );
	  hIM_pi0_pT11->Fill( M );
	}
	if(pT>=12.0 && pT<13.0){
	  hIM_pi0_s10_pT12->Fill( M );
	  hIM_pi0_s1_pT12->Fill( M );
	  hIM_pi0_pT12->Fill( M );
	}
	if(pT>=13.0 && pT<14.0){
	  hIM_pi0_s10_pT13->Fill( M );
	  hIM_pi0_s1_pT13->Fill( M );
	  hIM_pi0_pT13->Fill( M );
	}
	if(pT>=14.0 && pT<15.0){
	  hIM_pi0_s10_pT14->Fill( M );
	  hIM_pi0_s1_pT14->Fill( M );
	  hIM_pi0_pT14->Fill( M );
	}
	if(pT>=15.0 && pT<16.0){
	  hIM_pi0_s10_pT15->Fill( M );
	  hIM_pi0_s1_pT15->Fill( M );
	  hIM_pi0_pT15->Fill( M );
	}
      }

   };

   // no errors
   return kTRUE;
};

void Pi0spinSelector::Terminate(){
   // nothing to do here for now...
};

ClassImp(Pi0spinSelector);

/*
 * $Id: Pi0spinSelector.cxx,v 1.3 2012/12/04 22:34:23 sgliske Exp $
 * $Log: Pi0spinSelector.cxx,v $
 * Revision 1.3  2012/12/04 22:34:23  sgliske
 * updates
 *
 * Revision 1.2  2012/12/03 23:15:13  sgliske
 * updates
 *
 * Revision 1.1  2012/11/26 22:04:53  sgliske
 * Main starting selector for data to compute cross section and spin asymetries
 *
 * 
 */
