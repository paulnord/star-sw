/* 
 * \author S. Gliske, Aug 2012
 *
 * For description, see header.
 *
 */

//#define DEBUG

#include <TROOT.h>
#include <TTree.h>
#include "TChain.h"
#include <TFile.h>
#include <TSelector.h>
#include <TGraph.h>
#include <TClonesArray.h>
#include <TList.h>
#include "TVector3.h"
#include <assert.h>
#include <TMath.h>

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

#include "Pi0selector.h"

// constants

// Constructor: initialize all the pointers to zero.
Pi0selector::Pi0selector( TTree *) :
   TriggerUser(), Pi0user(), mUseTriggerCut(true), mGetNTowers(false) {

  //   requireBxingCut(1); tdss changed to 0

   requireBxingCut(0);

   // nothing else to do
};

Pi0selector::~Pi0selector(){
   // nothing to do
};

void Pi0selector::Init( TTree* tree1 ){
   //cout << "modifiedPi0Selector::Init( TTree* tree1 )" << endl;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initilize the trigger portion
   initTriggers( tree1 );

   // initialize the pi0 portion
   initPi0s( tree1, fOption );
   
   // initialize the nTowers portion. This is sloooowwwwww- cnoga
   if (mGetNTowers) initNTowers( tree1, fOption);
   
   //**************************************************
   //                Define the histograms
   //**************************************************

   cout << "Define Histograms" << endl;

   // These two histos will grab every entry they can from the pi0 vector.
   // There are cuts within the Pi0User::getpi0s method that will apply cuts,
   // so if there are cuts not shown here that is likely the first place to look
   std::string hIM_pi0_all_title = "Invariant Mass - pi0s" + std::string(mUseTriggerCut ? " | EHT0 Trigger Cut " : "");
   hIM_pi0_all = new TH1F("hIM_pi0_all", hIM_pi0_all_title.c_str(), 100, 0, 20.0);
   hIM_pi0_all->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_all );

   std::string hPT_pi0_all_title = "Transverse Momentum - pi0s" + std::string(mUseTriggerCut ? " | EHT0 Trigger Cut " : "");
   hPT_pi0_all = new TH1F("hPT_pi0_all", hPT_pi0_all_title.c_str(), 100, 0, 30.0);
   hPT_pi0_all->GetXaxis()->SetTitle("pi0.PT");
   fOutput->Add( hPT_pi0_all );
   
   std::string hIM_pi0_cut_title = "Invariant Mass - pi0s | 0 < pi0.M < 0.3" + std::string(mUseTriggerCut ? " | EHT0 Trigger Cut " : "");
   hIM_pi0_cut = new TH1F("hIM_pi0_cut", hIM_pi0_cut_title.c_str(), 100, 0, 0.3);
   hIM_pi0_cut->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_cut );
   
   std::string hIM_pi0_mid_cut_title = "Invariant Mass - pi0s | 0 < pi0.M < 1.0" + std::string(mUseTriggerCut ? " | EHT0 Trigger Cut " : "");
   hIM_pi0_cut_mid = new TH1F("hIM_pi0_cut_mid", hIM_pi0_mid_cut_title.c_str(), 100, 0, 1.0);
   hIM_pi0_cut_mid->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_cut_mid );
   
   std::string hIM_pi0_wide_cut_title = "Invariant Mass - pi0s | 0 < pi0.M < 1.5" + std::string(mUseTriggerCut ? " | EHT0 Trigger Cut " : "");
   hIM_pi0_cut_wide = new TH1F("hIM_pi0_cut_wide", hIM_pi0_wide_cut_title.c_str(), 100, 0, 1.5);
   hIM_pi0_cut_wide->GetXaxis()->SetTitle("Invariant Mass in GeV/c^2");
   fOutput->Add( hIM_pi0_cut_wide );
   
   std::string hPT_pi0_cut_title = "Transverse Momentum - pi0s | 0 <= pi0.PT < 30" + std::string(mUseTriggerCut ? " | EHT0 Trigger Cut " : "" );
   hPT_pi0_cut = new TH1F("hPT_pi0_cut", hPT_pi0_cut_title.c_str(), 100, 0, 30.0);
   hPT_pi0_cut->GetXaxis()->SetTitle("pi0.PT");
   fOutput->Add( hPT_pi0_cut );
   
   if (mGetNTowers) {
      std::string hNTowers_all_title = "nTowers" + std::string(mUseTriggerCut ? " | EHT0 Trigger Cut " : "" );
      hNTowers_all = new TH1F("hNTowers_all", hNTowers_all_title.c_str(), 15, 0, 15.0);
      hNTowers_all->GetXaxis()->SetTitle("nTowers");
      fOutput->Add( hNTowers_all );
      
      std::string hNTowers_mass_cut_title = "nTowers | 0.125 < pi0.M < 0.145" + std::string(mUseTriggerCut ? " | EHT0 Trigger Cut " : "" );
      hNTowers_mass_cut = new TH1F("hNTowers_mass_cut", hNTowers_mass_cut_title.c_str(), 15, 0, 15.0);
      hNTowers_mass_cut->GetXaxis()->SetTitle("nTowers");
      fOutput->Add( hNTowers_mass_cut );
   }
   
   cout << "End Defining Histograms" << endl;
}

   //************************************************************************
   //                Processing Events - one by one
   //************************************************************************

Bool_t Pi0selector::Process(Long64_t entry) {
  
   // check trigger and jump out now (with no error) if it fails
   if( !eventPassesTrigger( entry ) && mUseTriggerCut ) {
    //std::cout << "TC FAIL = " << entry << "\n";
    return kTRUE;
   } else {
    //std::cout << "TC PASS = " << entry << "\n";
   }

   // get pi0s
   assert( getPi0s(entry) == 0 );
   
   // get nTowers
   if (mGetNTowers) {
      assert( getNTowers(entry) == 0);
      // fill the histogram with the nTowers entry
      hNTowers_all->Fill(mNTowers);
   }
  
   // jump out now if no pi0s this event
   if( mPairVec.empty() ) {
      //std::cout << "There are no pi0s in entry: " << entry << "\n";
      return kTRUE;
   }
  
   // iterate over rec pairs and fill histograms
   std::vector< std::pair< const EEmc2ParticleCandidate_t*, Int_t > >::iterator pairIter;

   for( pairIter = mPairVec.begin(); pairIter != mPairVec.end(); ++pairIter ){
      const EEmc2ParticleCandidate_t* recPair = pairIter->first;

      // Define parameters for applying cuts and histogramming
      Double_t M = recPair-> M;
      Double_t pT= recPair-> PT;
      
   //************************************************************************
   //                Fill Histograms - After analysing each event
   //************************************************************************

      // print mass, entry number, pT of each
      // std::cout << "TC PASS | Mass: " << M << " | Entry Number: " << entry << " | pT: " << pT << "\n";
      
      
      // No Further Cuts Histograms
      hIM_pi0_all->Fill( M );
      hPT_pi0_all->Fill( pT );
      
      // small mass cut for nTowers.
      // will fill the histo with each entry that passes.
      // its a strange cut, so the implementation is also 
      if( M > 0.125 && M < 0.145 && mGetNTowers){
	hNTowers_mass_cut->Fill(mNTowers);
      }
      
      if (pT >= 0 && pT < 30) hPT_pi0_cut -> Fill( pT );
      if (M > 0 && M < 0.3) hIM_pi0_cut -> Fill( M );
      if (M > 0 && M < 1.0) hIM_pi0_cut_mid -> Fill( M );
      if (M > 0 && M < 1.5) hIM_pi0_cut_wide -> Fill( M );
      
      /* This is cut out because of an issue with the assert failing when
       * dealing with strange near zero mass entries that had absurdly
       * high ePre1 values. (i.e. 1.37e+17) They likely had negative pTBins.
       * FIXME confirm the negative bin existence -cnoga
      Int_t pTBin = pairIter->second;
      assert( pTBin >= -2147483647 && pTBin <= nBinsPT ); 
      */            
      
   };
   return kTRUE;
};
void Pi0selector::Terminate(){
};
ClassImp(Pi0selector);

//<<<<<<< Pi0selector.cxx
//=======
/*
 * $Id: Pi0selector.cxx,v 1.5 2013/02/21 22:00:16 sgliske Exp $
 * $Log: Pi0selector.cxx,v $
 * Revision 1.5  2013/02/21 22:00:16  sgliske
 * general update
 *
 * Revision 1.4  2012/12/04 22:34:23  sgliske
 * updates
 *
 * Revision 1.3  2012/11/29 18:23:11  sgliske
 * update
 *
 * Revision 1.2  2012/11/29 18:21:25  sgliske
 * update
 *
 * Revision 1.1  2012/11/29 18:14:42  sgliske
 * creation
 *
 * Revision 1.1  2012/11/26 22:04:53  sgliske
 * Main starting selector for data to compute cross section and spin asymetries
 *
 * 
 */
//>>>>>>> 1.5
