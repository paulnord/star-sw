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

#include "Pi0spinMpTSelector.h"

// constants

// Constructor: initialize all the pointers to zero.
Pi0spinMpTSelector::Pi0spinMpTSelector( TTree *) :
   TriggerUser(), Pi0user() {

   requireBxingCut(1);

   // nothing else to do
};

Pi0spinMpTSelector::~Pi0spinMpTSelector(){
   // nothing to do
};

// Initialize
void Pi0spinMpTSelector::Init( TTree* tree1 ){
   //cout << "Pi0spinMpTSelector::Init( TTree* tree1 )" << endl;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initilize the trigger portion
   initTriggers( tree1 );

   // initialize the pi0 portion
   initPi0s( tree1, fOption );

   // construct the histograms

   hM_s5   = new TH2F( "hMpT_s5",  "M_{#gamma#gamma} vs. P_{T} (s5);M_{#gamma#gamma} [GeV];P_{T} Bin Number]", 120, 0, 0.6, nBinsPT, 0, nBinsPT );
   hM_s6   = new TH2F( "hMpT_s6",  "M_{#gamma#gamma} vs. P_{T} (s6);M_{#gamma#gamma} [GeV];P_{T} Bin Number]", 120, 0, 0.6, nBinsPT, 0, nBinsPT );
   hM_s9   = new TH2F( "hMpT_s9",  "M_{#gamma#gamma} vs. P_{T} (s9);M_{#gamma#gamma} [GeV];P_{T} Bin Number]", 120, 0, 0.6, nBinsPT, 0, nBinsPT );
   hM_s10  = new TH2F( "hMpT_s10", "M_{#gamma#gamma} vs. P_{T} (s10);M_{#gamma#gamma} [GeV];P_{T} Bin Number]", 120, 0, 0.6, nBinsPT, 0, nBinsPT );
   hM_tot  = new TH2F( "hMpT_tot", "M_{#gamma#gamma} vs. P_{T};M_{#gamma#gamma} [GeV];P_{T} Bin Number]", 120, 0, 0.6, nBinsPT, 0, nBinsPT );
   hMpTA   = new TH2F( "hMpTA", "M_{#gamma#gamma} vs. P_{T};M_{#gamma#gamma} [GeV];P_{T} [GeV]", 120, 0, 0.6, 100, 0, 10 );
   hMpTB   = new TH2F( "hMpTB", "M_{#gamma#gamma} vs. P_{T};M_{#gamma#gamma} [GeV];P_{T} [GeV]", 120, 0, 0.6, 100, 10, 25 );

   fOutput->Add( hM_s5 );
   fOutput->Add( hM_s6 );
   fOutput->Add( hM_s9 );
   fOutput->Add( hM_s10 );
   fOutput->Add( hM_tot );
   fOutput->Add( hMpTA );
   fOutput->Add( hMpTB );

   std::stringstream ss;

   for( Int_t pTBin=1; pTBin<=nBinsPT; ++pTBin ){
      ss.str("");
      ss.clear();
      ss << pTBin;

      hMeta[pTBin-1] = new TH2F( (std::string("hMeta_pTBin") + ss.str()).data(),
                                 (std::string("M_{#gamma#gamma} vs. #eta (p_{T} bin ") + ss.str() + ");M_{#gamma#gamma} [GeV];#eta").data(),
                                 120, 0, 0.6, 200, 0.5, 2.5 );
      fOutput->Add( hMeta[pTBin-1] );
   };

   //cout << "-----> COMPLETED Pi0spinMpTSelector::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t Pi0spinMpTSelector::Process(Long64_t entry) {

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
      Int_t PTbin = pairIter->second;
      Double_t pT = recPair->PT;

      hM_tot->Fill( recPair->M, PTbin );
      hMpTA->Fill( recPair->M, pT );
      hMpTB->Fill( recPair->M, pT );
      hMeta[PTbin]->Fill( recPair->M, recPair->momentum.Eta() );

      if( mSpinInfo->getSpin4() == 5 )
         hM_s5->Fill( recPair->M, PTbin );
      else if( mSpinInfo->getSpin4() == 6 )
         hM_s6->Fill( recPair->M, PTbin );
      else if( mSpinInfo->getSpin4() == 9 )
         hM_s9->Fill( recPair->M, PTbin );
      else if( mSpinInfo->getSpin4() == 10 )
         hM_s10->Fill( recPair->M, PTbin );
   };

   // no errors
   return kTRUE;
};

void Pi0spinMpTSelector::Terminate(){
   // nothing to do here for now...
};

ClassImp(Pi0spinMpTSelector);

/*
 * $Id: Pi0spinMpTSelector.cxx,v 1.10 2012/11/26 20:21:36 sgliske Exp $
 * $Log: Pi0spinMpTSelector.cxx,v $
 * Revision 1.10  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.9  2012/10/17 18:45:02  sgliske
 * now using Pi0user class
 *
 * Revision 1.8  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.7  2012/10/09 03:52:52  sgliske
 * updates
 *
 * Revision 1.6  2012/09/21 22:32:14  sgliske
 * update
 *
 * Revision 1.5  2012/09/05 19:26:43  sgliske
 * added bXing cut for data and BBC time bin for MC
 *
 * Revision 1.4  2012/08/27 22:01:37  sgliske
 * updates
 *
 * Revision 1.3  2012/08/10 22:23:56  sgliske
 * updates
 *
 * Revision 1.2  2012/08/07 04:31:43  sgliske
 * update
 *
 * Revision 1.1  2012/08/06 18:14:25  sgliske
 * creation
 *
 * 
 */
