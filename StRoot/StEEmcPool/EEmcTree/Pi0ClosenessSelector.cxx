/* 
 * \author S. Gliske, July 2012
 *
 * For description, see header.
 *
 */

//#define DEBUG

#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TSelector.h>
#include <TH1.h>
#include <TClonesArray.h>
#include <TList.h>

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include <assert.h>
#include <string>
#include <iostream>
using std::cout;
using std::endl;

#include "Pi0ClosenessSelector.h"

// Constructor: initialize all the pointers to zero.
Pi0ClosenessSelector::Pi0ClosenessSelector( TTree *) :
   mPi0Branch(0),  mPi0Arr(0), mInitialized(0), mBegan(0) { /* */ };


// initialize
void Pi0ClosenessSelector::Init( TTree* tree ){
   if( !mInitialized ){
      mInitialized = 1;

      assert(tree);

      // Set the branches and addresses
      tree->SetBranchAddress("pi0", &mPi0Arr,  &mPi0Branch );

      nPi0s = nPairsBelow = 0;

      if( !mBegan )
         SlaveBegin(tree);
   };
}

// slave begin
void Pi0ClosenessSelector::SlaveBegin(TTree *tree){
   if( !mBegan ){
      mBegan = 1;

      hDist = new TH1F( "hDist", "#Delta R between multiple #pi^{0}s in MC; #Delta R; Counts per 0.004", 100, 0, 0.4 );
      fOutput->AddLast( hDist );

      hDistZoom = new TH1F( "hDistZoom", "#Delta R between multiple #pi^{0}s in MC; #Delta R; Counts per 0.004", 25, 0, 0.1 );
      fOutput->AddLast( hDistZoom );

      if( !mInitialized )
         Init(tree);
   };
};

// process
Bool_t Pi0ClosenessSelector::Process(Long64_t entry) {

   assert( mPi0Branch );

   // get the entry
   mPi0Branch->GetEntry( entry );

   TIter iter1( mPi0Arr );
   EEmc2ParticleCandidate_t *pi0cand1 = 0;

   while( ( pi0cand1 = (EEmc2ParticleCandidate_t*)iter1.Next() ) ){
      ++nPi0s;

      TIter iter2( iter1 );
      EEmc2ParticleCandidate_t *pi0cand2 = 0;
      Float_t PT1 = pi0cand1->momentum.Perp();

      while( ( pi0cand2 = (EEmc2ParticleCandidate_t*)iter2.Next() ) ){
         Float_t PT2 = pi0cand2->momentum.Perp();

         if( PT1 > 4 && PT2 > 4 ){
            Float_t deltaR = pi0cand1->momentum.DeltaR( pi0cand2->momentum );
            hDist->Fill( deltaR );
            hDistZoom->Fill( deltaR );

            if( deltaR < 0.04 )
               ++nPairsBelow;
         };
      };
   };

   return kTRUE;
};

void Pi0ClosenessSelector::Terminate() {

   cout << endl << "Counted " << nPi0s << " pi0s and had " << nPairsBelow << " pi0 pairs within threshold" << endl << endl;

};

ClassImp(Pi0ClosenessSelector);

/*
 * $Id: Pi0ClosenessSelector.cxx,v 1.2 2012/11/26 20:21:36 sgliske Exp $
 * $Log: Pi0ClosenessSelector.cxx,v $
 * Revision 1.2  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/07/13 21:21:41  sgliske
 * many updates and new things
 *
 *
 * 
 */
