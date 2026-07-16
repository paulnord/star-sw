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

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include <assert.h>
#include <string>
#include <iostream>
#include <set>
using std::cout;
using std::endl;

#include "McPi0ClosenessSelector.h"

// Constructor: initialize all the pointers to zero.
McPi0ClosenessSelector::McPi0ClosenessSelector( TTree *) :
   mMcPBranch(0), mPi0Branch(0), mMcPArr(0), mPi0Arr(0), mInitialized(0), mBegan(0) { /* */ };

void McPi0ClosenessSelector::Init( TTree* part1 ){
   if( !mInitialized ){
      mInitialized = 1;

      assert( part1 );

      TTree* part3  = part1->GetFriend("part3");
      TTree* mcTree = part1->GetFriend("McTree");
      assert( mcTree );
      assert( part3 );

      // Set the branches and addresses
      part3->SetBranchAddress("pi0", &mPi0Arr,  &mPi0Branch );
      mcTree->SetBranchAddress("ancestorParticleArr", &mMcPArr,  &mMcPBranch );

      nPi0s = nPairsBelow = 0;

      if( !mBegan )
         SlaveBegin( part3 );
   };
}

// slave begin
void McPi0ClosenessSelector::SlaveBegin(TTree *tree){
   if( !mBegan ){
      mBegan = 1;

      hDist = new TH1F( "hDist", "#Delta R between multiple #pi^{0}s in MC; #Delta R; Counts per 0.004", 100, 0, 0.4 );
      fOutput->AddLast( hDist );

      hDistZoom = new TH1F( "hDistZoom", "#Delta R between multiple #pi^{0}s in MC; #Delta R; Counts per 0.004", 25, 0, 0.1 );
      fOutput->AddLast( hDistZoom );

      hGenClose = new TH1F( "hGenClose", "Number of pi0 candidates nearby [Gen]", 6, -0.5, 5.5 );
      fOutput->AddLast( hGenClose );

      hRecClose = new TH1F( "hRecClose", "Number of pi0 candidates nearby [Rec]", 6, -0.5, 5.5 );
      fOutput->AddLast( hRecClose );

      if( !mInitialized )
         Init(tree);
   };
};

// process
Bool_t McPi0ClosenessSelector::Process(Long64_t entry) {

   assert( mMcPBranch );
   assert( mPi0Branch );

   // get the entry
   mMcPBranch->GetEntry( entry );
   mPi0Branch->GetEntry( entry );

   TIter iter1( mMcPArr );
   McParticle_t *mcTrack1 = 0;

   std::vector< McParticle_t* > genPi0s;
   std::vector< McParticle_t* >::iterator genPi0Iter1, genPi0Iter2;

   while( ( mcTrack1 = (McParticle_t*)iter1.Next() ) ){
      if( mcTrack1->gId == 7 || mcTrack1->pId == 111 ){
         // found a pi0
         ++nPi0s;


         TIter iter2( iter1 );
         McParticle_t *mcTrack2 = 0;
         Float_t PT1 = mcTrack1->momentum.Perp();

         if( PT1 > 4 )
            genPi0s.push_back( mcTrack1 );

         while( ( mcTrack2 = (McParticle_t*)iter2.Next() ) )
            if( mcTrack2->gId == 7 || mcTrack2->pId == 111 ){
               Float_t PT2 = mcTrack2->momentum.Perp();

               if( PT1 > 4 && PT2 > 4 ){
                  Float_t deltaR = mcTrack1->momentum.DeltaR( mcTrack2->momentum );
                  hDist->Fill( deltaR );
                  hDistZoom->Fill( deltaR );

                  if( deltaR < 0.04 )
                     ++nPairsBelow;
               };
            };
      };
   };


   // for each close mcTrack, count how many pi0s are close (gen and rec)
   for( genPi0Iter1 = genPi0s.begin(); genPi0Iter1 != genPi0s.end(); ++genPi0Iter1 ){
      Int_t nGenClose = 0;
      Int_t nRecClose = 0;

      // loop over gen
      for( genPi0Iter2 = genPi0s.begin(); genPi0Iter2 != genPi0Iter1; ++genPi0Iter2 )
         if( (*genPi0Iter1)->momentum.DeltaR( (*genPi0Iter2)->momentum ) < 0.04 )
            ++nGenClose;

      hGenClose->Fill( nGenClose );


      if( nGenClose ){
         // loop over rec
         TIter iter( mPi0Arr );
         EEmc2ParticleCandidate_t *pi0cand = 0;

         while( ( pi0cand = (EEmc2ParticleCandidate_t*)iter.Next() ) )
            if( (*genPi0Iter1)->momentum.DeltaR( pi0cand->momentum ) < 0.04 && pi0cand->PT > 4 )
               ++nRecClose;

         hRecClose->Fill( nRecClose );
      };
   };


   return kTRUE;
};

void McPi0ClosenessSelector::Terminate() {

   cout << endl << "Counted " << nPi0s << " pi0s and had " << nPairsBelow << " pi0 pairs within threshold" << endl << endl;

};

ClassImp(McPi0ClosenessSelector);

/*
 * $Id: McPi0ClosenessSelector.cxx,v 1.2 2012/11/26 20:21:35 sgliske Exp $
 * $Log: McPi0ClosenessSelector.cxx,v $
 * Revision 1.2  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/07/13 21:21:41  sgliske
 * many updates and new things
 *
 *
 * 
 */
