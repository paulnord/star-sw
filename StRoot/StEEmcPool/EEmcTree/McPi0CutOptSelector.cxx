/* 
 * \author S. Gliske, June 2012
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

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcParticleCandidate.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "Pi0TypeSolver.h"
#include "Pi0Merger.h"

#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "McPi0CutOptSelector.h"

// Constructor: initialize all the pointers to zero.
McPi0CutOptSelector::McPi0CutOptSelector( TTree *) :
   mMcPBranch(0), mMcIBranch(0), mClusBranch(0), mHitBranch(0), mPi0Branch(0), mPhotonBranch(0),
   mMcPArr(0), mMcIArr(0), mClusArr(0), mHitArr(0), mPi0Arr(0), mPhotonArr(0),
   mPTlow(4), mPThigh(25), mPTres(1), mRthresT(0.04), mRthresM(0.05), mNumCuts(0), mTypeSolver(0), mUseDaughterMap(0), mSkipMassCut(0) {

   // nothing else to do
};

McPi0CutOptSelector::~McPi0CutOptSelector(){
   if( mTypeSolver )
      delete mTypeSolver;
};

// Initialize
void McPi0CutOptSelector::Init( TTree* tree1 ){
   //cout << "McPi0CutOptSelector::Init( TTree* tree1 )" << endl;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   TTree* tree3 = tree1->GetFriend("part3");
   assert( tree3 );

   TTree* tree2 = tree1->GetFriend("part2");
   assert( tree2 );

   TTree* treeMC = tree1->GetFriend("McTree");
   assert( treeMC );

   // Set the branches and addresses
   if( mUseDaughterMap )
      treeMC->SetBranchAddress("incidentParticleArr", &mMcIArr,    &mMcIBranch );

   treeMC->SetBranchAddress("ancestorParticleArr", &mMcPArr,    &mMcPBranch );
   tree2->SetBranchAddress("eemcClusArr",          &mClusArr,   &mClusBranch );
   tree2->SetBranchAddress("eemcHitArr",           &mHitArr,    &mHitBranch );
   tree3->SetBranchAddress("pi0",                  &mPi0Arr,    &mPi0Branch );
   tree3->SetBranchAddress("photon",               &mPhotonArr, &mPhotonBranch );

   // clear the vectors
   mNumCuts = mCutVal.size();
   assert( mNumCuts ); // fix your code
   mNumGen.assign( mNumCuts, 0. );
   mNumRec.assign( mNumCuts, 0. );
   mNumRecSigA.assign( mNumCuts, 0. );
   mNumRecSigB.assign( mNumCuts, 0. );

   // construct type solver
   mTypeSolver = new Pi0TypeSolver( mRthresT, mPTres );

   assert( mMcPBranch );
   assert( mClusBranch );
   assert( mHitBranch );
   assert( mPi0Branch );
   assert( mPhotonBranch );

   if( mUseDaughterMap )
      assert( mMcIBranch );

   //cout << "-----> COMPLETED McPi0CutOptSelector::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t McPi0CutOptSelector::Process(Long64_t entry) {

   //cout << "mMcPBranch is at " << mMcPBranch << endl;

   //cout << "processing entry " << entry << endl;
   assert( mMcPBranch );
   assert( mClusBranch );
   assert( mHitBranch );
   assert( mPi0Branch );
   assert( mPhotonBranch );

   if( mUseDaughterMap )
      assert( mMcIBranch );

   // load entry from the branches
   mMcPBranch->GetEntry( entry );
   if( mUseDaughterMap )
      mMcIBranch->GetEntry( entry );

   mClusBranch->GetEntry( entry );
   mHitBranch->GetEntry( entry );
   mPi0Branch->GetEntry( entry );
   mPhotonBranch->GetEntry( entry );

   // clear
   mGenPi0s.clear();
   mRecPairs.clear();

   // merge pi0s that are too close
   Pi0Merger merger( mRthresM );
   merger( mPhotonArr, mPi0Arr, mRecPairs );

   // determine the types
   mTypeSolver->solve( mMcPArr, mRecPairs );

   // iterate over the parent McTracks and copy the pointers for those
   // that pass cuts.
   TIter mcIter( mMcPArr );
   McParticle_t* mcTrack = 0;
   while( ( mcTrack = (McParticle_t*)mcIter.Next() ) ){
      if( mcTrack->gId == 7 || mcTrack->pId == 111 ){
         // found a pi0
         Float_t genPT = mcTrack->momentum.Perp();
         if( genPT > mPTlow-mPTres && genPT < mPThigh+mPTres ){
            Float_t genEta = mcTrack->momentum.Eta();
            if( genEta > 1 && genEta < 2 )
               mGenPi0s.push_back( mcTrack );
         };
      };
   };

   // iterate over rec pairs, and remove those not passing cuts
   std::list< EEmc2ParticleCandidate_t >::iterator recPairIter, recPairIter2;
   for( recPairIter = mRecPairs.begin(); recPairIter != mRecPairs.end(); ++recPairIter )
      if( !( ( mSkipMassCut || (recPairIter->M > 0.1 && recPairIter->M < 0.2) ) && recPairIter->PT > mPTlow && recPairIter->PT < mPThigh ) )
         recPairIter = --(mRecPairs.erase( recPairIter ));


   // Note: do not need to check that the mRecPairs passed the PT
   // resolution cut, because the type already seperates "good" from
   // "bad" PT resolution.

   // pass control back to child class
   return kTRUE;
};

void McPi0CutOptSelector::Terminate(){
   if( GetAbort() != kAbortProcess ){
      std::string title = ";";
      title += mXtitle;
      title += ";";

      TGraph* hEffA = new TGraph( mNumCuts );
      hEffA->SetName( "hEffA" );
      hEffA->SetTitle( (title+"Efficiency").data() );
      hEffA->SetMarkerStyle(20);
      fOutput->Add( hEffA );

      TGraph* hEffB = new TGraph( mNumCuts );
      hEffB->SetName( "hEffB" );
      hEffB->SetTitle( (title+"Efficiency").data() );
      hEffB->SetMarkerStyle(20);
      fOutput->Add( hEffB );

      TGraph* hBkgFracA = new TGraph( mNumCuts );
      hBkgFracA->SetName( "hBkgFracA" );
      hBkgFracA->SetTitle( (title+"Bkg. Frac.").data() );
      hBkgFracA->SetMarkerStyle(21);
      fOutput->Add( hBkgFracA );

      TGraph* hBkgFracB = new TGraph( mNumCuts );
      hBkgFracB->SetName( "hBkgFracB" );
      hBkgFracB->SetTitle( (title+"Bkg. Frac.").data() );
      hBkgFracB->SetMarkerStyle(21);
      fOutput->Add( hBkgFracB );

      TGraph* hSigA = new TGraph( mNumCuts );
      hSigA->SetName( "hSigA" );
      hSigA->SetTitle( (title+"Signal Counts").data() );
      hSigA->SetMarkerStyle(24);
      fOutput->Add( hSigA );

      TGraph* hSigB = new TGraph( mNumCuts );
      hSigB->SetName( "hSigB" );
      hSigB->SetTitle( (title+"Signal Counts").data() );
      hSigB->SetMarkerStyle(24);
      fOutput->Add( hSigB );

      TGraph* hSigEffA = new TGraph( mNumCuts );
      hSigEffA->SetName( "hSigEffA" );
      hSigEffA->SetTitle( (title+"1/Eff. x 1/ #sqrt{Signal Counts}").data() );
      hSigEffA->SetMarkerStyle(25);
      fOutput->Add( hSigEffA );

      TGraph* hSigEffB = new TGraph( mNumCuts );
      hSigEffB->SetName( "hSigEffB" );
      hSigEffB->SetTitle( (title+"1/Eff. x 1/ #sqrt{Signal Counts}").data() );
      hSigEffB->SetMarkerStyle(25);
      fOutput->Add( hSigEffB );

      // compute eff. and bkg. frac.
      for( Int_t i = 0; i < mNumCuts; ++i ){
         if( mNumGen[i] ){
            hEffA->SetPoint( i, mCutVal[i], mNumRecSigA[i] / mNumGen[i] );
            hEffB->SetPoint( i, mCutVal[i], mNumRecSigB[i] / mNumGen[i] );
         };

         if( mNumRec[i] ){
            hBkgFracA->SetPoint( i, mCutVal[i], 1. - (mNumRecSigA[i] / mNumRec[i]) );
            hBkgFracB->SetPoint( i, mCutVal[i], 1. - (mNumRecSigB[i] / mNumRec[i]) );
         };

         hSigA->SetPoint( i, mCutVal[i], mNumRecSigA[i] );
         hSigB->SetPoint( i, mCutVal[i], mNumRecSigB[i] );

         if( mNumRecSigA[i] )
            hSigEffA->SetPoint( i, mCutVal[i], mNumGen[i] / mNumRecSigA[i] / sqrt(mNumRecSigA[i]) );
         if( mNumRecSigB[i] )
            hSigEffB->SetPoint( i, mCutVal[i], mNumGen[i] / mNumRecSigB[i] / sqrt(mNumRecSigB[i]) );


         cout << mCutVal[i] << " | " << mNumGen[i] << ' ' << mNumRec[i] << ' ' << mNumRecSigA[i] << ' ' << mNumRecSigB[i] << " | "
              << mNumRecSigA[i] / mNumGen[i] << ' ' 
              << mNumRecSigB[i] / mNumGen[i] << ' ' 
              << 1.-mNumRecSigA[i] / mNumRec[i] << ' ' 
              << 1.-mNumRecSigB[i] / mNumRec[i] << endl;
      };

      hEffA->SetMinimum(0);
      hEffB->SetMinimum(0);
      hBkgFracA->SetMinimum(0);
      hBkgFracB->SetMinimum(0);
      hSigA->SetMinimum(0);
      hSigB->SetMinimum(0);
      hSigEffA->SetMinimum(0);
      hSigEffB->SetMinimum(0);
   };
};

void McPi0CutOptSelector::updateDaughterMap(){
   if( mUseDaughterMap ){
      mPi0daughterMap.clear();
      std::map< McParticle_t*, std::pair< McParticle_t*, McParticle_t* > >::iterator pi0daughterIter;

      // loop over ancestor array 
      TIter pIter( mMcPArr );
      McParticle_t* child;
      while( ( child = (McParticle_t*)pIter.Next() ) ){
         if( child->parentIdx > -1 ){
            McParticle_t* parent = (McParticle_t*)mMcPArr->At( child->parentIdx );

            if( parent && ( parent->gId == 7 || parent->pId == 111 ) ){
               // it's a pi0
               pi0daughterIter = mPi0daughterMap.find( parent );

               if( pi0daughterIter == mPi0daughterMap.end() ){
                  // add new
                  mPi0daughterMap[ parent ] = std::make_pair( child, (McParticle_t*)0 );
               } else {
                  pi0daughterIter->second.second = child;
               };
            };
         };
      };

      // loop over incident particle array
      TIter iIter( mMcIArr );
      while( ( child = (McParticle_t*)iIter.Next() ) ){
         // make sure it is a photon
         if( child->gId == 1 || child->pId == 22 ){
            McParticle_t* parent = (McParticle_t*)mMcPArr->UncheckedAt( child->parentIdx );

            if( parent->gId == 7 || parent->pId == 111 ){
               // parent is a pi0
               pi0daughterIter = mPi0daughterMap.find( parent );

               if( pi0daughterIter == mPi0daughterMap.end() ){
                  // add new
                  mPi0daughterMap[ parent ] = std::make_pair( child, (McParticle_t*)0 );
               } else {
                  // due to bug ticked 2379, could have tracks in both the
                  // ancestor and incident particle arrays
                  if( !pi0daughterIter->second.second ){
                     pi0daughterIter->second.second = child;
                  } else {
                     // bug ticked 2379 rears its ugly head again, or
                     // else goofiness due to how splash back
                     // particles are handled.

                     Float_t E1 = pi0daughterIter->second.first->E;
                     Float_t E2 = pi0daughterIter->second.second->E;
                     Float_t E3 = child->E;


                     if( std::fabs( E1 - E2 ) < 1e-8 ){
                        // the two there are the same, so add this as the second
                        pi0daughterIter->second.second = child;

                     } else if ( std::fabs( E3 - E1 ) > 1e-8 && std::fabs( E3 - E2 ) > 1e-8 ){
                        // it seems we have three distinct photons coming from a pi0!!!

                        // for lack of something better, just keep the highest energy two
                        if( E3 > E1 ){
                           ( E1 > E2 ? pi0daughterIter->second.second : pi0daughterIter->second.first ) = child;
                        } else if ( E3 > E2 )
                           pi0daughterIter->second.second = child;

                        //                         cout << E1 - E2 << ' '
                        //                              << E3-E1 << ' ' 
                        //                              << E3-E2 << endl;
                        //                         assert( 0==1 ); // bug ticked 2379 rears its ugly head again...

                     };
                  };
               };
            };
         };
      };
   };
};

ClassImp(McPi0CutOptSelector);

/*
 * $Id: McPi0CutOptSelector.cxx,v 1.6 2012/11/26 20:21:35 sgliske Exp $
 * $Log: McPi0CutOptSelector.cxx,v $
 * Revision 1.6  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.5  2012/07/24 19:18:53  sgliske
 * update
 *
 * Revision 1.4  2012/07/21 05:11:19  sgliske
 * updates and bug fixes
 *
 * Revision 1.3  2012/07/20 20:30:04  sgliske
 * McParticle now keeps track of energy in tower layers
 * and other updates.
 *
 * Revision 1.2  2012/07/18 20:59:09  sgliske
 * updates
 *
 * Revision 1.1  2012/07/17 20:01:33  sgliske
 * updates
 *
 *
 * 
 */
