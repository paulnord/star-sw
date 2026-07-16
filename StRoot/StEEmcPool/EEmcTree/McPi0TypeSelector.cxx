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
#include <TH1.h>
#include <TH2.h>
#include <TClonesArray.h>
#include <TList.h>
#include <assert.h>
#include <list>
#include <set>

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcParticleCandidate.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "Pi0Merger.h"

#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "McPi0TypeSelector.h"

// Constructor: initialize all the pointers to zero.
McPi0TypeSelector::McPi0TypeSelector( TTree *) :
   mMcPBranch(0), mClusBranch(0), mHitBranch(0), mPi0Branch(0), mPhotonBranch(0),
   mMcPArr(0), mClusArr(0), mHitArr(0), mPi0Arr(0), mPhotonArr(0),
   hPi0TypeFewCuts(0), hPi0TypeAllCuts(0),
   mPTlow(4), mPThigh(25), mElow(1.5), mPTthres(4), mRthresM(0.05), mRthresT(0.04), mSkipSomeCuts(0),
   mInitialized(0), mBegan(0) {

   // zero all pointers
   for( Int_t i=0; i<NUM_PAIR_TYPES; ++i ){
      hMass[i] = hZ[i] = 0;
      hMvsD[i] = 0;
   };
};

// Initialize
void McPi0TypeSelector::Init( TTree* tree1 ){
   if( !mInitialized ){
      mInitialized = 1;

      cout << "init" << endl;

      TTree* tree3 = tree1->GetFriend("part3");
      assert( tree3 );

      TTree* tree2 = tree1->GetFriend("part2");
      assert( tree2 );

      TTree* treeMC = tree1->GetFriend("McTree");
      assert( treeMC );

      // Set the branches and addresses
      treeMC->SetBranchAddress("ancestorParticleArr", &mMcPArr,    &mMcPBranch );
      tree2->SetBranchAddress("eemcClusArr",          &mClusArr,   &mClusBranch );
      tree2->SetBranchAddress("eemcHitArr",           &mHitArr,    &mHitBranch );
      tree3->SetBranchAddress("pi0",                  &mPi0Arr,    &mPi0Branch );
      tree3->SetBranchAddress("photon",               &mPhotonArr, &mPhotonBranch );

      // call slave begin, if not yet done
      if( !mBegan )
         SlaveBegin( tree1 );
   };
}

// Slave begin
void McPi0TypeSelector::SlaveBegin(TTree *tree1 ){
   if( !mBegan ){
      mBegan = 1;

      cout << "begin" << endl;

      std::stringstream ss;
      std::string name;
      std::string title;

      hPi0TypeFewCuts = new TH1F( "hPi0TypeFewCuts", "Number of Each Type", NUM_PAIR_TYPES, 0, NUM_PAIR_TYPES );
      fOutput->AddLast( hPi0TypeFewCuts );

      hPi0TypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_GOOD_PT, "#pi^{0} 1-1, Good PT" );
      hPi0TypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_BAD_PT,  "#pi^{0} 1-1, Bad PT" );
      hPi0TypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_1_TO_M,  "#pi^{0} 1-Many" );
      hPi0TypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_M_TO_A,  "#pi^{0} Many-Any" );
      hPi0TypeFewCuts->GetXaxis()->SetBinLabel( 1+PHOTON_CONV, "#gamma #rightarrow e^{+}e^{-}" );
      hPi0TypeFewCuts->GetXaxis()->SetBinLabel( 1+OTHER_PAIR,  "all else" );

      hPi0TypeAllCuts = (TH1F*)hPi0TypeFewCuts->Clone( "hPi0TypeAllCuts" );
      fOutput->AddLast( hPi0TypeAllCuts );

      // create histograms for each type
      for( Int_t i=0; i<NUM_PAIR_TYPES; ++i ){
         ss.str(""); ss.clear();
         ss << "hMass_" << (Char_t)('a' + i);
         name = ss.str();

         ss.str(""); ss.clear();
         ss << hPi0TypeFewCuts->GetXaxis()->GetBinLabel( 1+i ) << "; M_{#gamma#gamma} [GeV]; Counts per 6 MeV";
         title = ss.str();

         hMass[i] = new TH1F( name.data(), title.data(), 100, 0, 0.6 );
         fOutput->AddLast( hMass[i] );

         ss.str(""); ss.clear();
         ss << "hZ_" << (Char_t)('a' + i);
         name = ss.str();

         ss.str(""); ss.clear();
         ss << hPi0TypeFewCuts->GetXaxis()->GetBinLabel( 1+i ) << "; Z_{#gamma#gamma}; Counts per 0.01";
         title = ss.str();

         hZ[i] = new TH1F( name.data(), title.data(), 100, 0, 1 );
         fOutput->AddLast( hZ[i] );

         ss.str(""); ss.clear();
         ss << "hEsmdRatio1_" << (Char_t)('a' + i);
         name = ss.str();

         ss.str(""); ss.clear();
         ss << hPi0TypeFewCuts->GetXaxis()->GetBinLabel( 1+i ) << "; E_{SMD}/E_{TOW}; Counts per 3e-4";
         title = ss.str();

         hEsmdRatio1[i] = new TH1F( name.data(), title.data(), 100, 0, 0.03 );
         fOutput->AddLast( hEsmdRatio1[i] );

         ss.str(""); ss.clear();
         ss << "hEsmdRatio2_" << (Char_t)('a' + i);
         name = ss.str();

         ss.str(""); ss.clear();
         ss << hPi0TypeFewCuts->GetXaxis()->GetBinLabel( 1+i ) << "; E_{SMD}/E_{TOW}; Counts per 3e-4";
         title = ss.str();

         hEsmdRatio2[i] = new TH1F( name.data(), title.data(), 100, 0, 0.03 );
         fOutput->AddLast( hEsmdRatio2[i] );

         ss.str(""); ss.clear();
         ss << "hMvsD_" << (Char_t)('a' + i);
         name = ss.str();

         ss.str(""); ss.clear();
         ss << hPi0TypeFewCuts->GetXaxis()->GetBinLabel( 1+i ) << "; d_{#gamma#gamma}; M_{#gamma#gamma}";
         title = ss.str();

         hMvsD[i] = new TH2F( name.data(), title.data(), 30, 0, 30, 42, 0, 0.504 ); // Still 6 MeV bins in Mass
         fOutput->AddLast( hMvsD[i] );
      };

      // the "overall" histograms
      ss.str(""); ss.clear();
      ss << "hMass_" << (Char_t)((Int_t)'a' + (Int_t)NUM_PAIR_TYPES);
      name = ss.str();

      hMass[NUM_PAIR_TYPES] = new TH1F( name.data(), "All Types; M_{#gamma#gamma} [GeV]; Counts per 6 MeV", 100, 0, 0.6 );
      fOutput->AddLast( hMass[NUM_PAIR_TYPES] );

      ss.str(""); ss.clear();
      ss << "hZ_" << (Char_t)((Int_t)'a' + (Int_t)NUM_PAIR_TYPES);
      name = ss.str();

      hZ[NUM_PAIR_TYPES] = new TH1F( name.data(), "All Types; Z_{#gamma#gamma}; Counts per 0.01", 100, 0, 1 );
      fOutput->AddLast( hZ[NUM_PAIR_TYPES] );

      ss.str(""); ss.clear();
      ss << "hMvsD_" << (Char_t)((Int_t)'a' + (Int_t)NUM_PAIR_TYPES);
      name = ss.str();

      hMvsD[NUM_PAIR_TYPES] = new TH2F( name.data(), "All Types; d_{#gamma#gamma}; M_{#gamma#gamma}", 30, 0, 30, 42, 0, 0.504 ); // Still 6 MeV bins in Mass
      fOutput->AddLast( hMvsD[NUM_PAIR_TYPES] );

      // Initialize if not yet done
      if( !mInitialized )
         Init( tree1 );
   };
};

// process each entry
Bool_t McPi0TypeSelector::Process(Long64_t entry) {

   //cout << "processing entry " << entry << endl;

   assert( mMcPBranch );
   assert( mClusBranch );
   assert( mHitBranch );
   assert( mPi0Branch );
   assert( mPhotonBranch );

   mMcPBranch->GetEntry( entry );
   mClusBranch->GetEntry( entry );
   mHitBranch->GetEntry( entry );
   mPi0Branch->GetEntry( entry );
   mPhotonBranch->GetEntry( entry );

   std::list< EEmc2ParticleCandidate_t > mergedPairs;
   std::list< EEmc2ParticleCandidate_t >::iterator mergedPairIter;

   // merge pi0s that are too close
   Pi0Merger merger( mRthresM );
   merger( mPhotonArr, mPi0Arr, mergedPairs );

   // determine the types
   Pi0TypeSolver typeSolver( mRthresT, mPTthres );
   typeSolver.solve( mMcPArr, mergedPairs );

   // iterate over the list of pairs
   EEmc2ParticleCandidate_t *pair = 0;

   Int_t pairIdx = 0;
   for( mergedPairIter = mergedPairs.begin(); mergedPairIter != mergedPairs.end(); ++mergedPairIter, ++pairIdx ){
      pair = &(*mergedPairIter);

      // sanity check
      assert( pair->hitIdx1 > -1 && pair->hitIdx2 > -1 );

      EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( pair->hitIdx1 );
      EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( pair->hitIdx2 );

      // sanity check
      assert(hit1);
      assert(hit2);

      Int_t thisPi0Type = typeSolver.getType( pair );

      // most basic cuts
      if( hit1 && hit2 && hit1->eTow > mElow && hit2->eTow > mElow && pair->PT > mPTlow && pair->PT < mPThigh && pair->M < 0.6 ){

         hPi0TypeFewCuts->Fill( thisPi0Type );
 
         EEmcSmdCluster_t *clus1u = (EEmcSmdCluster_t*)mClusArr->At( hit1->uClusIdx );
         EEmcSmdCluster_t *clus1v = (EEmcSmdCluster_t*)mClusArr->At( hit1->vClusIdx );
         EEmcSmdCluster_t *clus2u = (EEmcSmdCluster_t*)mClusArr->At( hit2->uClusIdx );
         EEmcSmdCluster_t *clus2v = (EEmcSmdCluster_t*)mClusArr->At( hit2->vClusIdx );

         // apply cuts
         Bool_t passes = 1;

         // preshower cuts---wide to remove the messiest events
         if( passes )
            passes = hit1->ePre1 < 0.04 && hit2->ePre1 < 0.04;

         if( passes ){
            hEsmdRatio1[ thisPi0Type ]->Fill( (clus1u->energy + clus1v->energy)/hit1->eTow );
            hEsmdRatio1[ thisPi0Type ]->Fill( (clus2u->energy + clus2v->energy)/hit2->eTow );

            if( pair->M > 0.1 && pair->M < 0.2 ){
               hEsmdRatio2[ thisPi0Type ]->Fill( (clus1u->energy + clus1v->energy)/hit1->eTow );
               hEsmdRatio2[ thisPi0Type ]->Fill( (clus2u->energy + clus2v->energy)/hit2->eTow );
            };
         };

         // SMD energy cuts--helps remove some hadronic messs (gentle cut)
         if( passes && !mSkipSomeCuts ){
            passes = (clus1u->energy + clus1v->energy)/hit1->eTow > 0.005;
            passes &= (clus2u->energy + clus2v->energy)/hit2->eTow > 0.005;
         };

         if( passes ){
            hMvsD[ thisPi0Type ]->Fill( pair->D, pair->M );
            hMvsD[ NUM_PAIR_TYPES ]->Fill( pair->D, pair->M );
            hMass[ thisPi0Type   ]->Fill( pair->M );
            hMass[ NUM_PAIR_TYPES ]->Fill( pair->M );
            hZ[ thisPi0Type   ]->Fill( pair->Z );
            hZ[ NUM_PAIR_TYPES ]->Fill( pair->Z );

            if( pair->M > 0.1 && pair->M < 0.2 )
               hPi0TypeAllCuts->Fill( thisPi0Type );
         };
      };
   };

   // all done, no errors
   return kTRUE;
};

ClassImp(McPi0TypeSelector);

/*
 * $Id: McPi0TypeSelector.cxx,v 1.7 2012/11/26 20:21:36 sgliske Exp $
 * $Log: McPi0TypeSelector.cxx,v $
 * Revision 1.7  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.6  2012/07/17 20:01:34  sgliske
 * updates
 *
 * Revision 1.4  2012/07/13 21:56:11  sgliske
 * cleaned up so all compiles nice
 *
 * Revision 1.3  2012/07/13 21:21:41  sgliske
 * many updates and new things
 *
 * Revision 1.2  2012/06/29 17:57:06  sgliske
 * Updated and undoing changes for bug investigation
 *
 * Revision 1.1  2012/06/26 21:52:01  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.1  2012/06/26 21:42:52  sgliske
 * updated from ANL copy
 *
 * 
 */
