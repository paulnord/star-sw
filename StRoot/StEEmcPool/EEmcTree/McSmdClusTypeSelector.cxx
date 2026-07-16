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

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"

#include <assert.h>
#include <string>
#include <iostream>
using std::cout;
using std::endl;

#include "McSmdClusTypeSelector.h"

// Constructor: initialize all the pointers to zero.
McSmdClusTypeSelector::McSmdClusTypeSelector( TTree *) :
   mClusBranch(0), mMcIBranch(0), mMcPBranch(0),
   mClusArr(0), mMcIArr(0), mMcPArr(0), 
   hClusType(0), mDist(2), mInitialized(0), mBegan(0) { /* */ };


// initialize
void McSmdClusTypeSelector::Init( TTree* tree ){
   if( !mInitialized ){
      mInitialized = 1;

      TTree* part2 = tree->GetFriend("part2");
      TTree* mcTree = tree->GetFriend("McTree");

      assert(part2);
      assert(mcTree);

      // Set the branches and addresses
      part2->SetBranchAddress("eemcClusArr",         &mClusArr, &mClusBranch );
      mcTree->SetBranchAddress("incidentParticleArr", &mMcIArr,  &mMcIBranch );
      mcTree->SetBranchAddress("ancestorParticleArr", &mMcPArr,  &mMcPBranch );

      if( !mBegan )
         SlaveBegin(tree);
   };
}

// slave begin
void McSmdClusTypeSelector::SlaveBegin(TTree *tree){
   if( !mBegan ){
      mBegan = 1;

      hClusType = new TH1F( "hClusType", "Number of Each Type", NUM_CLUS_TYPES, -0.5, NUM_CLUS_TYPES-0.5 );
      fOutput->AddLast( hClusType );

      hClusType->GetXaxis()->SetBinLabel( 1+ONE_TO_ONE,   "1-1" );
      hClusType->GetXaxis()->SetBinLabel( 1+SPLIT,        "Split" );
      hClusType->GetXaxis()->SetBinLabel( 1+MERGE,        "Merge" );
      hClusType->GetXaxis()->SetBinLabel( 1+NO_MATCH,     "No match" );

      if( !mInitialized )
         Init(tree);
   };
};

// process
Bool_t McSmdClusTypeSelector::Process(Long64_t entry) {

   assert( mClusBranch );
   assert( mMcIBranch );
   assert( mMcPBranch );

   // get the entry
   mMcIBranch->GetEntry( entry );
   mMcPBranch->GetEntry( entry );
   mClusBranch->GetEntry( entry );

   // number of each type
   Int_t numClus = mClusArr->GetEntriesFast();
   Int_t numMcIPart = mMcIArr->GetEntriesFast();

#ifdef DEBUG
   if( entry < 20 ){
      cout << "Number of incident particles? " << numMcIPart << endl;
      cout << "Number of clusters? " << numClus << endl;
   };
#endif

   // clear containers -- default to no match
   mGenPerRec.assign( numClus, std::vector<Int_t>() );
   mRecUperGen.assign( numMcIPart, std::vector<Int_t>() );
   mRecVperGen.assign( numMcIPart, std::vector<Int_t>() );
   mClusType.assign( numClus, NO_MATCH );

   // Note: the following is not an processing-resource optimal coding
   // solution.  It works, but is slow.  It may be better to seperate
   // the mcParticles by sector and layer, and then sort by strip
   // position.

   // loop over clusters
   for( Int_t clusIdx=0; clusIdx<numClus; ++clusIdx ){
      EEmcSmdCluster_t *clus = (EEmcSmdCluster_t*)(mClusArr->UncheckedAt(clusIdx));
      if( clus ){

         // loop over all MC particles
         for( Int_t mcIdx=0; mcIdx<numMcIPart; ++mcIdx ){
            McParticle_t *mcPart = (McParticle_t*)(mMcIArr->UncheckedAt(mcIdx));

            if( mcPart && mcPart->sector == clus->sector ){
               // compute distance
               Float_t dist = (clus->inLayerV ? mcPart->vPos : mcPart->uPos ) - clus->meanPos;
               if( dist < 0 )
                  dist = -dist;

#ifdef DEBUG
               if( entry < 20 )
                  cout << " r" << clusIdx << " g" << mcIdx << " dist " << dist << ' ' << mDist << endl;
#endif

               if( dist < mDist ){
#ifdef DEBUG
                  if( entry < 20 )
                     cout << "\tpassed" << endl;
#endif

                  // associate the pair
                  mGenPerRec[clusIdx].push_back( mcIdx );
                  (clus->inLayerV ? mRecVperGen[ mcIdx ] : mRecUperGen[ mcIdx ] ).push_back( clusIdx );
               };
            };
         };
      };
   };

   // now we have some pairings between MC particles and clusters.

   // next, we'll assign a type to each cluster
   for( Int_t clusIdx=0; clusIdx<numClus; ++clusIdx ){
      EEmcSmdCluster_t *clus = (EEmcSmdCluster_t*)(mClusArr->UncheckedAt( clusIdx ));
      std::vector< std::vector< Int_t > >& recPerGen = (clus->inLayerV ? mRecVperGen : mRecUperGen ); 

      Int_t& clusType = mClusType[clusIdx];
      clusType = NO_MATCH;

      if( mGenPerRec[clusIdx].size() == 1 ){
         if( recPerGen[mGenPerRec[clusIdx][0]].size() == 1 )
            clusType = ONE_TO_ONE;
         else
            clusType = SPLIT;
      } else if ( mGenPerRec[clusIdx].size() > 1 ) {
         clusType = MERGE;
      };

      // fill histogram
      hClusType->Fill( clusType );
   };


#ifdef DEBUG
   if( entry < 20 ){

      cout << "Tracks for each cluster: " << endl;
      for( Int_t clusIdx=0; clusIdx<numClus; ++clusIdx ){
         EEmcSmdCluster_t *clus = (EEmcSmdCluster_t*)(mClusArr->UncheckedAt( clusIdx ));
         cout << "\tClus idx " << clusIdx << " at " << clus->sector << ( clus->inLayerV ? 'V' : 'U' ) << clus->meanPos << " | ";

         std::vector< Int_t >& vec = mGenPerRec[clusIdx];
         for( UInt_t i=0; i<vec.size(); ++i )
            cout << vec[i] << ' ';

         cout << " | type '" << hClusType->GetXaxis()->GetBinLabel( 1+mClusType[clusIdx] ) << "'" << endl;
      };

      cout << "U clusters for each track: " << endl;
      for( Int_t mcIdx=0; mcIdx<numMcIPart; ++mcIdx ){
         McParticle_t *mcPart = (McParticle_t*)(mMcIArr->UncheckedAt(mcIdx));
         cout << "\t track Idx " << mcIdx << " at " << mcPart->sector << ' ' << mcPart->uPos << ' ' << mcPart->vPos << ' ';

         std::vector< Int_t >& vec = mRecUperGen[mcIdx];
         for( UInt_t i=0; i<vec.size(); ++i )
            cout << vec[i] << ' ';
         cout << endl;
      };

      cout << "V clusters for each track: " << endl;
      for( Int_t mcIdx=0; mcIdx<numMcIPart; ++mcIdx ){
         McParticle_t *mcPart = (McParticle_t*)(mMcIArr->UncheckedAt(mcIdx));
         cout << "\t track Idx " << mcIdx << " at " << mcPart->sector << ' ' << mcPart->uPos << ' ' << mcPart->vPos << ' ';

         std::vector< Int_t >& vec = mRecVperGen[mcIdx];
         for( UInt_t i=0; i<vec.size(); ++i )
            cout << vec[i] << ' ';
         cout << endl;
      };
   };
#endif

   return kTRUE;
};

void McSmdClusTypeSelector::Terminate() {
   // nothing to do here.
};

ClassImp(McSmdClusTypeSelector);

/*
 * $Id: McSmdClusTypeSelector.cxx,v 1.3 2012/11/26 20:21:36 sgliske Exp $
 * $Log: McSmdClusTypeSelector.cxx,v $
 * Revision 1.3  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.2  2012/06/29 17:57:06  sgliske
 * Updated and undoing changes for bug investigation
 *
 * Revision 1.1  2012/06/26 21:52:01  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.6  2012/06/26 21:42:52  sgliske
 * updated from ANL copy
 *
 * 
 */
