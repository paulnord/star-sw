/* 
 * \author S. Gliske, June 2012
 *
 * For description, see header.
 *
 */

//#define DEBUG

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"

#include <string>
#include <iostream>
using std::cout;
using std::endl;

#include <assert.h>
#include <algorithm>

#include "McHitTypeSelector.h"

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"

// Constructor: initialize all the pointers to zero.
McHitTypeSelector::McHitTypeSelector( TTree *) :
   McSmdClusTypeSelector(), mHitBranch(0), mHitArr(0), hHitType(0) { /* */ };

// initialize
void McHitTypeSelector::Init( TTree* tree1 ){
   if( !mInitialized ){
      McSmdClusTypeSelector::Init( tree1 );

      TTree* part2 = tree1->GetFriend("part2");
      assert(part2);

      // Set the branches and addresses
      part2->SetBranchAddress("eemcHitArr", &mHitArr, &mHitBranch );

      if( !mBegan )
         SlaveBegin(tree1);
   };
}

// slave begin
void McHitTypeSelector::SlaveBegin(TTree *tree1 ){
   if( !mBegan ){
      McSmdClusTypeSelector::SlaveBegin( tree1 );

      hHitType = new TH1F( "hHitType", ";;Counts per Type", NUM_HIT_TYPES, -0.5, NUM_HIT_TYPES-0.5 );
      fOutput->AddLast( hHitType );

      hHitType->GetXaxis()->SetBinLabel( 1+MISMATCHED_HIT,   "Mismatched" );
      hHitType->GetXaxis()->SetBinLabel( 1+ONE_TO_ONE_HIT,   "1-1" );
      hHitType->GetXaxis()->SetBinLabel( 1+SPLIT_HIT,        "Split" );
      hHitType->GetXaxis()->SetBinLabel( 1+DOUBLE_SPLIT_HIT, "Double Split" );
      hHitType->GetXaxis()->SetBinLabel( 1+MERGE_HIT,        "Merge" );
      hHitType->GetXaxis()->SetBinLabel( 1+OTHER_HIT,        "Other" );
      hHitType->GetXaxis()->SetBinLabel( 1+UNMATCHED_HIT,   "Unmatched" );

      hHitPID = new TH1F( "hHitPID", ";;Counts per PID", 5, 0.5, 5.5 );
      hHitPID->GetXaxis()->SetBinLabel( 1, "#gamma" );
      hHitPID->GetXaxis()->SetBinLabel( 2, "e^{+/-}" );
      hHitPID->GetXaxis()->SetBinLabel( 3, "other l^{+/-} or h^{+/-}" );
      hHitPID->GetXaxis()->SetBinLabel( 4, "mismatched" );
      hHitPID->GetXaxis()->SetBinLabel( 5, "unmatched" );
      fOutput->AddLast( hHitPID );

      if( !mInitialized )
         Init( tree1 );
   };
};

// process
Bool_t McHitTypeSelector::Process(Long64_t entry) {
   McSmdClusTypeSelector::Process( entry );

   // get the entry
   assert( mHitBranch );
   mHitBranch->GetEntry( entry );

   // number of hits
   Int_t numHits = mHitArr->GetEntriesFast();

#ifdef DEBUG2
   if( entry < 10 )
      cout << "Number of hits? " << numHits << endl;
#endif

   // clear containers -- default to OTHER_HIT and -1
   mHitType.assign( numHits, OTHER_HIT );
   mPID.assign( numHits, -1 );

   // loop over hits
   for( Int_t hitIdx = 0; hitIdx < numHits; ++hitIdx ){
      EEmcHit_t *hit = (EEmcHit_t*)(mHitArr->UncheckedAt(hitIdx));
      if( hit ){
         // check for common parent
         std::vector< Int_t >& mcForU = mGenPerRec[ hit->uClusIdx ];
         std::vector< Int_t >& mcForV = mGenPerRec[ hit->vClusIdx ];

         Int_t hitType = UNMATCHED_HIT;
         Int_t PID = -2;

         if( !mcForU.empty() && !mcForV.empty() ){
            hitType = MISMATCHED_HIT;
            PID = -1;

            // find "first" common track
            Int_t commonTrack = -1;
            for( UInt_t i=0; i<mcForU.size() && commonTrack<0; ++i )
               commonTrack = ( std::find( mcForV.begin(), mcForV.end(), mcForU[i] ) != mcForV.end() ? mcForU[i] : -1);

            Int_t clusTypeU = mClusType[ hit->uClusIdx ];
            Int_t clusTypeV = mClusType[ hit->vClusIdx ];

            if( commonTrack > -1 ){
               if( clusTypeU == ONE_TO_ONE && clusTypeV == ONE_TO_ONE ){
                  hitType = ONE_TO_ONE_HIT;

                  // only one mcTrack, lets get the geantId
                  McParticle_t* track = (McParticle_t*)mMcIArr->At( mcForU[0] );
                  PID = track->gId;

               } else if ( clusTypeU == ONE_TO_ONE || clusTypeV == ONE_TO_ONE ){
                  // one, but not both (since already checked) is one to one
                  // since have a common track, neither cluster is no match
                  if( clusTypeU == MERGE || clusTypeV == MERGE )
                     hitType = MERGE_HIT;
                  else
                     hitType = SPLIT_HIT;

                  // get the PID from which ever track was 1-1
                  McParticle_t* track = (McParticle_t*)mMcIArr->At( (clusTypeU == ONE_TO_ONE ? mcForU[0] : mcForV[0]) );
                  PID = track->gId;

               } else if ( clusTypeU == SPLIT && clusTypeV == SPLIT ){
                  hitType = DOUBLE_SPLIT_HIT;

                  McParticle_t* track = (McParticle_t*)mMcIArr->At( commonTrack );
                  PID = track->gId;

               } else {
                  hitType = OTHER_HIT;

                  McParticle_t* track = (McParticle_t*)mMcIArr->At( commonTrack );
                  PID = track->gId;
               };
            };
         };
         mHitType[ hitIdx ] = hitType;
         mPID[ hitIdx ] = PID;
      };
   };

   // Now have all the types and PIDs
   // Next lets fill some histograms

   for( Int_t i=0; i<numHits; ++i ){
      hHitType->Fill( mHitType[i] );

      Int_t PID = mPID[ i ];
      if( PID == -2 )
         hHitPID->Fill( 5 );
      else if( PID == -1 )
         hHitPID->Fill( 4 );
      else if( PID == 1 )
         hHitPID->Fill( 1 );
      else if( PID == 2 || PID == 3 )
         hHitPID->Fill( 2 );
      else
         hHitPID->Fill( 3 );
   };

#ifdef DEBUG
   if( entry < 20 ){
      cout << "Hit u/v idx, type and PID: " << endl;
      for( Int_t hitIdx=0; hitIdx<numHits; ++hitIdx ){
         EEmcHit_t *hit = (EEmcHit_t*)(mHitArr->UncheckedAt(hitIdx));
         Int_t uIdx = (hit ? hit->uClusIdx : -1 );
         Int_t vIdx = (hit ? hit->vClusIdx : -1 );

         cout << '\t' << hitIdx << ' ' << uIdx << ' ' << vIdx << " | "
              << hHitType->GetXaxis()->GetBinLabel(1+mHitType[hitIdx]) << ' '
              << mPID[hitIdx] << " | "
              << hClusType->GetXaxis()->GetBinLabel(1+mClusType[uIdx]) << ' '
              << hClusType->GetXaxis()->GetBinLabel(1+mClusType[vIdx]) << endl;
      };
   };
#endif

   return kTRUE;
};

ClassImp(McHitTypeSelector);

/*
 * $Id: McHitTypeSelector.cxx,v 1.3 2012/11/26 20:21:35 sgliske Exp $
 * $Log: McHitTypeSelector.cxx,v $
 * Revision 1.3  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.2  2012/06/29 17:57:06  sgliske
 * Updated and undoing changes for bug investigation
 *
 * Revision 1.1  2012/06/26 21:52:01  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.4  2012/06/26 21:42:52  sgliske
 * updated from ANL copy
 *
 * 
 */
