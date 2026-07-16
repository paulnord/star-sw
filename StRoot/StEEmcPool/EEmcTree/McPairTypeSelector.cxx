/* 
 * \author S. Gliske, June 2012
 *
 * For description, see header.
 *
 */

#define DEBUG

#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TSelector.h>
#include <TH1.h>
#include <TH2.h>
#include <TClonesArray.h>
#include <TList.h>
#include <assert.h>

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "McPairTypeSelector.h"

// Constructor: initialize all the pointers to zero.
McPairTypeSelector::McPairTypeSelector( TTree *) :
   McHitTypeSelector(0), 
   mPairBranch(0), mPairArr(0),
   hPairTypeFewCuts(0), hPairTypeAllCuts(0),
   mPTlow(4), mPThigh(25), mElow(3) {

   // zero all pointers
   for( Int_t i=0; i<NUM_PAIR_TYPES; ++i ){
      hMass[i] = hZ[i] = 0;
      hMvsD[i] = 0;
   };
};

// Initialize
void McPairTypeSelector::Init( TTree* tree1 ){
   if( !mInitialized ){
      McHitTypeSelector::Init( tree1 );

      cout << "init" << endl;

      TTree* tree3 = tree1->GetFriend("part3");
      assert( tree3 );

      // Set the branches and addresses
      tree3->SetBranchAddress("pi0",        &mPairArr, &mPairBranch );

      // call slave begin, if not yet done
      if( !mBegan )
         SlaveBegin( tree1 );
   };
}

// Slave begin
void McPairTypeSelector::SlaveBegin(TTree *tree1 ){
   if( !mBegan ){
      McHitTypeSelector::SlaveBegin( tree1 );

      cout << "begin" << endl;

      std::stringstream ss;
      std::string name;
      std::string title;

      hPairTypeFewCuts = new TH1F( "hPairTypeFewCuts", "Number of Each Type", NUM_PAIR_TYPES, -0.5, NUM_PAIR_TYPES-0.5 );
      fOutput->AddLast( hPairTypeFewCuts );

      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_1TO1,         "#pi^{0} pure" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_1MISMATCHED,  "#pi^{0} 1 mismatched" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_1SPLIT,       "#pi^{0} 1 split" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_1MERGE,       "#pi^{0} 1 merge" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_1OTHER,       "#pi^{0} 1 other" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_1CONV,        "#pi^{0} 1 conv" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+PI0_MISMATCHED,   "#pi^{0} mismatched" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+PHOTON_CONV,      "#gamma#rightarrow e^{+}e^{-}" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+GAMMA_GAMMA_COMB, "#gamma#gamma combinatorial bkg" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+PURE_SPLIT,       "Pure Split" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+FAIL,             "#gamma and decay products" );
      hPairTypeFewCuts->GetXaxis()->SetBinLabel( 1+OTHER,            "all else" );

      hPairTypeAllCuts = (TH1F*)hPairTypeFewCuts->Clone( "hPairTypeAllCuts" );
      fOutput->AddLast( hPairTypeAllCuts );

      // create histograms for each type
      for( Int_t i=0; i<NUM_PAIR_TYPES; ++i ){
         ss.str(""); ss.clear();
         ss << "hMass_" << (Char_t)('a' + i);
         name = ss.str();

         ss.str(""); ss.clear();
         ss << hPairTypeFewCuts->GetXaxis()->GetBinLabel( 1+i ) << "; M_{#gamma#gamma} [GeV]; Counts per 6 MeV";
         title = ss.str();

         hMass[i] = new TH1F( name.data(), title.data(), 100, 0, 0.6 );
         fOutput->AddLast( hMass[i] );

         ss.str(""); ss.clear();
         ss << "hZ_" << (Char_t)('a' + i);
         name = ss.str();

         ss.str(""); ss.clear();
         ss << hPairTypeFewCuts->GetXaxis()->GetBinLabel( 1+i ) << "; Z_{#gamma#gamma}; Counts per 0.01";
         title = ss.str();

         hZ[i] = new TH1F( name.data(), title.data(), 100, 0, 1 );
         fOutput->AddLast( hZ[i] );

         ss.str(""); ss.clear();
         ss << "hMvsD_" << (Char_t)('a' + i);
         name = ss.str();

         ss.str(""); ss.clear();
         ss << hPairTypeFewCuts->GetXaxis()->GetBinLabel( 1+i ) << "; d_{#gamma#gamma}; M_{#gamma#gamma}";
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
Bool_t McPairTypeSelector::Process(Long64_t entry) {
#ifdef DEBUG
   if( entry > 95 && entry < 110  )
      cout << "------> STARTING " << entry << endl;
#endif

   Bool_t iok = McHitTypeSelector::Process( entry );

   if( !iok )
      return iok;

#ifdef DEBUG
   if( entry > 95 && entry < 110  ){
      cout << "entry " << entry << endl;
      cout << "Number of pairs? " << mPairArr->GetEntriesFast() << endl;
   };
#endif

   assert( mPairBranch );

   // get the entry
   mPairBranch->GetEntry( entry );
   mPairType.clear();
   mPairType.reserve( mPairArr->GetEntriesFast() );

   // iterate over the list of pairs
   TIter pairIter( mPairArr );
   EEmc2ParticleCandidate_t *pair = 0;
   Int_t pairIdx = -1;
   while( (pair = (EEmc2ParticleCandidate_t*)pairIter.Next() ) ){
      ++pairIdx;

      // sanity check
      assert( pair->hitIdx1 > -1 && pair->hitIdx2 > -1 );

#ifdef DEBUG
      if( entry > 95 && entry < 110  )
         cout << "On pair " << pairIdx << endl;
#endif

      // pid for the two particles
      Int_t PID1 = mPID[ pair->hitIdx1 ];
      Int_t PID2 = mPID[ pair->hitIdx2 ];

      Int_t hitType1 = mHitType[ pair->hitIdx1 ];
      Int_t hitType2 = mHitType[ pair->hitIdx2 ];

      EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( pair->hitIdx1 );
      EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( pair->hitIdx2 );

      // sanity check
      assert(hit1);
      assert(hit2);

      Int_t thisPairType = OTHER;

      std::vector< Int_t >& mcFor1u = mGenPerRec[ hit1->uClusIdx ];
      std::vector< Int_t >& mcFor1v = mGenPerRec[ hit1->vClusIdx ];
      std::vector< Int_t >& mcFor2u = mGenPerRec[ hit2->uClusIdx ];
      std::vector< Int_t >& mcFor2v = mGenPerRec[ hit2->vClusIdx ];

#ifdef DEBUG
      if( entry > 95 && entry < 110  )
         cout << "Deciding what to do with "
              << hHitType->GetXaxis()->GetBinLabel( 1+hitType1 ) << ", "
              << hHitType->GetXaxis()->GetBinLabel( 1+hitType2 ) << ", "
              << ' ' << PID1 << ' ' << PID2 << endl;
#endif

      if( PID1 > -1 && PID2 > -1 ){
         // Since valid PID, each hit has at least one 1-1 cluster, MC
         // particle matching.  Grab the mcIdx's
         Int_t mcIdx1 = ( mcFor1u.size() == 1 ? mcFor1u[0] : mcFor1v[0] );
         Int_t mcIdx2 = ( mcFor2u.size() == 1 ? mcFor2u[0] : mcFor2v[0] );

         thisPairType = PURE_SPLIT;
         if( mcIdx1 != mcIdx2 ){
            thisPairType = OTHER;

            // get the mcTrack
            McParticle_t *mcTrack1 = (McParticle_t*)mMcIArr->At( mcIdx1 );
            McParticle_t *mcTrack2 = (McParticle_t*)mMcIArr->At( mcIdx2 );
            McParticle_t *mcParent1 = ( mcTrack1->parentIdx > -1 ? (McParticle_t*)mMcPArr->At( mcTrack1->parentIdx ) : 0 );
            McParticle_t *mcParent2 = ( mcTrack2->parentIdx > -1 ? (McParticle_t*)mMcPArr->At( mcTrack2->parentIdx ) : 0 );

            if( PID1 == 1 && PID2 == 1 ){
               thisPairType = GAMMA_GAMMA_COMB;

               if( mcTrack1->parentIdx == mcTrack2->parentIdx && mcParent1 ){
                  if( mcParent1->gId == 7 || mcParent1->gId == 111 ){
                     // both photons are from the decay of a pi0

                     if( hitType1 == ONE_TO_ONE_HIT && hitType2 == ONE_TO_ONE_HIT ){
                        thisPairType = PI0_1TO1;
                     } else if ( hitType1 == MISMATCHED_HIT || hitType2 == MISMATCHED_HIT ){
                        thisPairType = PI0_1MISMATCHED;
                     } else if ( hitType1 == ONE_TO_ONE_HIT || hitType2 == ONE_TO_ONE_HIT ){
                        if( hitType1 == SPLIT_HIT || hitType2 == SPLIT_HIT ){
                           thisPairType = PI0_1SPLIT;
                        } else if( hitType1 == MERGE_HIT || hitType2 == MERGE_HIT ){
                           thisPairType = PI0_1MERGE;
                        } else {
                           thisPairType = PI0_1OTHER;
                        };
                     };
                  };
               };
            } else if ( PID1 == 1 && ( PID2 == 2 || PID2 == 3) && ( hitType1 == ONE_TO_ONE_HIT || hitType1 == MERGE_HIT )
                        && mcParent1 && ( mcParent1->gId == 7 || mcParent1->gId == 111 ) 
                        && mcParent2 && ( mcParent2->gId == 1 || mcParent2->gId == 22 ) ){

               // photon is from a pi0.  lepton is from a photon.  Check to see if the photons are the same or from the same parent
               if( mcTrack1->E == mcParent2->E ){
                  // energy should not be exactly the same, unless
                  // they are the same photon.  I.e., we found one of
                  // the "suspect" events related to bug ticket #2379.
                  thisPairType = FAIL;
               } else if ( mcTrack1->parentIdx == mcParent2->parentIdx ){
                  thisPairType = PI0_1CONV;
               };
            } else if ( PID2 == 1 && ( PID1 == 2 || PID1 == 3) && ( hitType2 == ONE_TO_ONE_HIT || hitType2 == MERGE_HIT )
                        && mcParent2 && ( mcParent2->gId == 7 || mcParent2->gId == 111 ) 
                        && mcParent1 && ( mcParent1->gId == 1 || mcParent1->gId == 22 ) ){

               // photon is from a pi0.  lepton is from a photon.  Check to see if the photons are the same or from the same parent
               if( mcTrack2->E == mcParent1->E ){
                  // energy should not be exactly the same, unless
                  // they are the same photon.  I.e., we found one of
                  // the "suspect" events related to bug ticket #2379.
                  thisPairType = FAIL;
               } else if ( mcTrack2->parentIdx == mcParent1->parentIdx ){
                  thisPairType = PI0_1CONV;
               };
            } else if( ((PID1 == 2 && PID2 == 3) || (PID1 == 3 && PID2 == 2)) && mcTrack1->parentIdx == mcTrack2->parentIdx && ( mcParent1->gId == 1 || mcParent1->gId == 22 ) ){
               // pure photon conversion
               thisPairType = PHOTON_CONV;
            };
         };
      } else if( hitType1 == MISMATCHED_HIT || hitType2 == MISMATCHED_HIT ){

#ifdef DEBUG
      if( entry > 95 && entry < 110  )
         cout << "\tA" << endl;
#endif

         // first make sure 1-1 for at least 3 of 4 clusters

         Int_t mcIdx1u = ( mcFor1u.size() == 1 ? mcFor1u[0] : -1 );
         Int_t mcIdx1v = ( mcFor1v.size() == 1 ? mcFor1v[0] : -1 );
         Int_t mcIdx2u = ( mcFor2u.size() == 1 ? mcFor2u[0] : -1 );
         Int_t mcIdx2v = ( mcFor2v.size() == 1 ? mcFor2v[0] : -1 );

         Int_t numValidIdx = ( mcIdx1u > -1 ) + ( mcIdx1v > -1 ) + ( mcIdx2u > -1 ) + ( mcIdx2v > -1 );
         if( numValidIdx >= 3 ){

#ifdef DEBUG
      if( entry > 95 && entry < 110  )
         cout << "\tB " << mcIdx1u << ' ' << mcIdx1v << ' ' << mcIdx2u << ' ' << mcIdx2v << ' '
              << ( mMcIArr ? mMcIArr->GetEntriesFast() : -1 ) << endl;
#endif

            McParticle_t *mcTrack1u = (mcIdx1u > -1 ? (McParticle_t*)mMcIArr->At( mcIdx1u ) : 0);
            McParticle_t *mcTrack1v = (mcIdx1v > -1 ? (McParticle_t*)mMcIArr->At( mcIdx1v ) : 0);
            McParticle_t *mcTrack2u = (mcIdx2u > -1 ? (McParticle_t*)mMcIArr->At( mcIdx2u ) : 0);
            McParticle_t *mcTrack2v = (mcIdx2v > -1 ? (McParticle_t*)mMcIArr->At( mcIdx2v ) : 0);

            McParticle_t *mcParent1u = ( mcTrack1u && mcTrack1u->parentIdx > -1 ? (McParticle_t*)mMcPArr->At( mcTrack1u->parentIdx ) : 0 );
            McParticle_t *mcParent1v = ( mcTrack1v && mcTrack1v->parentIdx > -1 ? (McParticle_t*)mMcPArr->At( mcTrack1v->parentIdx ) : 0 );
            McParticle_t *mcParent2u = ( mcTrack2u && mcTrack2u->parentIdx > -1 ? (McParticle_t*)mMcPArr->At( mcTrack2u->parentIdx ) : 0 );
            McParticle_t *mcParent2v = ( mcTrack2v && mcTrack2v->parentIdx > -1 ? (McParticle_t*)mMcPArr->At( mcTrack2v->parentIdx ) : 0 );

            if( mcParent1u && ( mcParent1u->gId == 7 || mcParent1u->pId == 111 ) ){

#ifdef DEBUG
      if( entry > 95 && entry < 110  )
         cout << "\tC" << endl;
#endif

               // it's a pi0
               if( (mcParent1u == mcParent1v) + (mcParent1u == mcParent2u) + (mcParent1u == mcParent2v) >= 2 ){

#ifdef DEBUG
      if( entry > 95 && entry < 110  )
         cout << "\tD" << endl;
#endif

                  // at least 3 clusters share this parent.  Make sure at least two of the photons are present
                  Bool_t foundAnother = 0;
                  if( mcTrack1v && mcTrack1v != mcTrack1u && mcParent1v == mcParent1u )
                     foundAnother = 1;
                  if( !foundAnother && mcTrack2u && mcTrack2u != mcTrack1u && mcParent2u == mcParent1u )
                     foundAnother = 1;
                  if( !foundAnother && mcTrack2v && mcTrack2v != mcTrack1u && mcParent2v == mcParent1u )
                     foundAnother = 1;

#ifdef DEBUG
      if( entry > 95 && entry < 110  )
         cout << "\tE" << endl;
#endif

                  if( foundAnother )
                     thisPairType = PI0_MISMATCHED;
               };
            };
         };
      };

      // thisPairType is now set correctly

#ifdef DEBUG
   if( entry > 95 && entry < 110  )
      cout << "-->\tHit type " << hitType1 << ' ' << hitType2 << " PID " << PID1 << ' ' << PID2 << " type " << thisPairType << endl;
#endif

      // most basic cuts
      if( hit1 && hit2 && hit1->eTow > mElow && hit2->eTow > mElow && pair->PT > mPTlow && pair->PT < mPThigh ){

         // fill histograms that do not compare across multiple pairs
         hPairTypeFewCuts->Fill( thisPairType );
 
         EEmcSmdCluster_t *clus1u = (EEmcSmdCluster_t*)mClusArr->At( hit1->uClusIdx );
         EEmcSmdCluster_t *clus1v = (EEmcSmdCluster_t*)mClusArr->At( hit1->vClusIdx );
         EEmcSmdCluster_t *clus2u = (EEmcSmdCluster_t*)mClusArr->At( hit2->uClusIdx );
         EEmcSmdCluster_t *clus2v = (EEmcSmdCluster_t*)mClusArr->At( hit2->vClusIdx );

         // apply cuts
         Bool_t passes = 1;

         // general energy/pT/range cuts
         if( passes )
	   //   passes = hit1->eTow > 3 && hit2->eTow > 3 && pair->PT > 4 && pair->M < 0.6;
	   passes = hit1->eTow > 3 && hit2->eTow > 3 && pair->PT > 4 && pair->M < 1.0;  //tdss

         // preshower cuts---wide to remove the messiest events
         if( passes )
            passes = hit1->ePre1 < 0.04 && hit2->ePre1 < 0.04;

         // SMD energy cuts--helps remove hadronic messs
         if( passes ){
            passes = (clus1u->energy + clus1v->energy)/hit1->eTow > 0.012;
            passes &= (clus2u->energy + clus2v->energy)/hit2->eTow > 0.012;
         };

         // histograms w/o distance cuts
         if( passes ){
            hMvsD[ thisPairType ]->Fill( pair->D, pair->M );
            hMvsD[ NUM_PAIR_TYPES ]->Fill( pair->D, pair->M );
         };

         // distance cuts
         if( passes )
            passes = ( pair->D > 4 && pair->D < 25 && pair->M > 0.005+0.007*pair->D );

         // final histograms
         if( passes ){
            hMass[ thisPairType   ]->Fill( pair->M );
            hMass[ NUM_PAIR_TYPES ]->Fill( pair->M );
            hZ[ thisPairType   ]->Fill( pair->Z );
            hZ[ NUM_PAIR_TYPES ]->Fill( pair->Z );

            hPairTypeAllCuts->Fill( thisPairType );
         };
      };
   };

   // could here fill some histograms regarding correlations between
   // types of different pairs.
#ifdef DEBUG
   if( entry > 95 && entry < 110  )
      cout << "------> DONE" << endl;
#endif

   // all done, no errors
   return kTRUE;
};

ClassImp(McPairTypeSelector);

/*
 * $Id: McPairTypeSelector.cxx,v 1.2 2012/11/26 20:21:35 sgliske Exp $
 * $Log: McPairTypeSelector.cxx,v $
 * Revision 1.2  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/06/26 21:52:01  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.5  2012/06/26 21:42:52  sgliske
 * updated from ANL copy
 *
 * 
 */
