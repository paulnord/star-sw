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
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcEnergy.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcParticleCandidate.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "Pi0TypeSolver.h"
#include "Pi0Merger.h"

#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "McPi0CutOptSelectorPreE.h"

// 30 degrees
#ifndef TWO_PI_OVER_SIXTY
#define TWO_PI_OVER_SIXTY 0.1047197551196597705
#endif

// Constructor: initialize all the pointers to zero.
McPi0CutOptSelectorPreE::McPi0CutOptSelectorPreE( cutType_t cutType ) : McPi0CutOptSelector(), mCutType(cutType), mEthres(0), mEpre1max(0),
                                                                        mMcEEmcEnergyBranch(0), mMcEEmcEnergyArr(0) { /* */ };

McPi0CutOptSelectorPreE::~McPi0CutOptSelectorPreE(){ /* */ };

// Initialize
void McPi0CutOptSelectorPreE::Init( TTree* tree1 ){
   mUseDaughterMap = 1;

   TTree* treeMC = tree1->GetFriend("McTree");
   assert( treeMC );

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   switch( mCutType ){
   case PRE1_MAX:
      for( Float_t e = 0; e <= 0.050; e += 0.002 )
         mCutVal.push_back( e );
      mCutFunc = &McPi0CutOptSelectorPreE::cutFuncPre1max;
      mXtitle = "Max. Preshower 1 Energy [GeV]";
      break;
   case PRE2_MAX:
      for( Float_t e = 0; e <= 0.050; e += 0.002 )
         mCutVal.push_back( e );
      mCutFunc = &McPi0CutOptSelectorPreE::cutFuncPre2max;
      mXtitle = "Max. Preshower 2 Energy [GeV]";
      break;
   case POST_MAX:
      for( Float_t e = 0; e <= 0.030; e += 0.001 )
         mCutVal.push_back( e );
      mCutFunc = &McPi0CutOptSelectorPreE::cutFuncPostMax;
      mXtitle = "Max. Postshower Energy [GeV]";
      break;
   case PRE1_RATIO:
      for( Float_t e = 0; e <= 0.005; e += 0.0002 )
         mCutVal.push_back( e );
      mCutFunc = &McPi0CutOptSelectorPreE::cutFuncPre1ratio;
      mXtitle = "Max. Pre1 / Tow Energy Ratio";
      break;
   case PRE2_RATIO:
      for( Float_t e = 0; e <= 0.015; e += 0.001 )
         mCutVal.push_back( e );
      mCutFunc = &McPi0CutOptSelectorPreE::cutFuncPre2ratio;
      mXtitle = "Max. Pre2 / Tow Energy Ratio";
      break;
   case POST_RATIO:
      for( Float_t e = 0; e <= 0.015; e += 0.001 )
         mCutVal.push_back( e );
      mCutFunc = &McPi0CutOptSelectorPreE::cutFuncPostRatio;
      mXtitle = "Max. Post / Tow Energy Ratio";
      break;
   case SMD_RATIO:
      for( Float_t e = 0; e <= 0.02; e += 0.001 )
         mCutVal.push_back( e );
      mCutFunc = &McPi0CutOptSelectorPreE::cutFuncSmdRatio;
      mXtitle = "Min. E_{SMD} / E_{TOW}";

#ifdef ANOTHER_WAY
      // Set the branches and addresses
      treeMC->SetBranchAddress("eemcEnergyArr", &mMcEEmcEnergyArr, &mMcEEmcEnergyBranch );
      assert( mMcEEmcEnergyBranch );
#endif

      break;
   };

   mEthres = 1.5;
   if( fOption == "IU" ){
      mEthres = 2.0;
      mEpre1max = 0.04;
   }  else if( fOption == "TSIU" ) {
      mEthres = 2;
      mEpre1max = 0.04;
   }  else if( fOption == "TSP" ) {
      mEthres = 2.5;
      mEpre1max = 0.04;
   } else {
      Abort("invalid algorithm specification");
   };

   // initilize parent
   McPi0CutOptSelector::Init( tree1 );

};

// process each entry
Bool_t McPi0CutOptSelectorPreE::Process(Long64_t entry) {

   // clear the map
   mSmdEmap.clear();

   // process the parent
   Bool_t allOK = McPi0CutOptSelector::Process( entry );
   if( !allOK )
      return allOK;

#ifdef ANOTHER_WAY
   if( mCutType == SMD_RATIO ){
      assert( mMcEEmcEnergyBranch );
      mMcEEmcEnergyBranch->GetEntry( entry );
   };
#endif

   std::list< McParticle_t* >::iterator genPi0Iter;
   std::list< EEmc2ParticleCandidate_t >::iterator recPairIter;

   // set map associating gen pi0s with daughter photons
   updateDaughterMap();

   std::map< McParticle_t*, std::pair< McParticle_t*, McParticle_t* > >::iterator pi0daughterIter;

   // make a map of positions in the TClonesArrays
   std::map< McParticle_t*, Int_t > incidentParticleIdxMap;
   std::map< McParticle_t*, Int_t >::iterator incidentParticleIdxMapIter;

   TIter incPartIter( mMcIArr );
   McParticle_t* incParticle = 0;
   Int_t idx = -1;
   while( ( incParticle = (McParticle_t*)incPartIter.Next() ) )
      incidentParticleIdxMap[ incParticle ] = ++idx;

   // now count how many gen above cuts
   for( genPi0Iter = mGenPi0s.begin(); genPi0Iter != mGenPi0s.end(); ++genPi0Iter ){
      pi0daughterIter = mPi0daughterMap.find( *genPi0Iter );
      if( pi0daughterIter != mPi0daughterMap.end() ){

         McParticle_t* photon1 = pi0daughterIter->second.first;
         McParticle_t* photon2 = pi0daughterIter->second.second;

         // look for the indices
         Int_t idx1 = -1, idx2 = -1;

         incidentParticleIdxMapIter = incidentParticleIdxMap.find( photon1 );
         if( incidentParticleIdxMapIter != incidentParticleIdxMap.end() )
            idx1 = incidentParticleIdxMapIter->second;

         incidentParticleIdxMapIter = incidentParticleIdxMap.find( photon2 );
         if( incidentParticleIdxMapIter != incidentParticleIdxMap.end() )
            idx2 = incidentParticleIdxMapIter->second;

         if( photon1 && photon2 && photon1->E > mEthres && photon2->E > mEthres ){

            // loop over cut values
            for( Int_t i=0; i<mNumCuts; ++i ){
               Bool_t passes = 1;
               if( idx1 > -1 )
                  passes = checkMcPhoton( idx1, i );
               if( idx2 > -1 )
                  passes = checkMcPhoton( idx2, i );

               if( passes )
                  ++mNumGen[i];
            };
         };
      };
   };

   // now count how many rec above cuts
   for( recPairIter = mRecPairs.begin(); recPairIter != mRecPairs.end(); ++recPairIter ){
      EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx1 );
      EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx2 );

      //cout << hit1->eTow << ' ' << mEthres << endl;
      if( hit1 && hit2 && recPairIter->M > 0.1 && recPairIter->M < 0.2 && hit1->eTow > mEthres && hit2->eTow > mEthres ){
         Int_t thisPairType = mTypeSolver->getType( &(*recPairIter) );

         // call inner function
         (this->*mCutFunc)( thisPairType, hit1, hit1 );

      };
   };

   // pass control back to child class
   return kTRUE;
};

void McPi0CutOptSelectorPreE::cutFuncPre1max( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 ) {
   for( Int_t i=mNumCuts-1; i>=0 && hit1->ePre1 <= mCutVal[i] && hit2->ePre1 <= mCutVal[i]; --i ){
      ++mNumRec[i];

      if( thisPairType == PI0_GOOD_PT )
         ++mNumRecSigA[i];
      if( thisPairType != PHOTON_CONV && thisPairType != OTHER_PAIR )
         ++mNumRecSigB[i];
   };
};

void McPi0CutOptSelectorPreE::cutFuncPre2max( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 ) {
   if( hit1->ePre1 <= mEpre1max && hit2->ePre1 <= mEpre1max && hit1->ePre2 >= hit1->ePre1 && hit2->ePre2 >= hit1->ePre1 ){

      for( Int_t i=mNumCuts-1; i>=0 && hit1->ePre2 <= mCutVal[i] && hit2->ePre2 <= mCutVal[i]; --i ){
         ++mNumRec[i];

         if( thisPairType == PI0_GOOD_PT )
            ++mNumRecSigA[i];
         if( thisPairType != PHOTON_CONV && thisPairType != OTHER_PAIR )
            ++mNumRecSigB[i];
      };
   };
};

void McPi0CutOptSelectorPreE::cutFuncPostMax( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 ) {
   if( hit1->ePre1 <= mEpre1max && hit2->ePre1 <= mEpre1max
//        &&
//        hit1->ePre2 <= mPre2max && hit2->ePre2 <= mPre2max
       ){

      for( Int_t i=mNumCuts-1; i>=0 && hit1->ePost <= mCutVal[i] && hit2->ePost <= mCutVal[i]; --i ){
         ++mNumRec[i];

         if( thisPairType == PI0_GOOD_PT )
            ++mNumRecSigA[i];
         if( thisPairType != PHOTON_CONV && thisPairType != OTHER_PAIR )
            ++mNumRecSigB[i];
      };
   };
};

void McPi0CutOptSelectorPreE::cutFuncPre1ratio( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 ) {
   for( Int_t i=mNumCuts-1; i>=0 && hit1->ePre1/hit1->eTow <= mCutVal[i] && hit2->ePre1/hit2->eTow <= mCutVal[i]; --i ){
      ++mNumRec[i];

      if( thisPairType == PI0_GOOD_PT )
         ++mNumRecSigA[i];
      if( thisPairType != PHOTON_CONV && thisPairType != OTHER_PAIR )
         ++mNumRecSigB[i];
   };
};

void McPi0CutOptSelectorPreE::cutFuncPre2ratio( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 ) {
   if( hit1->ePre1 <= mEpre1max && hit2->ePre1 <= mEpre1max ){

      for( Int_t i=mNumCuts-1; i>=0 && hit1->ePre2/hit1->eTow <= mCutVal[i] && hit2->ePre2/hit2->eTow <= mCutVal[i]; --i ){
         ++mNumRec[i];

         if( thisPairType == PI0_GOOD_PT )
            ++mNumRecSigA[i];
         if( thisPairType != PHOTON_CONV && thisPairType != OTHER_PAIR )
            ++mNumRecSigB[i];
      };
   };
};

void McPi0CutOptSelectorPreE::cutFuncPostRatio( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 ) {
   if( hit1->ePre1 <= mEpre1max && hit2->ePre1 <= mEpre1max
       // &&
       //hit1->ePre2 <= mPre2max && hit2->ePre2 <= mPre2max
       ){

      for( Int_t i=mNumCuts-1; i>=0 && hit1->ePost/hit1->eTow <= mCutVal[i] && hit2->ePost/hit2->eTow <= mCutVal[i]; --i ){
         ++mNumRec[i];

         if( thisPairType == PI0_GOOD_PT )
            ++mNumRecSigA[i];
         if( thisPairType != PHOTON_CONV && thisPairType != OTHER_PAIR )
            ++mNumRecSigB[i];
      };
   };
};

void McPi0CutOptSelectorPreE::cutFuncSmdRatio( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 ) {
   EEmcSmdCluster_t *clus1u = (EEmcSmdCluster_t*)mClusArr->At( hit1->uClusIdx );
   EEmcSmdCluster_t *clus1v = (EEmcSmdCluster_t*)mClusArr->At( hit1->vClusIdx );
   EEmcSmdCluster_t *clus2u = (EEmcSmdCluster_t*)mClusArr->At( hit2->uClusIdx );
   EEmcSmdCluster_t *clus2v = (EEmcSmdCluster_t*)mClusArr->At( hit2->vClusIdx );

   Float_t eSmdFrac1 = (clus1u->energy + clus1v->energy ) / hit1->eTow;
   Float_t eSmdFrac2 = (clus2u->energy + clus2v->energy ) / hit2->eTow;

   if( hit1->ePre1 <= mEpre1max && hit2->ePre1 <= mEpre1max 
//        hit1->ePre2 <= mPre2max && hit2->ePre2 <= mPre2max && 
//        hit1->ePost <= mPostMax && hit2->ePost <= mPostMax
       ){

      for( Int_t i=0; i<mNumCuts && eSmdFrac1 > mCutVal[i] && eSmdFrac2 > mCutVal[i]; ++i ){
         ++mNumRec[i];

         if( thisPairType == PI0_GOOD_PT )
            ++mNumRecSigA[i];
         if( thisPairType != PHOTON_CONV && thisPairType != OTHER_PAIR )
            ++mNumRecSigB[i];
      };
   };
};

Bool_t McPi0CutOptSelectorPreE::checkMcPhoton( Int_t photonIdx, Int_t cutIdx ){

   Bool_t passes = 1;
   McParticle_t *particle = (McParticle_t*)mMcIArr->UncheckedAt( photonIdx );

   switch( mCutType ){
   case PRE1_MAX:
      passes = ( particle->ePre1 < mCutVal[ cutIdx ] );
      break;
   case PRE2_MAX:
      passes = ( particle->ePre2 < mCutVal[ cutIdx ] );
      break;
   case POST_MAX:
      passes = ( particle->ePost < mCutVal[ cutIdx ] );
      break;
   case PRE1_RATIO:
      passes = ( particle->ePre1 / particle->E < mCutVal[ cutIdx ] );
      break;
   case PRE2_RATIO:
      passes = ( particle->ePre2 / particle->E < mCutVal[ cutIdx ] );
      break;
   case POST_RATIO:
      passes = ( particle->ePost / particle->E < mCutVal[ cutIdx ] );
      break;
   case SMD_RATIO:
#ifdef ANOTHER_WAY
      Double_t eSmd = 0;

      // check to see whether already computed the value on this event
      std::map< Int_t, Double_t >::iterator smdEmapIter = mSmdEmap.find( photonIdx );
      if( smdEmapIter == mSmdEmap.end() ){

         Int_t sector = particle->sector;

         EEmcEnergy_t *energy = (EEmcEnergy_t*)mMcEEmcEnergyArr->UncheckedAt( photonIdx );
         assert( energy );

         // copy array
         Double_t eArr[288];
         EEmcElement_t* elemPtr = &energy->eSmd.sec[sector].layer[0].strip[0];
         for( Double_t *p = eArr; p != &eArr[288]; ++p, ++elemPtr )
            *p = elemPtr->energy;

         // smooth
         TH1::SmoothArray( 288, eArr, 10 );

         // sum
         Double_t eSmd = 0;
         Int_t uPos = particle->uPos+0.5;
         for( Double_t *p = &eArr[std::max(0, uPos-3)]; p <= &eArr[std::min( 288, uPos+3 )]; ++p )
            eSmd += *p;

         // copy array
         elemPtr = &energy->eSmd.sec[sector].layer[1].strip[0];
         for( Double_t *p = eArr; p != &eArr[288]; ++p, ++elemPtr )
            *p = elemPtr->energy;

         // smooth
         TH1::SmoothArray( 288, eArr, 10 );

         // sum
         Int_t vPos = particle->vPos+0.5;
         for( Double_t *p = &eArr[std::max(0, vPos-3)]; p <= &eArr[std::min( 288, vPos+3 )]; ++p )
            eSmd += *p;

         mSmdEmap[ photonIdx ] = eSmd;
      } else {
         eSmd = smdEmapIter->second;
      };

      passes = ( eSmd / particle->E > mCutVal[ cutIdx ] );
#else
      passes = ( ( particle->uE + particle->vE ) / particle->E > mCutVal[ cutIdx ] );
#endif
   };

   return passes;
};

ClassImp(McPi0CutOptSelectorPreE);

/*
 * $Id: McPi0CutOptSelectorPreE.cxx,v 1.2 2012/11/26 20:21:36 sgliske Exp $
 * $Log: McPi0CutOptSelectorPreE.cxx,v $
 * Revision 1.2  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/07/20 20:41:01  sgliske
 * creation
 *
 *
 * 
 */
