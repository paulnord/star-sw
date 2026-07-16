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
#include <TMath.h>

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcEnergy.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcParticleCandidate.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "Pi0TypeSolver.h"
#include "Pi0Merger.h"

#include <list>
#include <set>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "McPi0CutOptSelectorAddative.h"

// Constructor: initialize all the pointers to zero.
McPi0CutOptSelectorAddative::McPi0CutOptSelectorAddative() : McPi0CutOptSelector(), mEthres(2), mVertexBranch(0), mEnergyBranch(0),
                                                             mVertex(0), mEnergy(0), mTypeSolver2(0) { /* */ };

McPi0CutOptSelectorAddative::~McPi0CutOptSelectorAddative(){
   if( mTypeSolver2 )
      delete mTypeSolver2;
};

// Initialize
void McPi0CutOptSelectorAddative::Init( TTree* tree1 ){
   mUseDaughterMap = 1;
   mSkipMassCut = 1;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   tree1->SetBranchAddress("vertex",     &mVertex, &mVertexBranch );
   tree1->SetBranchAddress("eemcEnergy", &mEnergy, &mEnergyBranch );

   mEthres = 2.0;
   if( fOption == "IU" ){
      mEthres = 1.5;
   }  else if( fOption == "TSIU" ) {
      mEthres = 2.0;
   }  else if( fOption == "TSP" ) {
      mEthres = 2.5;
   } else {
      Abort("invalid algorithm specification");
   };

   mCutVal.clear();
   mCutVal.reserve(9);
   for( Int_t i=0; i<9; ++i )
      mCutVal.push_back( i );

   mTypeSolver2 = new Pi0TypeSolver( mRthresT, mPTres );

   // initilize parent
   McPi0CutOptSelector::Init( tree1 );

   hMassSigA.reserve( mNumCuts );
   hMassSigB.reserve( mNumCuts );
   hMassBkgA.reserve( mNumCuts );
   hMassBkgB.reserve( mNumCuts );
   hMassRec.reserve( mNumCuts );

   std::stringstream ss;
   for( Int_t i=0; i<mNumCuts; ++i ){
      std::string name( "hMass" );
      std::string title( "Cut #" );

      ss.clear();
      ss.str("");
      ss << i;

      hMassSigA[i] = new TH1F( ( name + "_sigA_" + ss.str() ).data(), ( title + ss.str() + ", Sig. A" ).data(), 100, 0, 0.6 );
      hMassSigB[i] = new TH1F( ( name + "_sigB_" + ss.str() ).data(), ( title + ss.str() + ", Sig. B" ).data(), 100, 0, 0.6 );
      hMassBkgA[i] = new TH1F( ( name + "_bkgA_" + ss.str() ).data(), ( title + ss.str() + ", Bkg. A" ).data(), 100, 0, 0.6 );
      hMassBkgB[i] = new TH1F( ( name + "_bkgB_" + ss.str() ).data(), ( title + ss.str() + ", Bkg. B" ).data(), 100, 0, 0.6 );
      hMassRec[i] = new TH1F( ( name + "_rec_" + ss.str() ).data(), ( title + ss.str() ).data(), 100, 0, 0.6 );

      fOutput->Add( hMassSigA[i] );
      fOutput->Add( hMassSigB[i] );
      fOutput->Add( hMassBkgA[i] );
      fOutput->Add( hMassBkgB[i] );
      fOutput->Add( hMassRec[i] );

   };

};

// process each entry
Bool_t McPi0CutOptSelectorAddative::Process(Long64_t entry) {

   // process the parent
   Bool_t allOK = McPi0CutOptSelector::Process( entry );
   if( !allOK )
      return allOK;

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
            ++mNumGen[0];

            if( photon1->ePre1 < 0.04 && photon2->ePre1 < 0.04 ){
               ++mNumGen[1];

               if( (photon1->uE + photon1->vE ) / photon1->E > 0.006 && (photon2->uE + photon2->vE ) / photon2->E > 0.006 ){
                  ++mNumGen[2];

                  Float_t eta1 = photon1->momentum.Eta();
                  Float_t eta2 = photon2->momentum.Eta();

                  if( eta1 > 1.086 && eta1 < 2.0 && eta2 > 1.086 && eta2 < 2.0 ){
                     ++mNumGen[3];
                     ++mNumGen[4];
                     ++mNumGen[5];

                     if( photon1->E / TMath::CosH( eta1 ) > 1.5 && photon2->E / TMath::CosH( eta2 ) > 1.5 ){
                        ++mNumGen[6];
                        ++mNumGen[7];
                        ++mNumGen[8];
                     };
                  };
               };
            };
         };
      };
   };

   // need to count cut #0 in a seperate loop
   {
      // copy to a list
      std::list< EEmc2ParticleCandidate_t > recPairsNoMerge;
      TIter recIter( mPi0Arr );
      EEmc2ParticleCandidate_t* pi0 = 0;
      while( ( pi0 = (EEmc2ParticleCandidate_t*)recIter.Next() ) )
         recPairsNoMerge.push_back( EEmc2ParticleCandidate_t( *pi0 ) );

      // determine the types without merging
      mTypeSolver2->solve( mMcPArr, recPairsNoMerge );

      // loop over all pairs
      for( recPairIter = recPairsNoMerge.begin(); recPairIter != recPairsNoMerge.end(); ++recPairIter ){
         EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx1 );
         EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx2 );

         if( hit1 && hit2 && hit1->eTow > mEthres && hit2->eTow > mEthres ){
            Int_t thisPairType = mTypeSolver2->getType( &(*recPairIter) );
            addRec( 0, thisPairType, recPairIter->M );
         };
      };
   };

   // now count how many rec above cuts
   for( recPairIter = mRecPairs.begin(); recPairIter != mRecPairs.end(); ++recPairIter ){
      EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx1 );
      EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx2 );

      EEmcParticleCandidate_t *photon1 = (EEmcParticleCandidate_t*)mPhotonArr->At( recPairIter->hitIdx1 );
      EEmcParticleCandidate_t *photon2 = (EEmcParticleCandidate_t*)mPhotonArr->At( recPairIter->hitIdx2 );

      //cout << hit1->eTow << ' ' << mEthres << endl;
      if( hit1 && hit2 && hit1->eTow > mEthres && hit2->eTow > mEthres ){
         Int_t thisPairType = mTypeSolver->getType( &(*recPairIter) );

         if( hit1->ePre1 < 0.04 && hit2->ePre1 < 0.04 ){
            addRec( 1, thisPairType, recPairIter->M );

            EEmcSmdCluster_t *clus1u = (EEmcSmdCluster_t*)mClusArr->At( hit1->uClusIdx );
            EEmcSmdCluster_t *clus1v = (EEmcSmdCluster_t*)mClusArr->At( hit1->vClusIdx );
            EEmcSmdCluster_t *clus2u = (EEmcSmdCluster_t*)mClusArr->At( hit2->uClusIdx );
            EEmcSmdCluster_t *clus2v = (EEmcSmdCluster_t*)mClusArr->At( hit2->vClusIdx );

            if( (clus1u->energy + clus1v->energy ) / hit1->eTow > 0.006 && (clus2u->energy + clus2v->energy ) / hit2->eTow > 0.006 ){
               addRec( 2, thisPairType, recPairIter->M );

               Float_t eta1 = photon1->momentum.Eta();
               Float_t eta2 = photon2->momentum.Eta();

               if( eta1 > 1.086 && eta1 < 2.0 && eta2 > 1.086 && eta2 < 2.0 ){
                  addRec( 3, thisPairType, recPairIter->M );

                  mVertexBranch->GetEntry( entry );
                  if( mVertex && mVertex->Z() > -150 && mVertex->Z() < 150 ){
                     addRec( 4, thisPairType, recPairIter->M );

                     // now need to find at least one tower in the event with ET0 > 1.5 GeV

                     Bool_t foundOne = 0;

                     mEnergyBranch->GetEntry( entry );
                     assert( mEnergy );

                     // start by checking the obvious--the towers under the hits
                     for( Int_t i=0; i<hit1->numUsedTowers && !foundOne; ++i )
                        foundOne |= ( mEnergy->eTow.getByIdx( hit1->usedTowerIdx[i] ).energy * getSechForTower( hit1->usedTowerIdx[i] ) > 1.5 );

                     for( Int_t i=0; i<hit2->numUsedTowers && !foundOne; ++i )
                        foundOne |= ( mEnergy->eTow.getByIdx( hit2->usedTowerIdx[i] ).energy * getSechForTower( hit2->usedTowerIdx[i] ) > 1.5 );

                     if( !foundOne )
                        for( Int_t i=0; i<720 && !foundOne; ++i )
                           foundOne |= ( mEnergy->eTow.getByIdx( i ).energy * getSechForTower( i ) > 1.5 );

                     if( foundOne ){
                        addRec( 5, thisPairType, recPairIter->M );

                        if( photon1->E / TMath::CosH( eta1 ) > 1.5 && photon2->E / TMath::CosH( eta2 ) > 1.5 ){
                           addRec( 6, thisPairType, recPairIter->M );

                           // next need to count the number of hits under the given towers
                           // make a std::set of the used indices.
                           std::set< Int_t > usedTowers;

                           // add towers used in hit 1
                           for( Int_t i=0; i<hit1->numUsedTowers; ++i )
                              if( hit1->usedTowerWeight[i] > 0 )
                                 usedTowers.insert( hit1->usedTowerIdx[i] );

                           // add towers used in hit 2
                           for( Int_t i=0; i<hit2->numUsedTowers; ++i )
                              if( hit2->usedTowerWeight[i] > 0 )
                                 usedTowers.insert( hit1->usedTowerIdx[i] );

                           Int_t count = 0;
                           TIter hitIter( mHitArr );
                           EEmcHit_t *hit = 0;
                           while( ( hit = (EEmcHit_t*)hitIter.Next() ) )
                              count += usedTowers.count( hit->centralTowerIdx );

                           if( count <= 4 ){
                              addRec( 7, thisPairType, recPairIter->M );

                              if( clus1u->sector == clus2u->sector )
                                 addRec( 8, thisPairType, recPairIter->M );
                           };
                        };
                     };
                  };
               };
            };
         };
      };
   };

   // pass control back to child class
   return kTRUE;
};

Float_t McPi0CutOptSelectorAddative::getSechForTower( Int_t towIdx ){
   static Float_t sechPerBin[12] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };

   if( !sechPerBin[0] ){
      Float_t etaBins[] = {
         2.0    , 
         1.9008 , 1.8065 , 1.7168 , 1.6317 , 1.5507 , 1.4738 ,
         1.4007 , 1.3312 , 1.2651 , 1.2023 , 1.1427 , 1.086  ,
         0.0
      };

      for( Int_t i = 0; i < 12; ++i )
         sechPerBin[i] = 1./TMath::CosH( (etaBins[i] + etaBins[i+1]) * 0.5 );
   };

   return sechPerBin[ towIdx % 12 ];
};

ClassImp(McPi0CutOptSelectorAddative);

/*
 * $Id: McPi0CutOptSelectorAddative.cxx,v 1.5 2012/11/26 20:21:35 sgliske Exp $
 * $Log: McPi0CutOptSelectorAddative.cxx,v $
 * Revision 1.5  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.4  2012/07/21 05:11:19  sgliske
 * updates and bug fixes
 *
 * Revision 1.3  2012/07/21 05:01:47  sgliske
 * now it is working like is supposed to work
 *
 * Revision 1.2  2012/07/21 04:44:39  sgliske
 * update
 *
 * Revision 1.1  2012/07/20 21:29:51  sgliske
 * creation
 *
 *
 * 
 */
