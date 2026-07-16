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

#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "McPi0CutOptSelectorGammaE.h"

// Constructor: initialize all the pointers to zero.
McPi0CutOptSelectorGammaE::McPi0CutOptSelectorGammaE( TTree *) : McPi0CutOptSelector() { /* */ };

McPi0CutOptSelectorGammaE::~McPi0CutOptSelectorGammaE(){ /* */ };

// Initialize
void McPi0CutOptSelectorGammaE::Init( TTree* tree1 ){
   cout << "McPi0CutOptSelectorGammaE::Init( TTree* tree1 )" << endl;

   mUseDaughterMap = 1;
   mXtitle = "Min. Photon Energy [GeV]";
   mCutVal.reserve(100);

    for( Float_t e = 0.5; e <= 4.0; e += 0.1 )
       mCutVal.push_back( e );

    //   mCutVal.push_back( 1.5 );

   McPi0CutOptSelector::Init( tree1 );

   cout << "-----> COMPLETED McPi0CutOptSelectorGammaE::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t McPi0CutOptSelectorGammaE::Process(Long64_t entry) {

//    if( entry < 10 )
//       cout << "McPi0CutOptSelectorGammaE::Process(Long64_t entry) with entry = " << entry << endl;

   // process the parent
   Bool_t allOK = McPi0CutOptSelector::Process( entry );
   if( !allOK )
      return allOK;

   std::list< McParticle_t* >::iterator genPi0Iter;
   std::list< EEmc2ParticleCandidate_t >::iterator recPairIter;

   // set map associating gen pi0s with daughter photons
   updateDaughterMap();

   std::map< McParticle_t*, std::pair< McParticle_t*, McParticle_t* > >::iterator pi0daughterIter;

   // now count how many gen above cuts
   for( genPi0Iter = mGenPi0s.begin(); genPi0Iter != mGenPi0s.end(); ++genPi0Iter ){
      pi0daughterIter = mPi0daughterMap.find( *genPi0Iter );
      if( pi0daughterIter != mPi0daughterMap.end() ){

         McParticle_t* photon1 = pi0daughterIter->second.first;
         McParticle_t* photon2 = pi0daughterIter->second.second;

         if( photon1 && photon2 ){
            for( Int_t i=0; i<mNumCuts && photon1->E > mCutVal[i] && photon2->E > mCutVal[i]; ++i )
               ++mNumGen[i];

//             if( entry == 13 )
//                cout << "G2 " << entry << ' ' << ' ' << photon1->E << ' ' << photon2->E << endl;

         };
      };
   };

   // now count how many rec above cuts
   for( recPairIter = mRecPairs.begin(); recPairIter != mRecPairs.end(); ++recPairIter ){
//       EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx1 );
//       EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx2 );

      EEmcParticleCandidate_t* photon1 = (EEmcParticleCandidate_t*)mPhotonArr->UncheckedAt( recPairIter->hitIdx1 );
      EEmcParticleCandidate_t* photon2 = (EEmcParticleCandidate_t*)mPhotonArr->UncheckedAt( recPairIter->hitIdx2 );

      if( photon1 && photon2 && recPairIter->M > 0.1 && recPairIter->M < 0.2 ){

         Int_t thisPairType = mTypeSolver->getType( &(*recPairIter) );

//          if( entry == 13 )
//             cout << "R " << entry << ' ' << recPairIter->PT << ' ' << recPairIter->momentum.Eta() << " t" << thisPairType << ' ' << photon1->E << ' ' << photon2->E << endl;

         for( Int_t i=0; i<mNumCuts && photon1->E > mCutVal[i] && photon2->E > mCutVal[i]; ++i ){
            ++mNumRec[i];

            if( thisPairType == PI0_GOOD_PT )
               ++mNumRecSigA[i];
            if( thisPairType != PHOTON_CONV && thisPairType != OTHER_PAIR )
               ++mNumRecSigB[i];
         };
      };
   };

   // pass control back to child class
   return kTRUE;
};

ClassImp(McPi0CutOptSelectorGammaE);

/*
 * $Id: McPi0CutOptSelectorGammaE.cxx,v 1.2 2012/11/26 20:21:35 sgliske Exp $
 * $Log: McPi0CutOptSelectorGammaE.cxx,v $
 * Revision 1.2  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/07/17 20:01:33  sgliske
 * updates
 *
 *
 * 
 */
