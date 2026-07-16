/* 
 * \author S. Gliske, Aug 2012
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

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcParticleCandidate.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "StRoot/StEEmcPool/EEmcTreeContainers/StSpinInfo.h"

#include "Pi0Merger.h"

#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "Pi0eventNumberSelector.h"

// constants

// Constructor: initialize all the pointers to zero.
Pi0eventNumberSelector::Pi0eventNumberSelector( TTree *) :
   TriggerUser(), Pi0user(), mFileNumber(-1), mLowerMass(0.04), mUpperMass(0.07) {

   requireBxingCut(1);

   // nothing else to do
};

Pi0eventNumberSelector::~Pi0eventNumberSelector(){
   // nothing to do
};

// Initialize
void Pi0eventNumberSelector::Init( TTree* tree1 ){
   //cout << "Pi0eventNumberSelector::Init( TTree* tree1 )" << endl;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initilize the trigger portion
   initTriggers( tree1 );

   // initialize the pi0 portion
   initPi0s( tree1, fOption );

   mFileNumber = -1;

   //cout << "-----> COMPLETED Pi0eventNumberSelector::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t Pi0eventNumberSelector::Process(Long64_t entry) {

   if( entry == 0 )
      ++mFileNumber;

   // check trigger and jump out now (with no error) if it fails
   if( !eventPassesTrigger( entry ) )
      return kTRUE;

   // get pi0s
   assert( getPi0s(entry) == 0 );

   // jump out now if no pi0s this event
   if( mPairVec.empty() )
      return kTRUE;

   // iterate over rec pairs and make output
   std::vector< std::pair< const EEmc2ParticleCandidate_t*, Int_t > >::iterator pairIter;

   for( pairIter = mPairVec.begin(); pairIter != mPairVec.end(); ++pairIter ){
      const EEmc2ParticleCandidate_t* recPair = pairIter->first;

      Double_t M = recPair->M;

      if( M > mLowerMass && M < mUpperMass ){

         EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( recPair->hitIdx1 );
         EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( recPair->hitIdx2 );

         EEmcSmdCluster_t *clus1u = (EEmcSmdCluster_t*)mClusArr->At( hit1->uClusIdx );
         EEmcSmdCluster_t *clus1v = (EEmcSmdCluster_t*)mClusArr->At( hit1->vClusIdx );
         EEmcSmdCluster_t *clus2u = (EEmcSmdCluster_t*)mClusArr->At( hit2->uClusIdx );
         EEmcSmdCluster_t *clus2v = (EEmcSmdCluster_t*)mClusArr->At( hit2->vClusIdx );

          Double_t pT = recPair->PT;
          Double_t eta = recPair->momentum.Eta();
          Double_t phi = recPair->momentum.Phi();
//          Double_t E = recPair->E;
//          Double_t D = recPair->D;
//          Double_t Z = recPair->Z;
//          Double_t hit1pre2 = hit1->ePre2;
//          Double_t hit2pre2 = hit2->ePre2;
//          Double_t hit1post = hit1->ePost;
//          Double_t hit2post = hit2->ePost;

          cout << "o: "
               << mFileNumber << ' ' << entry
               << " | " << clus1u->sector << ' ' << clus1v->sector << ' ' << clus2u->sector << ' ' << clus2v->sector
               << " | " << clus1u->meanPos << ' ' << clus1v->meanPos << ' ' << clus2u->meanPos << ' ' << clus2v->meanPos
               << " | " << clus1u->seedStripIdx << ' ' << clus1v->seedStripIdx << ' ' << clus2u->seedStripIdx << ' ' << clus2v->seedStripIdx
               << " | " << clus1u->numUsedStrips << ' ' << clus1v->numUsedStrips << ' ' << clus2u->numUsedStrips << ' ' << clus2v->numUsedStrips
               << " | " << pT << ' ' << eta << ' ' << phi
               << endl;
      };
   };

   // no errors
   return kTRUE;
};

void Pi0eventNumberSelector::Terminate(){
   // nothing to do here for now...
};

ClassImp(Pi0eventNumberSelector);

/*
 * $Id: Pi0eventNumberSelector.cxx,v 1.1 2013/01/02 19:36:46 sgliske Exp $
 * $Log: Pi0eventNumberSelector.cxx,v $
 * Revision 1.1  2013/01/02 19:36:46  sgliske
 * creation
 *
 * 
 */
