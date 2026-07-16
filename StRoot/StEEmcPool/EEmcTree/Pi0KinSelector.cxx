/* 
 * \author S. Gliske, July 2012
 *
 * For description, see header.
 *
 */

#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TSelector.h>
#include <TClonesArray.h>
#include <TList.h>
#include <assert.h>

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcParticleCandidate.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "Pi0Merger.h"

#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "Pi0KinSelector.h"

// Constructor: initialize all the pointers to zero.
Pi0KinSelector::Pi0KinSelector( TTree *) :
   mClusBranch(0), mHitBranch(0), mPi0Branch(0), mPhotonBranch(0), mVertexBranch(0),
   mClusArr(0), mHitArr(0), mPi0Arr(0), mPhotonArr(0), mVertex(0),
   mPTlow(4), mPThigh(25), mMlow(0.1), mMhigh(0.2), mEtaLow(0.9), mEtaHigh(2.1), mRthres(0.05),
   hPi0M(0), hPi0E(0), hPi0Eta(0) {

   // nothing else to do
};

Pi0KinSelector::~Pi0KinSelector(){
   // nothing else to do
};

// Initialize
void Pi0KinSelector::Init( TTree* tree1 ){

   // set energy cut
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

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   TTree* tree3 = tree1->GetFriend("part3");
   assert( tree3 );

   TTree* tree2 = tree1->GetFriend("part2");
   assert( tree2 );

   tree1->SetBranchAddress("vertex",               &mVertex,    &mVertexBranch );
   tree2->SetBranchAddress("eemcClusArr",          &mClusArr,   &mClusBranch );
   tree2->SetBranchAddress("eemcHitArr",           &mHitArr,    &mHitBranch );
   tree3->SetBranchAddress("pi0",                  &mPi0Arr,    &mPi0Branch );
   tree3->SetBranchAddress("photon",               &mPhotonArr, &mPhotonBranch );

   assert( mVertexBranch );
   assert( mClusBranch );
   assert( mHitBranch );
   assert( mPi0Branch );
   assert( mPhotonBranch );

   hPi0Eta = new TH1F( "hPi0Eta", ";#eta of #gamma#gamma system; Counts per bin", 100, mEtaLow, mEtaHigh );
   fOutput->Add( hPi0Eta );

   hPi0E = new TH1F( "hPi0E", ";E_{#gamma#gamma} [GeV]; Counts per 0.5 GeV", 100, 2, 52 );
   fOutput->Add( hPi0E );

   hPi0M = new TH1F( "hPi0M", ";M_{#gamma#gamma} [GeV]; Counts per 6 MeV", 100, 0, 0.6 );
   fOutput->Add( hPi0M );

   hVertexZ = new TH1F( "hVertexZ", ";Z of Vertex [cm]; Counts per 3 cm", 100, -150, 150 );
   fOutput->Add( hVertexZ );
};


// process each entry
Bool_t Pi0KinSelector::Process(Long64_t entry) {

   assert( mVertexBranch );
   assert( mClusBranch );
   assert( mHitBranch );
   assert( mPi0Branch );
   assert( mPhotonBranch );

   mVertexBranch->GetEntry( entry );
   mClusBranch->GetEntry( entry );
   mHitBranch->GetEntry( entry );
   mPi0Branch->GetEntry( entry );
   mPhotonBranch->GetEntry( entry );

   // container to hold merged pi0 candidates (photon pairs)
   std::list< EEmc2ParticleCandidate_t > pi0List;
   std::list< EEmc2ParticleCandidate_t >::iterator pi0ListIter;

   // merge pi0s that are too close
   Pi0Merger merger( mRthres );
   merger( mPhotonArr, mPi0Arr, pi0List );

   if( entry == 0 )
      cout << "Merge dropped from " << mPi0Arr->GetEntries() << " to " << pi0List.size() << endl;

   // iterate over rec pairs, and remove those not passing cuts
   for( pi0ListIter = pi0List.begin(); pi0ListIter != pi0List.end(); ++pi0ListIter ){

      // copy result, so only have to compute once
      Float_t etaPi0 = pi0ListIter->momentum.Eta();

      // cuts on pi0
      if( etaPi0 > mEtaLow && etaPi0 < mEtaHigh && pi0ListIter->PT > mPTlow && pi0ListIter->PT < mPThigh ){
         EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( pi0ListIter->hitIdx1 );
         EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( pi0ListIter->hitIdx2 );

         EEmcSmdCluster_t *clus1u = (EEmcSmdCluster_t*)mClusArr->At( hit1->uClusIdx );
         EEmcSmdCluster_t *clus1v = (EEmcSmdCluster_t*)mClusArr->At( hit1->vClusIdx );
         EEmcSmdCluster_t *clus2u = (EEmcSmdCluster_t*)mClusArr->At( hit2->uClusIdx );
         EEmcSmdCluster_t *clus2v = (EEmcSmdCluster_t*)mClusArr->At( hit2->vClusIdx );

         if( hit1 && hit2 && hit1->eTow > mEthres && hit2->eTow > mEthres && hit1->ePre1 < 0.04 && hit2->ePre1 < 0.04 &&
             (clus1u->energy + clus1v->energy ) / hit1->eTow > 0.006 && (clus2u->energy + clus2v->energy ) / hit2->eTow > 0.006 ) {

            hPi0M->Fill( pi0ListIter->M );

            if( pi0ListIter->M > mMlow && pi0ListIter->M < mMhigh ){
               hPi0E->Fill( pi0ListIter->E );
               hPi0Eta->Fill( etaPi0 );
               hVertexZ->Fill( mVertex->Z() );
            };
         };
      };
   };

   // pass control back to child class
   return kTRUE;
};

void Pi0KinSelector::Terminate(){
   // nothing to do
};

ClassImp(Pi0KinSelector);

/*
 * $Id: Pi0KinSelector.cxx,v 1.2 2012/11/26 20:21:36 sgliske Exp $
 * $Log: Pi0KinSelector.cxx,v $
 * Revision 1.2  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/07/24 15:26:01  sgliske
 * creation
 *
 *
 * 
 */
