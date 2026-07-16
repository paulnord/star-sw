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

#include "Pi0Kin2DSelector.h"

// constants

const Int_t Pi0Kin2DSelector::nBinsPT = 9;
const Double_t Pi0Kin2DSelector::mPTbins[] = { 0, 4, 5, 6, 7, 8, 9, 10, 12, 16 };

// Constructor: initialize all the pointers to zero.
Pi0Kin2DSelector::Pi0Kin2DSelector( TTree *) :
   TriggerUser(), mClusBranch(0), mHitBranch(0), mPi0Branch(0), mPhotonBranch(0), mVertexBranch(0), mBbcOnlineTimeDiffBranch(0),
   mClusArr(0), mHitArr(0), mPi0Arr(0), mPhotonArr(0), mVertex(0), mBbcOnlineTimeDiff(0),
   mRthresM(0.05), mEthres(2), mVertZlow(-200), mVertZhigh(200), mBbcTBinLower(6), mBbcTBinHigher(10), mEtaLower(0.8), mEtaHigher(1.8), mDetEtaLower( 1.086 ), mDetEtaHigher( 2.0 ) {

   // nothing else to do
};

Pi0Kin2DSelector::~Pi0Kin2DSelector(){
   // nothing to do
};

// Initialize
void Pi0Kin2DSelector::Init( TTree* tree1 ){
   //cout << "Pi0Kin2DSelector::Init( TTree* tree1 )" << endl;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initilize the trigger portion
   initTriggers( tree1 );

   TTree* tree3 = tree1->GetFriend("part3");
   assert( tree3 );

   TTree* tree2 = tree1->GetFriend("part2");
   assert( tree2 );

   tree1->SetBranchAddress("vertex",               &mVertex,    &mVertexBranch );
   tree1->SetBranchAddress("bbcOnlineTimeDiff",    &mBbcOnlineTimeDiff, &mBbcOnlineTimeDiffBranch );
   tree2->SetBranchAddress("eemcClusArr",          &mClusArr,   &mClusBranch );
   tree2->SetBranchAddress("eemcHitArr",           &mHitArr,    &mHitBranch );
   tree3->SetBranchAddress("pi0",                  &mPi0Arr,    &mPi0Branch );
   tree3->SetBranchAddress("photon",               &mPhotonArr, &mPhotonBranch );

   assert( mVertexBranch );
   assert( mBbcOnlineTimeDiffBranch );
   assert( mClusBranch );
   assert( mHitBranch );
   assert( mPi0Branch );
   assert( mPhotonBranch );

   // construct the histograms

   hM = new TH2D( "hM", "M_{#gamma#gamma} vs. P_{T};M_{#gamma#gamma} [GeV];P_{T} Bin Number]", 120, 0, 0.6, nBinsPT, 0, nBinsPT );
   hE = new TH2D( "hE", "E_{#gamma#gamma} vs. P_{T};E_{#gamma#gamma} [GeV];P_{T} Bin Number]", 100, 2, 42, nBinsPT, 0, nBinsPT ); 
   hZ = new TH2D( "hZ", "Z_{#gamma#gamma} vs. P_{T};Z_{#gamma#gamma};P_{T} Bin Number]", 100, 0, 1.0, nBinsPT, 0, nBinsPT );
   hEta = new TH2D( "hEta", "Phys. #eta vs. P_{T};Phys. #eta;P_{T} Bin Number]", 100, 0.5, 2.5, nBinsPT, 0, nBinsPT );
   hVZ = new TH2D( "hVZ", "Vert. Z vs. P_{T};Vert. Z [cm];P_{T} Bin Number]", 100, mVertZlow, mVertZhigh, nBinsPT, 0, nBinsPT );

   hM->Sumw2();
   hE->Sumw2();
   hZ->Sumw2();
   hEta->Sumw2();
   hVZ->Sumw2();

   fOutput->Add( hM );
   fOutput->Add( hE );
   fOutput->Add( hZ );
   fOutput->Add( hEta );
   fOutput->Add( hVZ );

   mEthres = 2.0;
   if( fOption(0,2) == "IU" ){
      mEthres = 1.5;
   }  else if( fOption(0,4) == "TSIU" ) {
      mEthres = 2.0;
   }  else if( fOption(0,3) == "TSP" ) {
      mEthres = 2.5;
   } else {
      Abort("invalid algorithm specification");
   };

   nPi0 = 0;

   //cout << "-----> COMPLETED Pi0Kin2DSelector::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t Pi0Kin2DSelector::Process(Long64_t entry) {

   // check trigger and jump out now (with no error) if it fails
   if( !eventPassesTrigger( entry ) )
      return kTRUE;

   //cout << "mMcPBranch is at " << mMcPBranch << endl;

   assert( mVertexBranch );
   mVertexBranch->GetEntry( entry );

   assert( mVertexBranch );
   mVertexBranch->GetEntry( entry );
   mBbcOnlineTimeDiff = 0;

   // check vertex cut

   Bool_t passesVertexCut = 1;

   if( mVertex->Z() < mVertZlow || mVertex->Z() > mVertZhigh ){
      passesVertexCut = 0;
   } else if( mVertex->Z() < -900 ){
      // flag the vertex is not valid, so check the BBC time bin

      assert( mBbcOnlineTimeDiffBranch );
      mBbcOnlineTimeDiffBranch->GetEntry( entry );

      if( mBbcOnlineTimeDiff < mBbcTBinLower || mBbcOnlineTimeDiff > mBbcTBinHigher )
         passesVertexCut = 0;
   };

   // want Z-plot over wider Z, so don't cut on Z-vertex yet

   //cout << "processing entry " << entry << endl;
   assert( mClusBranch );
   assert( mHitBranch );
   assert( mPi0Branch );
   assert( mPhotonBranch );

   // load entry from the branches
   mClusBranch->GetEntry( entry );
   mHitBranch->GetEntry( entry );
   mPi0Branch->GetEntry( entry );
   mPhotonBranch->GetEntry( entry );

   // clear
   mRecPairs.clear();

   // merge pi0s that are too close
   Pi0Merger merger( mRthresM );
   merger( mPhotonArr, mPi0Arr, mRecPairs );


   // iterate over rec pairs, and remove those not passing cuts
   std::list< EEmc2ParticleCandidate_t >::iterator recPairIter, recPairIter2;
   for( recPairIter = mRecPairs.begin(); recPairIter != mRecPairs.end(); ++recPairIter ){

      Double_t pT = recPairIter->momentum.Perp();
      if( pT > 0 ){
         Double_t eta = recPairIter->momentum.Eta();

         if( recPairIter->M < 0.6 && pT < mPTbins[nBinsPT] ){

            EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx1 );
            EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx2 );

            if( hit1 && hit2 && 
                hit1->eTow > mEthres && hit1->ePre1 < 0.04 && hit1->eta > mDetEtaLower && hit1->eta < mDetEtaHigher && 
                hit2->eTow > mEthres && hit2->ePre1 < 0.04 && hit2->eta > mDetEtaLower && hit2->eta < mDetEtaHigher ){

               EEmcSmdCluster_t *clus1u = (EEmcSmdCluster_t*)mClusArr->At( hit1->uClusIdx );
               EEmcSmdCluster_t *clus1v = (EEmcSmdCluster_t*)mClusArr->At( hit1->vClusIdx );
               EEmcSmdCluster_t *clus2u = (EEmcSmdCluster_t*)mClusArr->At( hit2->uClusIdx );
               EEmcSmdCluster_t *clus2v = (EEmcSmdCluster_t*)mClusArr->At( hit2->vClusIdx );

               if( (clus1u->energy + clus1v->energy ) / hit1->eTow > 0.006 && (clus2u->energy + clus2v->energy ) / hit2->eTow > 0.006 ){

                  // determine PT bin
                  Int_t PTbin = 0;
                  while( PTbin <= nBinsPT && mPTbins[PTbin] < recPairIter->PT )
                     ++PTbin;
                  --PTbin;  // want 1st valid bin to be 0th bin

                  if( passesVertexCut ) {
                     if( eta > mEtaLower && eta < mEtaHigher ){
                        hM->Fill( recPairIter->M, PTbin );
                        hE->Fill( recPairIter->E, PTbin );
                        hZ->Fill( recPairIter->Z, PTbin );
                        hVZ->Fill( mVertex->Z(), PTbin );
                        ++nPi0;
                     };
                     hEta->Fill( eta, PTbin );
                  };

                  //                  if( eta > mEtaLower && eta < mEtaHigher )
               };
            };
         };
      };
   };

   // no errors
   return kTRUE;
};

void Pi0Kin2DSelector::Terminate(){
   cout << "Found a total of " << nPi0 << " pi0 candidates" << endl;
};

ClassImp(Pi0Kin2DSelector);

/*
 * $Id: Pi0Kin2DSelector.cxx,v 1.8 2012/11/26 20:21:36 sgliske Exp $
 * $Log: Pi0Kin2DSelector.cxx,v $
 * Revision 1.8  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.7  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.6  2012/09/21 22:32:14  sgliske
 * update
 *
 * Revision 1.5  2012/09/19 19:58:54  sgliske
 * added parents: TriggerUser and L2MockUp
 *
 * Revision 1.4  2012/09/06 21:55:59  sgliske
 * added BBC time bin cut and eta hist
 *
 * Revision 1.3  2012/09/05 19:26:42  sgliske
 * added bXing cut for data and BBC time bin for MC
 *
 * Revision 1.2  2012/08/01 21:34:22  sgliske
 * update
 *
 * Revision 1.1  2012/07/24 19:18:37  sgliske
 * creation
 *
 *
 *
 * 
 */
