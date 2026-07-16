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

#include "McPi0DeltaRSelector.h"

// Constructor: initialize all the pointers to zero.
McPi0DeltaRSelector::McPi0DeltaRSelector( TTree *) :
   TriggerUser(), L2MockUp(), mMcPBranch(0), mClusBranch(0), mHitBranch(0), mPi0Branch(0), mPhotonBranch(0), mVertexBranch(0), mBbcOnlineTimeDiffBranch(0),
   mMcPArr(0), mClusArr(0), mHitArr(0), mPi0Arr(0), mPhotonArr(0), mVertex(0), mBbcOnlineTimeDiff(0),
   mRthresM(0.05), mEthres(2), mVertZlow(-120), mVertZhigh(120), mBbcTBinLower(6), mBbcTBinHigher(10), mEtaLower(0.8), mEtaHigher(2.0),
   mDetEtaLower( 1.11 ), mDetEtaHigher( 1.96 ),  mMinPT( 4 ), mMaxPT( 16 ) {

   // nothing else to do
};

McPi0DeltaRSelector::~McPi0DeltaRSelector(){
   // nothing
};

// Initialize
void McPi0DeltaRSelector::Init( TTree* tree1 ){
   //cout << "McPi0DeltaRSelector::Init( TTree* tree1 )" << endl;

   mChain = dynamic_cast< TChain* >( tree1 );

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initialize triggers
   initTriggers( tree1 );

   // initialize the L2 mockup
   initL2MockUp( tree1 );

   // get the friends

   TTree* tree3 = tree1->GetFriend("part3");
   assert( tree3 );

   TTree* tree2 = tree1->GetFriend("part2");
   assert( tree2 );

   TTree* treeMC = tree1->GetFriend("McTree");
   assert( treeMC );

   treeMC->LoadTree(0);
   treeMC->SetBranchAddress("ancestorParticleArr", &mMcPArr,    &mMcPBranch );

   tree1->SetBranchAddress("vertex",               &mVertex,    &mVertexBranch );
   tree1->SetBranchAddress("bbcOnlineTimeDiff",    &mBbcOnlineTimeDiff, &mBbcOnlineTimeDiffBranch );
   tree2->SetBranchAddress("eemcClusArr",          &mClusArr,   &mClusBranch );
   tree2->SetBranchAddress("eemcHitArr",           &mHitArr,    &mHitBranch );
   tree3->SetBranchAddress("pi0",                  &mPi0Arr,    &mPi0Branch );
   tree3->SetBranchAddress("photon",               &mPhotonArr, &mPhotonBranch );

   assert( mVertexBranch );
   assert( mBbcOnlineTimeDiffBranch );
   assert( mMcPBranch );
   assert( mClusBranch );
   assert( mHitBranch );
   assert( mPi0Branch );
   assert( mPhotonBranch );

   // construct the histograms

   hDeltaR = new TH1D( "hDeltaR", ";#Delta R;Counts Per 0.002", 50, 0, 0.1 );

   fOutput->Add( hDeltaR );

   hDeltaR->Sumw2();

   // partonic pT bins
   Char_t c[2] = "A";
   for( Int_t j=0; j<4; ++j, ++c[0] )
      hDeltaRper[j] = (TH1D*)hDeltaR->Clone( (std::string("hDeltaR_")+c).data() );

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

   mTried[0] = mTried[1] = mTried[2] = mTried[3] = 0;
   mTriedSigma[0] = mTriedSigma[1] = mTriedSigma[2] = mTriedSigma[3] = 0;
   mPartonicPTbin = 1;

   //cout << "-----> COMPLETED McPi0DeltaRSelector::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t McPi0DeltaRSelector::Process(Long64_t entry) {

#ifdef DEBUG
   cout << "--- new entry --- " << entry << endl;
#endif

   //cout << "mMcPBranch is at " << mMcPBranch << endl;

   std::string filename( mChain->GetFile()->GetName() );
   if( mLastFileName != filename ){
      mLastFileName = filename;
      cout << "Now on filename " << filename << endl;

      // determine which pT bin
      mPartonicPTbin = 0;
      if( filename.find("rcf10060") != std::string::npos )
         mPartonicPTbin = 0;
      else if( filename.find("rcf10061") != std::string::npos )
         mPartonicPTbin = 1;
      else if( filename.find("rcf10062") != std::string::npos )
         mPartonicPTbin = 2;
      else if( filename.find("rcf10063") != std::string::npos )
         mPartonicPTbin = 3;
      else
         assert( 1==2 ); // bad file name

      //cout << "\tPartonic PT bin is " << mPartonicPTbin << endl;

      const std::pair< Int_t, Double_t >& thisPair = mFileTriedSigmaMap[ mChain->GetFile()->GetName() ];
      const Int_t& tried = thisPair.first;
      const Double_t& sigma = thisPair.second;

      mTried[mPartonicPTbin] += tried;
      mTriedSigma[mPartonicPTbin] += tried*sigma;
   };

   // check the triggers first
   if( !eventPassesTrigger( entry ) )
      return kTRUE;   // just bail out now if didn't pass the trigger

   // check L2 mockup and jump out now (with no error) if it fails
   if( !eventPassesL2MockUp( entry ) )
      return kTRUE;

   Bool_t passesVertexCut = 1;

   assert( mVertexBranch );
   mVertexBranch->GetEntry( entry );
   mBbcOnlineTimeDiff = 0;

   // flag if not in the right position
   if( mVertex->Z() < mVertZlow || mVertex->Z() > mVertZhigh ){
      passesVertexCut = 0;
   } else if( mVertex->Z() < -900 ){
      // flag the vertex is not valid, so check the BBC time bin

      assert( mBbcOnlineTimeDiffBranch );
      mBbcOnlineTimeDiffBranch->GetEntry( entry );

      if( mBbcOnlineTimeDiff < mBbcTBinLower || mBbcOnlineTimeDiff > mBbcTBinHigher )
         passesVertexCut = 0;
   };

   // bail now
   if( !passesVertexCut )
      return kTRUE;

   //cout << "processing entry " << entry << endl;
   assert( mMcPBranch );
   assert( mClusBranch );
   assert( mHitBranch );
   assert( mPi0Branch );
   assert( mPhotonBranch );

   // load entry from the branches
   mMcPBranch->GetEntry( entry );
   mClusBranch->GetEntry( entry );
   mHitBranch->GetEntry( entry );
   mPi0Branch->GetEntry( entry );
   mPhotonBranch->GetEntry( entry );

   // clear
   mRecPairs.clear();

   // merge pi0s that are too close
   Pi0Merger merger( mRthresM );
   merger( mPhotonArr, mPi0Arr, mRecPairs );

   // store all the generated pi0s
   std::vector< McParticle_t* > genPool;
   std::vector< McParticle_t* >::iterator genPoolIter;

   // iterate over gen pairs and fill pool with those passing cuts
   TIter mcIter( mMcPArr );
   McParticle_t* mcTrack = 0;
   Int_t parentIdx = -1;
   while( ( mcTrack = (McParticle_t*)mcIter.Next() ) ){
      ++parentIdx;

      if( mcTrack->gId == 7 || mcTrack->pId == 111 ){
         Double_t mcTrackPT = mcTrack->momentum.Perp();

         if( mcTrackPT > mMinPT && mcTrackPT < mMaxPT ){
            Double_t eta = mcTrack->momentum.Eta();

            if( eta > mEtaLower && eta < mEtaHigher )
               genPool.push_back( mcTrack );
         };
      };
   };

   // iterate over rec pairs, and remove those not passing cuts
   std::list< EEmc2ParticleCandidate_t >::iterator recPairIter, recPairIter2;
   for( recPairIter = mRecPairs.begin(); recPairIter != mRecPairs.end(); ++recPairIter ){

      Double_t pT = recPairIter->momentum.Perp();
      if( pT > mMinPT && pT < mMaxPT ){
         Double_t eta = recPairIter->momentum.Eta();

         if( recPairIter->M < 0.6 ){

            EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx1 );
            EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( recPairIter->hitIdx2 );

            if( hit1 && hit2 && 
                hit1->eTow > mEthres && hit1->ePre1 < 0.04 && hit1->eta > mDetEtaLower && hit1->eta < mDetEtaHigher && 
                hit2->eTow > mEthres && hit2->ePre1 < 0.04 && hit2->eta > mDetEtaLower && hit2->eta < mDetEtaHigher ){

               EEmcSmdCluster_t *clus1u = (EEmcSmdCluster_t*)mClusArr->At( hit1->uClusIdx );
               EEmcSmdCluster_t *clus1v = (EEmcSmdCluster_t*)mClusArr->At( hit1->vClusIdx );
               EEmcSmdCluster_t *clus2u = (EEmcSmdCluster_t*)mClusArr->At( hit2->uClusIdx );
               EEmcSmdCluster_t *clus2v = (EEmcSmdCluster_t*)mClusArr->At( hit2->vClusIdx );

               if( (clus1u->energy + clus1v->energy ) / hit1->eTow > 0.006 && (clus2u->energy + clus2v->energy ) / hit2->eTow > 0.006 &&
                   eta > mEtaLower && eta < mEtaHigher ){

                  for( genPoolIter = genPool.begin(); genPoolIter != genPool.end(); ++genPoolIter )
                     hDeltaRper[mPartonicPTbin]->Fill( (*genPoolIter)->momentum.DeltaR( recPairIter->momentum ) );

               };
            };
         };
      };
   };

   // no errors
   return kTRUE;
};

void McPi0DeltaRSelector::Terminate(){

   Double_t totLumi = 0;

   // combine partonic pT bins
   for( Int_t a=0; a<4; ++a ){

      Double_t sigma = mTriedSigma[a] / mTried[a];
      Double_t invlumi = sigma / mTried[a];            // 1./lumi
      totLumi += 1./invlumi;

      hDeltaRper[a]->Scale( invlumi );
      hDeltaR->Add( hDeltaRper[a] );
   };

   hDeltaR->Scale( totLumi );
};

ClassImp(McPi0DeltaRSelector);

/*
 * $Id: McPi0DeltaRSelector.cxx,v 1.2 2012/11/26 20:21:36 sgliske Exp $
 * $Log: McPi0DeltaRSelector.cxx,v $
 * Revision 1.2  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/09/21 22:31:56  sgliske
 * creation
 *
 */
