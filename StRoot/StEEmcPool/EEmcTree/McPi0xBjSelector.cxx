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

#include "Pi0TypeSolver.h"
#include "Pi0Merger.h"

#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "McPi0xBjSelector.h"

// constants

// Constructor: initialize all the pointers to zero.
McPi0xBjSelector::McPi0xBjSelector( TTree *) :
   TriggerUser(), Pi0user(), mMcPBranch(0), mX1Branch(0), mX2Branch(0), mMcPArr(0),
   mX1(0), mX2(0), mPTres(1), mRthresT(0.04), mTypeSolver(0) {

   requireBxingCut(0);

   // nothing else to do
};

McPi0xBjSelector::~McPi0xBjSelector(){
   if( mTypeSolver )
      delete mTypeSolver;
};

// Initialize
void McPi0xBjSelector::Init( TTree* tree1 ){
   //cout << "McPi0xBjSelector::Init( TTree* tree1 )" << endl;

   mChain = dynamic_cast< TChain* >( tree1 );

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initialize triggers
   initTriggers( tree1 );

   // initialize pi0s
   initPi0s( tree1, fOption );

   // get the friends

   TTree* treeMC = tree1->GetFriend("McTree");
   assert( treeMC );

   treeMC->LoadTree(0);
   treeMC->SetBranchAddress("ancestorParticleArr", &mMcPArr,    &mMcPBranch );
   treeMC->SetBranchAddress("xBj1",                &mX1,        &mX1Branch );
   treeMC->SetBranchAddress("xBj2",                &mX2,        &mX2Branch );

   assert( mMcPBranch );
   assert( mX1Branch );
   assert( mX2Branch );

   // construct type solver
   mTypeSolver = new Pi0TypeSolver( mRthresT, mPTres );

   // construct the histograms

   hX1pTeta    = new TH3D( "hX1pTeta", ";x_{1};p_{T} [GeV];#eta", 50, 0, 1, (mPThigher-mPTlower)/0.25, mPTlower, mPThigher, (mEtaHigher - mEtaLower)/0.05, mEtaLower, mEtaHigher );
   hX2pTeta    = (TH3D*)hX1pTeta->Clone("hX2pTeta");
   hX2pTeta->GetXaxis()->SetTitle("x_{2}");

   hX1pTetaLog = new TH3D( "hX1pTetaLog", ";log_{10}(x_{1});p_{T} [GeV];#eta", 100, -3, 0, (mPThigher-mPTlower)/0.25, mPTlower, mPThigher, (mEtaHigher - mEtaLower)/0.05, mEtaLower, mEtaHigher );
   hX2pTetaLog = new TH3D( "hX2pTetaLog", ";log_{10}(x_{2});p_{T} [GeV];#eta", 100, -3, 0, (mPThigher-mPTlower)/0.25, mPTlower, mPThigher, (mEtaHigher - mEtaLower)/0.05, mEtaLower, mEtaHigher );

   fOutput->Add( hX1pTeta );
   fOutput->Add( hX2pTeta );
   fOutput->Add( hX1pTetaLog );
   fOutput->Add( hX2pTetaLog );

   hX1pTeta->Sumw2();
   hX2pTeta->Sumw2();
   hX1pTetaLog->Sumw2();
   hX2pTetaLog->Sumw2();

   // partonic pT bins
   Char_t c[2] = "A";
   for( Int_t j=0; j<4; ++j, ++c[0] ){
      hX1pTetaPer[j]    = (TH3D*)hX1pTeta->Clone(    (std::string("hX1pTeta_")+c).data() );
      hX2pTetaPer[j]    = (TH3D*)hX2pTeta->Clone(    (std::string("hX2pTeta_")+c).data() );
      hX1pTetaLogPer[j] = (TH3D*)hX1pTetaLog->Clone( (std::string("hX1pTetaLog_")+c).data() );
      hX2pTetaLogPer[j] = (TH3D*)hX2pTetaLog->Clone( (std::string("hX2pTetaLog_")+c).data() );

      // note: not adding them to fOutput, as are temporary holding histograms
   };

   mTried[0] = mTried[1] = mTried[2] = mTried[3] = 0;
   mTriedSigma[0] = mTriedSigma[1] = mTriedSigma[2] = mTriedSigma[3] = 0;
   mPartonicPTbin = 1;

   //cout << "-----> COMPLETED McPi0xBjSelector::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t McPi0xBjSelector::Process(Long64_t entry) {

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

   //cout << "processing entry " << entry << endl;

   // check the triggers first
   if( !eventPassesTrigger( entry ) )
      return kTRUE;   // just bail out now if didn't pass the trigger

   // get the pi0s
   assert( getPi0s( entry ) == 0 );

   if( !mPairVec.empty() ){
      assert( mMcPBranch );
      assert( mX1Branch );
      assert( mX2Branch );

      // load entry from the branches
      mMcPBranch->GetEntry( entry );
      mX1Branch->GetEntry( entry );
      mX2Branch->GetEntry( entry );

      // determine the types
      mTypeSolver->solve( mMcPArr, mRecPairs );

      // iterate over rec pairs, and fill histograms
      std::vector< std::pair< const EEmc2ParticleCandidate_t*, Int_t > >::const_iterator pairVecIter;

      for( pairVecIter = mPairVec.begin(); pairVecIter != mPairVec.end(); ++pairVecIter ){
         const EEmc2ParticleCandidate_t* recPair = pairVecIter->first;
         Int_t thisPairType = mTypeSolver->getType( recPair );

         Double_t M = recPair->M;
         Double_t pT = recPair->momentum.Perp();
         Double_t eta = recPair->momentum.Eta();

         if( M > 0.1 && M < 0.2 && ( thisPairType == PI0_GOOD_PT || thisPairType == PI0_BAD_PT || thisPairType == PI0_1_TO_M || thisPairType == PI0_M_TO_A ) ){
            hX1pTetaPer[mPartonicPTbin]->Fill( mX1, pT, eta );
            hX2pTetaPer[mPartonicPTbin]->Fill( mX2, pT, eta );
            hX1pTetaLogPer[mPartonicPTbin]->Fill( log(mX1)/log(10), pT, eta );
            hX2pTetaLogPer[mPartonicPTbin]->Fill( log(mX2)/log(10), pT, eta );
         };
      };
   };

   // no errors
   return kTRUE;
};

void McPi0xBjSelector::Terminate(){

   // combine partonic pT bins
   for( Int_t a=0; a<4; ++a ){

      Double_t sigma = mTriedSigma[a] / mTried[a];
      Double_t invlumi = sigma / mTried[a];            // 1./lumi

      hX1pTetaPer[a]->Scale( invlumi );
      hX2pTetaPer[a]->Scale( invlumi );
      hX1pTetaLogPer[a]->Scale( invlumi );
      hX2pTetaLogPer[a]->Scale( invlumi );

      hX1pTeta->Add( hX1pTetaPer[a] );
      hX2pTeta->Add( hX2pTetaPer[a] );
      hX1pTetaLog->Add( hX1pTetaLogPer[a] );
      hX2pTetaLog->Add( hX2pTetaLogPer[a] );
   };
};

ClassImp(McPi0xBjSelector);

/*
 * $Id: McPi0xBjSelector.cxx,v 1.3 2013/03/28 19:09:03 sgliske Exp $
 * $Log: McPi0xBjSelector.cxx,v $
 * Revision 1.3  2013/03/28 19:09:03  sgliske
 * added log plot for x1
 *
 * Revision 1.2  2013/03/22 21:11:07  sgliske
 * creation
 *
 * Revision 1.1  2013/03/19 19:38:09  sgliske
 * creation
 *
 * 
 */
