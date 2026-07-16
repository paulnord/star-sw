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
#include <TClonesArray.h>
#include <TList.h>
#include <assert.h>

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"

#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "TrigEffSelector.h"

// constants

const Int_t TrigEffSelector::nBinsPT = 9;
const Double_t TrigEffSelector::mPTbins[] = { 0, 4, 5, 6, 7, 8, 9, 10, 12, 16 };

const Int_t TrigEffSelector::nBinsEta = 4;
const Double_t TrigEffSelector::mEtaBins[] = { 0.8, 1.25, 1.40, 1.55, 2.0 };

// Constructor: initialize all the pointers to zero.
TrigEffSelector::TrigEffSelector( TTree *) :
   TriggerUser(), mMcPBranch(0), mMcPArr(0),
   hLumi(0), hSigma(0), hTrials(0) {

   for( Int_t i=0; i<2; ++i )
      for( Int_t a=0; a<5; ++a )
         hTrigY[i][a] = hTrigYrelErr[i][a] = 0;

   // nothing else to do
};

TrigEffSelector::~TrigEffSelector(){

};

// Initialize
void TrigEffSelector::Init( TTree* tree1 ){
   //cout << "TrigEffSelector::Init( TTree* tree1 )" << endl;

   mChain = dynamic_cast< TChain* >( tree1 );

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   //tree1->ls();

   // initialize triggers
   initTriggers( tree1 );

   TTree* treeMC = tree1->GetFriend("McTree");
   assert( treeMC );

   treeMC->LoadTree(0);
   treeMC->SetBranchAddress("ancestorParticleArr", &mMcPArr,    &mMcPBranch );

   assert( mMcPBranch );

   // construct the histograms and initalize the arrays

   mPartonicPTbin = 1;

   Char_t yNames[5][50] = { "hTrig0Y", "hTrig0Yper0", "hTrig0Yper1", "hTrig0Yper2", "hTrig0Yper3" };
   Char_t eNames[5][50] = { "hTrig0YrelErr", "hTrig0YperErr0", "hTrig0YperErr1", "hTrig0YperErr2", "hTrig0YperErr3" };

   const Double_t partonicPTbins[] = { 4, 6, 9, 15, 35 };

   hTrials = new TH1D( "hTrials", ";Partonic p_{T} [GeV];Number Of Trials", 4, partonicPTbins );
   fOutput->Add( hTrials );

   hSigma = new TH1D( "hSigma", ";Partonic p_{T} [GeV];Pythia #sigma [mb]", 4, partonicPTbins );
   fOutput->Add( hSigma );

   hLumi = new TH1D( "hLumi", ";Partonic p_{T} [GeV];Eff. Lumi. [mb^{-1}]", 4, partonicPTbins );
   fOutput->Add( hLumi );

   for( Int_t a=0; a<5; ++a ){
      for( Int_t i=0; i<2; ++i ){
         ++yNames[a][5];
         hTrigY[i][a] = new TH2D( yNames[a], "", nBinsPT, mPTbins, nBinsEta, mEtaBins );
         hTrigY[i][a]->Sumw2();
         fOutput->Add( hTrigY[i][a] );

         ++eNames[a][5];
         hTrigYrelErr[i][a] = new TH2D( eNames[a], "", nBinsPT, mPTbins, nBinsEta, mEtaBins );
         fOutput->Add( hTrigYrelErr[i][a] );
      };

      mTrials[a] = 0;
      mTrialSigma[a] = 0;
   };

   //cout << "-----> COMPLETED TrigEffSelector::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t TrigEffSelector::Process(Long64_t entry) {

   if( entry == 0 ){
      //cout << "Now on filename " << mChain->GetFile()->GetName() << endl;

      std::string filename( mChain->GetFile()->GetName() );

      const std::pair< Int_t, Double_t >& thisPair = mFileLumiMap[ filename ];

      // determine which pT bin
      mPartonicPTbin = 1;
      if( filename.find("rcf10060") != std::string::npos )
         mPartonicPTbin = 1;
      else if( filename.find("rcf10061") != std::string::npos )
         mPartonicPTbin = 2;
      else if( filename.find("rcf10062") != std::string::npos )
         mPartonicPTbin = 3;
      else if( filename.find("rcf10063") != std::string::npos )
         mPartonicPTbin = 4;
      else if ( filename.find("run10060") != std::string::npos )
         mPartonicPTbin = 1;
      else if( filename.find("run10061") != std::string::npos )
         mPartonicPTbin = 2;
      else if( filename.find("run10062") != std::string::npos )
         mPartonicPTbin = 3;
      else if( filename.find("run10063") != std::string::npos )
         mPartonicPTbin = 4;
      else
         assert( 1==2 ); // bad file name

      const Int_t& trials = thisPair.first;
      const Double_t& sigma = thisPair.second;

      mTrials[mPartonicPTbin] += trials;
      mTrialSigma[mPartonicPTbin] += trials*sigma;
   };

   // load entry from the branch
   assert( mMcPBranch );
   mMcPBranch->GetEntry( entry );

   // loop over generated tracks
   TIter mcIter( mMcPArr );
   McParticle_t *mcTrack = 0;
   while( ( mcTrack = (McParticle_t*)mcIter.Next() ) ){

      // look for pi0s
      if( mcTrack->gId == 7 || mcTrack->pId == 111 ){

         // grab the pT and eta
         Double_t genPT = mcTrack->momentum.Perp();
         Double_t genEta = mcTrack->momentum.Eta();

         hTrigY[0][mPartonicPTbin]->Fill( genPT, genEta );

         if( eventPassesTrigger( entry ) )
            hTrigY[1][mPartonicPTbin]->Fill( genPT, genEta );

      };
   };

   // no errors
   return kTRUE;
};

// combine partonic pT bins and compute the efficiency
void TrigEffSelector::Terminate(){

   // combine partonic pT bins
   for( Int_t i=0; i<2; ++i ){
      for( Int_t a=1; a<5; ++a ){
         cout << a << ' ' << mTrialSigma[a]/mTrials[a] << ' ' << mTrials[a];

         for( Int_t bin=1; bin<=9; ++bin )
            cout << ' ' << hTrigY[i][a]->GetBinContent(bin);
         cout << endl;

         Double_t sigma = mTrialSigma[a] / mTrials[a];
         Double_t lumi = mTrials[a] / sigma;

         hTrials->SetBinContent( a, mTrials[a] );
         hLumi->SetBinContent( a, lumi );
         hSigma->SetBinContent( a, sigma );

         hTrigY[i][a]->Scale( 1./lumi );
         hTrigY[i][0]->Add( hTrigY[i][a] );
      };

      // compute relative/absolute uncertainties
      for( Int_t a=0; a<5; ++a ){
         for( Int_t j=1; j<=nBinsPT; ++j ){
            Double_t val = hTrigY[i][a]->GetBinContent(j);
            Double_t err = hTrigY[i][a]->GetBinError(j);
            Double_t relErr = 0;

            if( val )
               relErr = err/val;

            // set to relative error if a == 0, absolute error otherwise
            hTrigYrelErr[i][a]->SetBinContent( j, (a ? err : relErr) );
         };
      };
   };

   // compute 1D and 2D efficiencies
   TH1* hTrigEff2D = (TH1*)hTrigY[1][0]->Clone("hTrigEff2D");
   hTrigEff2D->Divide( hTrigY[0][0] );
   fOutput->Add( hTrigEff2D );

   TH1* hTrigEff_eta0 = (TH1*)hTrigY[0][0]->ProjectionY("hTrigEff_eta0",2,9);
   TH1* hTrigEff_eta = (TH1*)hTrigY[1][0]->ProjectionY("hTrigEff_eta",2,9);
   hTrigEff_eta->Divide( hTrigEff_eta0 );
   fOutput->Add( hTrigEff_eta );

   TH1* hTrigEff_pT0 = (TH1*)hTrigY[0][0]->ProjectionX("hTrigEff_pT0",1,4);
   TH1* hTrigEff_pT = (TH1*)hTrigY[1][0]->ProjectionX("hTrigEff_pT",1,4);
   hTrigEff_pT->Divide( hTrigEff_pT0 );
   fOutput->Add( hTrigEff_pT );

};

ClassImp(TrigEffSelector);

/*
 * $Id: TrigEffSelector.cxx,v 1.2 2013/01/31 23:12:09 sgliske Exp $
 * $Log: TrigEffSelector.cxx,v $
 * Revision 1.2  2013/01/31 23:12:09  sgliske
 * fixed bug in Projection: if no bin range, then overflow bins are (mistakenly) used
 *
 * Revision 1.1  2012/12/10 17:40:56  sgliske
 * Replaced McPi0YSelector with TrigEffSelector
 *
 *
 */
