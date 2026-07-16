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

#include "McPi0TemplateSelector.h"

// constants

// Constructor: initialize all the pointers to zero.
McPi0TemplateSelector::McPi0TemplateSelector( TTree *) :
   TriggerUser(), Pi0user(), mMcPBranch(0), mMcPArr(0),
   mPTres(1), mRthresT(0.04), mTypeSolver(0) {

   requireBxingCut(0);

   // nothing else to do
};

McPi0TemplateSelector::~McPi0TemplateSelector(){
   if( mTypeSolver )
      delete mTypeSolver;
};

// Initialize
void McPi0TemplateSelector::Init( TTree* tree1 ){
   //cout << "McPi0TemplateSelector::Init( TTree* tree1 )" << endl;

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
   assert( mMcPBranch );

   // construct type solver
   mTypeSolver = new Pi0TypeSolver( mRthresT, mPTres );

   // construct the histograms

   for( Int_t i=0; i<NUM_PAIR_TYPES; ++i ){
      Char_t c[2] = "a";
      c[0] += i;

      hM[i] = new TH2D( (std::string("hM_")+c).data(), (std::string("M_{#gamma#gamma} vs. P_{T} (") + c + ");M_{#gamma#gamma} [GeV];P_{T} Bin Number]").data(),
                        120, 0, 0.6, nBinsPT, 0, nBinsPT );
      hE[i] = new TH2D( (std::string("hE_")+c).data(), (std::string("E_{#gamma#gamma} vs. P_{T} (") + c + ");E_{#gamma#gamma} [GeV];P_{T} Bin Number]").data(),
                        100, 2, 42, nBinsPT, 0, nBinsPT );
      hZ[i] = new TH2D( (std::string("hZ_")+c).data(), (std::string("Z_{#gamma#gamma} vs. P_{T} (") + c + ");Z_{#gamma#gamma};P_{T} Bin Number]").data(),
                        100, 0, 1.0, nBinsPT, 0, nBinsPT );
      hEta[i] = new TH2D( (std::string("hEta_")+c).data(), (std::string("#eta vs. P_{T} (") + c + ");#eta;P_{T} Bin Number]").data(),
                        100, 0.5, 2.5, nBinsPT, 0, nBinsPT );
      hVertZ[i] = new TH2D( (std::string("hVZ_")+c).data(), (std::string("Vert Z vs. P_{T} (") + c + ");Z [cm];P_{T} Bin Number]").data(),
                        100, mVertZlow, mVertZhigh, nBinsPT, 0, nBinsPT );

      Double_t halfPi = TMath::Pi() * 0.5;

      hMpTeta[i]     = new TH3D( (std::string("hMpTeta_") + c).data(),     "Counts per bin;M_{#gamma#gamma} [GeV];P_{T} Bin;#eta bin",    120, 0, 0.6, nBinsPT,0,nBinsPT, 100, 0.5, 2.5 );
      hMpTphiS[0][i] = new TH3D( (std::string("hMpTphiS_h0_") + c).data(), "Counts, h0;M_{#gamma#gamma} [GeV];P_{T} bin;#phi_{S} [rad.]", 120, 0, 0.6, nBinsPT,0,nBinsPT, 6, -halfPi, halfPi );
      hMpTphiS[1][i] = new TH3D( (std::string("hMpTphiS_h1_") + c).data(), "Counts, h1;M_{#gamma#gamma} [GeV];P_{T} bin;#phi_{S} [rad.]", 120, 0, 0.6, nBinsPT,0,nBinsPT, 6, -halfPi, halfPi );
      hMxFphiS[0][i] = new TH3D( (std::string("hMxFphiS_h0_") + c).data(), "Counts, h0;M_{#gamma#gamma} [GeV];x_{F} bin;#phi_{S} [rad.]", 120, 0, 0.6, nBinsXF,0,nBinsXF, 6, -halfPi, halfPi );
      hMxFphiS[1][i] = new TH3D( (std::string("hMxFphiS_h1_") + c).data(), "Counts, h1;M_{#gamma#gamma} [GeV];x_{F} bin;#phi_{S} [rad.]", 120, 0, 0.6, nBinsXF,0,nBinsXF, 6, -halfPi, halfPi );

      fOutput->Add( hM[i] );
      fOutput->Add( hE[i] );
      fOutput->Add( hZ[i] );
      fOutput->Add( hEta[i] );
      fOutput->Add( hVertZ[i] );

      fOutput->Add( hMpTeta[i] );
      fOutput->Add( hMpTphiS[0][i] );
      fOutput->Add( hMpTphiS[1][i] );
      fOutput->Add( hMxFphiS[0][i] );
      fOutput->Add( hMxFphiS[1][i] );

      hM[i]->Sumw2();
      hE[i]->Sumw2();
      hZ[i]->Sumw2();
      hEta[i]->Sumw2();
      hVertZ[i]->Sumw2();

      hMpTeta[i]->Sumw2();
      hMpTphiS[0][i]->Sumw2();
      hMpTphiS[1][i]->Sumw2();
      hMxFphiS[0][i]->Sumw2();
      hMxFphiS[1][i]->Sumw2();

      // partonic pT bins
      Char_t c2[2] = "A";
      for( Int_t j=0; j<4; ++j, ++c2[0] ){
         hMper[j][i] = (TH2D*)hM[i]->Clone( (std::string("hM_")+c+"_ppT_"+c2).data() );
         hEper[j][i] = (TH2D*)hE[i]->Clone( (std::string("hE_")+c+"_ppT_"+c2).data() );
         hZper[j][i] = (TH2D*)hZ[i]->Clone( (std::string("hZ_")+c+"_ppT_"+c2).data() );
         hEtaPer[j][i] = (TH2D*)hEta[i]->Clone( (std::string("hEta_")+c+"_ppT_"+c2).data() );
         hVertZper[j][i] = (TH2D*)hVertZ[i]->Clone( (std::string("hVertZ_")+c+"_ppT_"+c2).data() );

         hMpTetaPer[j][i]     = (TH3D*)hMpTeta[i]->Clone(     (std::string("hMpTeta_")+c+"_ppT_"+c2).data() );
         hMpTphiSper[j][0][i] = (TH3D*)hMpTphiS[0][i]->Clone( (std::string("hMpTphiS_h0_")+c+"_ppT_"+c2).data() );
         hMpTphiSper[j][1][i] = (TH3D*)hMpTphiS[1][i]->Clone( (std::string("hMpTphiS_h1_")+c+"_ppT_"+c2).data() );
         hMxFphiSper[j][0][i] = (TH3D*)hMxFphiS[0][i]->Clone( (std::string("hMxFphiS_h0_")+c+"_ppT_"+c2).data() );
         hMxFphiSper[j][1][i] = (TH3D*)hMxFphiS[1][i]->Clone( (std::string("hMxFphiS_h1_")+c+"_ppT_"+c2).data() );

         hMper[j][i]->Sumw2();
         hEper[j][i]->Sumw2();
         hZper[j][i]->Sumw2();
         hEtaPer[j][i]->Sumw2();
         hVertZper[j][i]->Sumw2();

         hMpTetaPer[j][i]->Sumw2();
         hMpTphiSper[j][0][i]->Sumw2();
         hMpTphiSper[j][1][i]->Sumw2();
         hMxFphiSper[j][0][i]->Sumw2();
         hMxFphiSper[j][1][i]->Sumw2();

         // note: not adding them to fOutput, as are temporary holding histograms
      };
   };

   mTried[0] = mTried[1] = mTried[2] = mTried[3] = 0;
   mTriedSigma[0] = mTriedSigma[1] = mTriedSigma[2] = mTriedSigma[3] = 0;
   mPartonicPTbin = 1;

   //cout << "-----> COMPLETED McPi0TemplateSelector::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t McPi0TemplateSelector::Process(Long64_t entry) {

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

      // load entry from the branches
      mMcPBranch->GetEntry( entry );

      // determine the types
      mTypeSolver->solve( mMcPArr, mRecPairs );

      // iterate over rec pairs, and fill histograms
      std::vector< std::pair< const EEmc2ParticleCandidate_t*, Int_t > >::const_iterator pairVecIter;

      for( pairVecIter = mPairVec.begin(); pairVecIter != mPairVec.end(); ++pairVecIter ){
         const EEmc2ParticleCandidate_t* recPair = pairVecIter->first;
         Int_t thisPairType = mTypeSolver->getType( recPair );

         Double_t mRootS = 200; // make this able to be set by the user at run time
         Double_t xF = recPair->momentum.Pz() * 2 / mRootS;

         Double_t M = recPair->M;
         Double_t eta = recPair->momentum.Eta();
         Double_t phi = recPair->momentum.Phi();
         Int_t pTBin = pairVecIter->second;

         Int_t xFBin = 0;
         while( xFBin <= nBinsXF && mXFbins[xFBin] < xF )
            ++xFBin;
         --xFBin;  // want 1st valid bin to be 0th bin

         // set range of phi to +/- Pi
         if (phi >  TMath::Pi()) phi -= 2*TMath::Pi();
         if (phi < -TMath::Pi()) phi += 2*TMath::Pi();

         Int_t hemi = 0;
         TVector3 spinVec; // spin vector
         if (phi>0&&phi<=TMath::Pi()) {
            spinVec.SetXYZ(0, 1, 0); // always calculate as "spin-up"
            hemi = 0;
         } else {
            spinVec.SetXYZ(0,-1,0);  // always calculate as "spin-down"
            hemi = 1;
         };

         // compute phi_S
         spinVec.RotateZ(-1*phi);
         Double_t phiS = spinVec.Phi();

         // set range of phiS to +/- Pi
         if (phiS >  TMath::Pi()) phiS -= 2*TMath::Pi();
         if (phiS < -TMath::Pi()) phiS += 2*TMath::Pi();


         hMper[mPartonicPTbin][thisPairType]->Fill( recPair->M, pTBin );
         hEper[mPartonicPTbin][thisPairType]->Fill( recPair->E, pTBin );
         hZper[mPartonicPTbin][thisPairType]->Fill( recPair->Z, pTBin );
         hVertZper[mPartonicPTbin][thisPairType]->Fill( mVertex->Z(), pTBin );
         hEtaPer[mPartonicPTbin][thisPairType]->Fill( recPair->momentum.Eta(), pTBin );

         hMpTetaPer[mPartonicPTbin][thisPairType]->Fill( M, pTBin, eta );
         hMpTphiSper[mPartonicPTbin][hemi][thisPairType]->Fill( M, pTBin, phiS );
         hMxFphiSper[mPartonicPTbin][hemi][thisPairType]->Fill( M, xFBin, phiS );
      };
   };

   // no errors
   return kTRUE;
};

void McPi0TemplateSelector::Terminate(){

   // combine partonic pT bins
   for( Int_t a=0; a<4; ++a ){

      Double_t sigma = mTriedSigma[a] / mTried[a];
      Double_t invlumi = sigma / mTried[a];            // 1./lumi

      for( Int_t i=0; i<NUM_PAIR_TYPES; ++i ){
         hMper[a][i]->Scale( invlumi );
         hEper[a][i]->Scale( invlumi );
         hZper[a][i]->Scale( invlumi );
         hEtaPer[a][i]->Scale( invlumi );
         hVertZper[a][i]->Scale( invlumi );

         hMpTetaPer[a][i]->Scale( invlumi );
         hMpTphiSper[a][0][i]->Scale( invlumi );
         hMpTphiSper[a][1][i]->Scale( invlumi );
         hMxFphiSper[a][0][i]->Scale( invlumi );
         hMxFphiSper[a][1][i]->Scale( invlumi );

         hM[i]->Add( hMper[a][i] );
         hE[i]->Add( hEper[a][i] );
         hZ[i]->Add( hZper[a][i] );
         hEta[i]->Add( hEtaPer[a][i] );
         hVertZ[i]->Add( hVertZper[a][i] );

         hMpTeta[i]->Add(     hMpTetaPer[a][i]     );
         hMpTphiS[0][i]->Add( hMpTphiSper[a][0][i] );
         hMpTphiS[1][i]->Add( hMpTphiSper[a][1][i] );
         hMxFphiS[0][i]->Add( hMxFphiSper[a][0][i] );
         hMxFphiS[1][i]->Add( hMxFphiSper[a][1][i] );
      };
   };
};

ClassImp(McPi0TemplateSelector);

/*
 * $Id: McPi0TemplateSelector.cxx,v 1.17 2012/12/04 22:34:23 sgliske Exp $
 * $Log: McPi0TemplateSelector.cxx,v $
 * Revision 1.17  2012/12/04 22:34:23  sgliske
 * updates
 *
 * Revision 1.16  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.15  2012/10/17 16:43:37  sgliske
 * now using Pi0user class
 *
 * Revision 1.14  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.13  2012/09/21 22:32:14  sgliske
 * update
 *
 * Revision 1.12  2012/09/19 19:58:46  sgliske
 * added parents: TriggerUser and L2MockUp
 *
 * Revision 1.11  2012/09/19 14:49:29  sgliske
 * update CVS before major revision
 *
 * Revision 1.10  2012/09/08 21:01:41  sgliske
 * updates
 *
 * Revision 1.9  2012/09/08 19:16:52  sgliske
 * general update
 *
 * Revision 1.8  2012/09/05 19:26:42  sgliske
 * added bXing cut for data and BBC time bin for MC
 *
 * Revision 1.7  2012/08/28 15:55:25  sgliske
 * finished implementing new method of combining runs
 *
 * Revision 1.6  2012/08/27 22:21:48  sgliske
 * working on implementing new method of combining runs
 *
 * Revision 1.5  2012/08/22 18:14:12  sgliske
 * Includes TrigTree and user set z-position cuts
 *
 * Revision 1.4  2012/08/17 22:13:19  sgliske
 * updates
 *
 * Revision 1.3  2012/08/10 22:23:56  sgliske
 * updates
 *
 * Revision 1.2  2012/08/01 21:34:22  sgliske
 * update
 *
 * Revision 1.1  2012/07/24 19:18:53  sgliske
 * update
 *
 *
 *
 * 
 */
