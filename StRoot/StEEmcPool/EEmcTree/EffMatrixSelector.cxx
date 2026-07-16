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

#include "StRoot/StEEmcPool/EEmcTreeContainers/TrigSet.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcParticleCandidate.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "Pi0Merger.h"

#include <map>
#include <set>
#include <vector>
#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "EffMatrixSelector.h"

// constants

const Char_t EffMatrixSelector::mPTbinLabels[11][50] = { "underflow",
                                                         "0-4 GeV",
                                                         "4-5 GeV",
                                                         "5-6 GeV",
                                                         "6-7 GeV",
                                                         "7-8 GeV",
                                                         "8-9 GeV",
                                                         "9-10 GeV",
                                                         "10-12 GeV",
                                                         "12-16 GeV",
                                                         "no match" };

// Constructor: initialize all the pointers to zero.
EffMatrixSelector::EffMatrixSelector( TTree *) :
   TriggerUser(), Pi0user(), mMcPBranch(0),
   mMcPArr(0), mAssocThres( 0.04 ), mMassPeakLower( 0.1 ), mMassPeakUpper( 0.2 ), mEscale( 0.97 ) {

   requireBxingCut(0);

   // nothing else to do
};

EffMatrixSelector::~EffMatrixSelector(){
   //
};

// Initialize
void EffMatrixSelector::Init( TTree* tree1 ){
   //cout << "EffMatrixSelector::Init( TTree* tree1 )" << endl;

   mChain = dynamic_cast< TChain* >( tree1 );

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initilize the trigger portion
   initTriggers( tree1 );

   // init pi0 part
   initPi0s( tree1, fOption );

   TTree* treeMC = tree1->GetFriend("McTree");
   assert( treeMC );

   treeMC->LoadTree(0);
   treeMC->SetBranchAddress("ancestorParticleArr", &mMcPArr,    &mMcPBranch );

   assert( mMcPBranch );

   // construct the histograms
   hEffMatrix = new TH2D( "hEffMatrix", ";Rec;Gen", nBinsPT+1, 0.5, nBinsPT+1.5, nBinsPT, 0.5, nBinsPT+0.5 );
   hEffMatrix->Sumw2();
   fOutput->Add( hEffMatrix );

   for( Int_t a=0; a<4; ++a ){
      Char_t name[20] = "hEffMatrix_a";
      name[11] += a;

      hEffMatrixPer[a] = new TH2D( name, ";Rec;Gen", nBinsPT+1, 0.5, nBinsPT+1.5, nBinsPT, 0.5, nBinsPT+0.5 );
      hEffMatrixPer[a]->SetDirectory(0);
      hEffMatrixPer[a]->Sumw2();

      // not: per partonic pT bins are not added to fOutput--only
      // temporary storage
   };

   for( Int_t i=1; i<=nBinsPT; ++i ){
      hEffMatrix->GetXaxis()->SetBinLabel( i, mPTbinLabels[i] );
      hEffMatrix->GetYaxis()->SetBinLabel( i, mPTbinLabels[i] );
   };
   
   hEffMatrix->GetXaxis()->SetBinLabel( nBinsPT+1, mPTbinLabels[nBinsPT+1] );

   mTried[0] = mTried[1] = mTried[2] = mTried[3] = 0;
   mTriedSigma[0] = mTriedSigma[1] = mTriedSigma[2] = mTriedSigma[3] = 0;
   mPartonicPTbin = 1;

   //cout << "-----> COMPLETED EffMatrixSelector::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t EffMatrixSelector::Process(Long64_t entry) {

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

   // check trigger and jump out now (with no error) if it fails.
   // OK, since trigger efficiency dealt with elsewhere
   if( !eventPassesTrigger( entry ) )
      return kTRUE;

   // get the pi0s
   assert( getPi0s( entry ) == 0 );

   // note: if the vertex cut is the same as in the MC filter, than
   // the effect of that cut is already include in the trigger
   // efficiency.  Only need to account for cuts smaller than those.

   // for now, ignore the case of different vertex Z cuts, and bail out now if not within cuts
   assert( TMath::Abs( mVertZlow + 120 ) < 0.001 );
   assert( TMath::Abs( mVertZhigh - 120 ) < 0.001 );
   
   if( !mPassedVertexCut )
      return kTRUE;

   // load gen info
   assert( mMcPBranch );

   mMcPBranch->GetEntry( entry );

   // containers
   std::vector< EEmc2ParticleCandidate_t* > recPool;
   std::vector< EEmc2ParticleCandidate_t* >::iterator recPoolIter;
   std::vector< McParticle_t* > genPool;
   std::vector< McParticle_t* >::iterator genPoolIter;
   std::map< EEmc2ParticleCandidate_t*, std::set< McParticle_t* > > genForRec;
   std::map< McParticle_t*, std::set< EEmc2ParticleCandidate_t* > > recForGen;
   std::map< EEmc2ParticleCandidate_t*, std::set< McParticle_t* > >::iterator genForRecIter;
   std::map< McParticle_t*, std::set< EEmc2ParticleCandidate_t* > >::iterator recForGenIter;
   std::set< McParticle_t* >::iterator genSetIter;

   genPool.reserve( 10 );
   recPool.reserve( 10 );

   // iterate over gen pairs and fill pool with those passing cuts
   TIter mcIter( mMcPArr );
   McParticle_t* mcTrack = 0;
   Int_t parentIdx = -1;
   while( ( mcTrack = (McParticle_t*)mcIter.Next() ) ){
      ++parentIdx;

      if( ( mcTrack->gId == 7 || mcTrack->pId == 111 ) && mcTrack->momentum.Perp() < mPTbins[nBinsPT] ){
         // found a pi0 within the pT range

         // grab the eta
         Float_t genEta = mcTrack->momentum.Eta();

         // Fill if passes eta cut.  Note, no other cuts are
         // considered "theory cuts", i.e. are only reconstruction
         // cuts (for which a correction is applied)
         if( genEta > mEtaLower && genEta < mEtaHigher )
            genPool.push_back( mcTrack );
      };
   };

   // iterate over rec pairs, and add those passing cuts to the pool
   std::list< EEmc2ParticleCandidate_t >::iterator recPairIter, recPairIter2;
   for( recPairIter = mRecPairs.begin(); recPairIter != mRecPairs.end(); ++recPairIter ){
      if( mEscale ){
         recPairIter->PT *= mEscale;
         recPairIter->momentum *= mEscale;
         recPairIter->M  *= mEscale;
         recPairIter->E  *= mEscale;
      };

      Double_t pT = recPairIter->momentum.Perp();
      if( pT > 0 && pT < mPTbins[nBinsPT] && recPairIter->M < mMassPeakUpper && recPairIter->M > mMassPeakLower )
         recPool.push_back( &(*recPairIter) );
   };

   // now have pools of rec and gen, need to look for matches

   // make sure the set is initialized and cleared
   for( recPoolIter = recPool.begin(); recPoolIter != recPool.end(); ++recPoolIter )
      genForRec[ *recPoolIter ].clear();

   for( genPoolIter = genPool.begin(); genPoolIter != genPool.end(); ++genPoolIter ){

      // make sure the set is initialized and cleared
      recForGen[ *genPoolIter ].clear();

      for( recPoolIter = recPool.begin(); recPoolIter != recPool.end(); ++recPoolIter ){
         if( (*genPoolIter)->momentum.DeltaR( (*recPoolIter)->momentum ) < mAssocThres ){
            recForGen[ *genPoolIter ].insert( *recPoolIter );
            genForRec[ *recPoolIter ].insert( *genPoolIter );
         };
      };
   };

   // if any rec matched multiple gen, only keep the best match
   for( genForRecIter = genForRec.begin(); genForRecIter != genForRec.end(); ++genForRecIter ){
      EEmc2ParticleCandidate_t* rec = genForRecIter->first;
      std::set< McParticle_t* >& genSet = genForRecIter->second;

      if( genSet.size() > 1 ){
         // find the best gen
         McParticle_t *bestGen = 0;
         Double_t bestDeltaPT = 10e10;

         for( genSetIter = genSet.begin(); genSetIter != genSet.end(); ++genSetIter ){
            Double_t newDeltaPT = TMath::Abs( rec->PT - (*genSetIter)->momentum.Perp() );

            if( newDeltaPT < bestDeltaPT ){
               bestDeltaPT = newDeltaPT;
               bestGen = *genSetIter;
            };

            // remove this rec from the set for this gen
            recForGen[ *genSetIter ].erase( rec );
         };

         // clear the set
         genSet.clear();

         // reset the best match
         genSet.insert( bestGen );
         recForGen[ bestGen ].insert( rec );
      };
   };

   // now many have many rec per gen, but no more than one gen per rec.

   // fill the matrix for all gen and those matching rec

   for( recForGenIter = recForGen.begin(); recForGenIter != recForGen.end(); ++recForGenIter ){
      McParticle_t* gen = recForGenIter->first;
      std::set< EEmc2ParticleCandidate_t* >& recSet = recForGenIter->second;
      std::set< EEmc2ParticleCandidate_t* >::iterator recSetIter;


      Int_t genPTbin = getPTbin( gen->momentum.Perp() );

      if( recSet.empty() )
         hEffMatrixPer[mPartonicPTbin]->Fill( nBinsPT+1, genPTbin, 1.0 );
      else
         for( recSetIter = recSet.begin(); recSetIter != recSet.end(); ++recSetIter )
            hEffMatrixPer[mPartonicPTbin]->Fill( getPTbin( (*recSetIter)->PT ), genPTbin, 1./recSet.size() );
   };

   // do not fill the matrix for unmatched rec: these are background
   // and background is assumed to be subtracted in another manner.

   // no errors
   return kTRUE;
};

Int_t EffMatrixSelector::getPTbin( Double_t pT ) const {
   Int_t pTbin = 1;
   while( pTbin <= nBinsPT && mPTbins[pTbin] < pT )
      ++pTbin;

   if( pTbin == nBinsPT+1 )
      cout << "pT is " << pT << endl;

   return pTbin;
};

void EffMatrixSelector::Terminate(){

   // combine partonic pT bins
   for( Int_t a=0; a<4; ++a ){

      Double_t sigma = mTriedSigma[a] / mTried[a];
      Double_t invlumi = sigma / mTried[a];            // 1./lumi

      hEffMatrixPer[a]->Scale( invlumi );

      hEffMatrix->Add( hEffMatrixPer[a] );
   };
};

ClassImp(EffMatrixSelector);

/*
 * $Id: EffMatrixSelector.cxx,v 1.15 2012/11/26 20:21:35 sgliske Exp $
 * $Log: EffMatrixSelector.cxx,v $
 * Revision 1.15  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.14  2012/10/17 18:06:44  sgliske
 * now using Pi0user class
 *
 * Revision 1.13  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.12  2012/10/02 22:23:32  sgliske
 * update
 *
 * Revision 1.11  2012/09/21 22:32:14  sgliske
 * update
 *
 * Revision 1.10  2012/09/06 17:09:06  sgliske
 * bug fix
 *
 * Revision 1.9  2012/09/06 15:36:55  sgliske
 * Major update:
 * - new lumi/cross section weighting across pT bins
 * - includes trigger cuts
 * - updated other cuts
 * - includes BBC time bin cuts
 * - scale factor from fitting routine
 * - option to set peak range
 *
 * Revision 1.8  2012/08/10 22:23:56  sgliske
 * updates
 *
 * Revision 1.7  2012/08/09 19:06:38  sgliske
 * added uncertainty calculation
 *
 * Revision 1.6  2012/08/07 04:31:43  sgliske
 * update
 *
 * Revision 1.4  2012/08/02 20:32:34  sgliske
 * upates
 *
 * Revision 1.3  2012/08/02 14:16:57  sgliske
 * update
 *
 * Revision 1.2  2012/08/01 22:14:24  sgliske
 * update
 *
 * Revision 1.1  2012/08/01 21:34:13  sgliske
 * creation
 *
 *
 * 
 */
