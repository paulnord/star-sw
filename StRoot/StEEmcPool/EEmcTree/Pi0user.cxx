/* 
 * Modified by Chris Noga, Jul 2024
 * 
 * Originally  S. Gliske, Oct 2012
 *
 * See header.
 *
 */

#include "Pi0user.h"

#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TSelector.h>
#include <TGraph.h>
#include <TClonesArray.h>
#include <TList.h>
#include <assert.h>

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcEnergy.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcParticleCandidate.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "StRoot/StEEmcPool/EEmcTreeContainers/StSpinInfo.h"

#include "Pi0Copier.h"

#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

// constants

const Double_t Pi0user::mPTbins[] = { 0, 4, 5, 6, 7, 8, 9, 10, 12, 16 };
const Double_t Pi0user::mXFbins[] = { 0.06, 0.13, 0.2, 0.27, 1. };


// Constructor: initialize all the pointers to zero.
Pi0user::Pi0user() :
   mSpinInfo(0),
   
   // Boolean Stuff
   mPassedVertexCut(0), mNeedToLoadEnergy(0), mKeepOnlyHighestPT(0), 
   mUseBbcVertex(0), mCutBadTowers(0), mBBread(1),
   
   // Vertex Stuff
   mVertZlow(-120), mVertZhigh(120), mVertex(0),
   
   // Branch Initialization
   mClusBranch(0), mHitBranch(0), mPi0Branch(0), mPhotonBranch(0), mVertexBranch(0),
   mBbcOnlineTimeDiffBranch(0), mSpinInfoBranch(0), mEnergyBranch(0),
   
   // Array Initialization
   mClusArr(0), mHitArr(0), mPi0Arr(0), mPhotonArr(0),
   
   // huh
   mEnergy(0), mBbcOnlineTimeDiff(0),
   
   // For Cuts
   // why are some of these values hardcoded?
   // FIXME check and see if removing these values takes away the cuts
   // they should be overridden by the values passed in by the constructor
   mRequireBxingCut(1), mMaxNumClus(0), mNearNumStrips(5), mFarNumStrips(12), mMassHigher(0),
   mMassLower(0), mRthresM(0.05), mEthres(0), mBbcTBinLower(6), mBbcTBinHigher(10),
   mPTlower(0), mPThigher( mPTbins[nBinsPT] ), mEtaLower(0.8), mEtaHigher(2.0),
   mDetEtaLower(1.11), mDetEtaHigher( 1.96 ), mLowerPhi(-1), mUpperPhi(100), mPre1thres(0.04),
   mClusSeedEthres(0), mIsolationThres(0), mSMDrelEthres(0.006)
{

};


Pi0user::~Pi0user(){
   // nothing to do
};

void Pi0user::initNTowers(TTree * tree1, const TString& fOption) {
   cout << "Loading energy branch to access nTowers. This will slow down the process a bit." << endl;
   
   tree1->SetBranchAddress("eemcEnergy", &mEnergy, &mEnergyBranch );   
   assert( mEnergyBranch );
}


// Initialize
void Pi0user::initPi0s( TTree* tree1, const TString& fOption ){
   //cout << "Pi0user::Init( TTree* tree1 )" << endl;

   mNeedToLoadEnergy = ( mIsolationThres > 0 || mClusSeedEthres > 0 || mCutBadTowers );

   TTree* tree3 = tree1->GetFriend("part3");
   assert( tree3 );

   TTree* tree2 = tree1->GetFriend("part2");
   assert( tree2 );

   if( mRequireBxingCut )
      tree1->SetBranchAddress("spinInfo",          &mSpinInfo,  &mSpinInfoBranch );
   if( mNeedToLoadEnergy ){
      tree1->SetBranchAddress("eemcEnergy",        &mEnergy,    &mEnergyBranch );
      cout << "Warning: loading energy branch" << endl;
         
   };

   tree1->SetBranchAddress("vertex",               &mVertex,    &mVertexBranch );
   tree1->SetBranchAddress("bbcOnlineTimeDiff",    &mBbcOnlineTimeDiff, &mBbcOnlineTimeDiffBranch );

   tree2->SetBranchAddress("eemcClusArr",          &mClusArr,   &mClusBranch );
   tree2->SetBranchAddress("eemcHitArr",           &mHitArr,    &mHitBranch );
   tree3->SetBranchAddress("pi0",                  &mPi0Arr,    &mPi0Branch );
   tree3->SetBranchAddress("photon",               &mPhotonArr, &mPhotonBranch );

   if( mNeedToLoadEnergy )
      assert( mEnergyBranch );
   if( mRequireBxingCut )
   assert( mSpinInfoBranch ); 
   assert( mVertexBranch );
   assert( mBbcOnlineTimeDiffBranch );
   assert( mClusBranch );
   assert( mHitBranch );
   assert( mPi0Branch );
   assert( mPhotonBranch );

   // Check for a manual override in runModifiedPi0Selector.C using 
   // something like selector->setEthres(-5.0);
   if (mEthres != 0) {
     cout << "mEthres has been manually set to " << mEthres << endl;
   } else {
      // if no manual override
      mEthres = 2.0;
      if( fOption == "IU" ){
	  mEthres = 1.5;
      }  else if( fOption.Contains("TSIU") ) {
	  mEthres = 2.0;                      // was at 2.0 TDSS changed to 3.0 to match KK
      }  else if( fOption.Contains("TS2M") ) {
	  mEthres = 2.0;
      }  else if( fOption.Contains("TSP") ) {
	  mEthres = 2.5;
      } else {
	  std::cerr << "invalid algorithm specification" << std::endl;
	  assert( 1==2 );
      };
   };
};

Int_t Pi0user::getPi0s( Long64_t entry ){

  //    cout << "Called Pi0User -- get pi0s" << endl;

   Bool_t loadedEnergy = 0;

   mPairVec.clear();

   assert( mVertexBranch );
   mVertexBranch->GetEntry( entry );
   mBbcOnlineTimeDiff = 0;
 
   // just jump out now (with no error) if vertex not in right
   // position.  Recall if no TPC vertex, then mVertex =
   // (-999,-999,-999)

   if( mUseBbcVertex && mVertex->Z() < -900 ){
      // check the BBC time bin
      assert( mBbcOnlineTimeDiffBranch );
      mBbcOnlineTimeDiffBranch->GetEntry( entry );

      if( (mBbcOnlineTimeDiff/32) < mBbcTBinLower || (mBbcOnlineTimeDiff/32) > mBbcTBinHigher )
         return 0;

   } else if( mVertex->Z() < mVertZlow || mVertex->Z() > mVertZhigh ){
      return 0;
   };

   mPassedVertexCut = 1;
   Int_t  Fill = 16662, BB1 = -10,  BB2 = -10,  BB3 = -10,  BB4 = -10, BB5 = -10,  BB6 = -10;

   if(mBBread == 1){
     cout << Fill <<"  "<< BB1 <<"  "<< BB2 <<"  "<< BB3 <<"  "<< BB4 <<"  "<<  BB5 <<"  "<< BB6 <<endl;
     mBBread = 0;
   }

   if( mRequireBxingCut ){
      // grab the spin info and throw out if in the abort gaps
      assert( mSpinInfoBranch );
      mSpinInfoBranch->GetEntry( entry );
      UShort_t bXing = mSpinInfo->getBunchCrossing7bit();
      if( ( bXing > 30 && bXing < 40 ) || ( bXing > 110 && bXing < 120 ) || bXing == BB1 || bXing == BB2 || bXing == BB3 || bXing == BB4 || bXing == BB5 || bXing == BB6  )
         return 0;
   };
     
   //         cout << "Good bunch kept       " <<endl;  //TDSS

   //cout << "processing entry " << entry << endl;

   assert( mClusBranch   );
   assert( mHitBranch    );
   assert( mPi0Branch    );
   assert( mPhotonBranch );

   // load entry from the branches
   mClusBranch   -> GetEntry( entry );
   mHitBranch    -> GetEntry( entry );
   mPi0Branch    -> GetEntry( entry );
   mPhotonBranch -> GetEntry( entry );

   // clear
   mRecPairs.clear();

   // This thing is critical to filling mRecPairs after clearing it.
   Pi0Copier copier( mRthresM );
   copier( mPhotonArr, mPi0Arr, mRecPairs );

   mPairVec.reserve( mRecPairs.size() );
   
   Int_t vetoSector[12];

   // clear the array
   for( Int_t *p = &vetoSector[0]; p != &vetoSector[12]; ++p )
      (*p) = 0;

   if( mMaxNumClus > 0 ){
      // cut is effective, decide which sectors are valid
     
      Int_t numU[12], numV[12];

      // clear the arrays
      for( Int_t *p1 = &numU[0], *p2 = &numV[0]; p1 != &numU[12]; ++p1, ++p2 )
         (*p1) = (*p2) = 0;

      EEmcSmdCluster_t *clus = 0;
      TIter clusIter( mClusArr );
      while( (clus = (EEmcSmdCluster_t*)clusIter.Next()) ){

         if( !loadedEnergy && mNeedToLoadEnergy ){
            assert( mEnergyBranch );
            mEnergyBranch->GetEntry( entry );
            loadedEnergy = 1;
         };

         // either set seed energy to the right value (if there is a cut) or set to 1 to automatically pass (if no cut specified)
         Double_t seedEnergy = 1;
         if( mClusSeedEthres > 0 ){
            assert( mNeedToLoadEnergy );
            seedEnergy = mEnergy->eSmd.sec[ clus->sector ].layer[ clus->inLayerV ].strip[ clus->seedStripIdx ].energy;
         };

         // if passes, increment the right layer
         if( seedEnergy > mClusSeedEthres )
            ++(( clus->inLayerV ? numV : numU )[ clus->sector ]);
      };

      for( Int_t i=0; i<12; ++i )
         vetoSector[i] = ( ( numU[i] > mMaxNumClus ) || ( numV[i] > mMaxNumClus ) );
      
   };
   

// Iterate over the reconstructed pairs
std::list<EEmc2ParticleCandidate_t>::iterator recPairIter, recPairIter2;
for (recPairIter = mRecPairs.begin(); recPairIter != mRecPairs.end(); ++recPairIter) {
    
    // Initialize a flag to check if the pair passes the cuts
    Bool_t passedCuts = 0;

    // Calculate the transverse momentum (pT) of the particle candidate
    Double_t pT = recPairIter->momentum.Perp();
    recPairIter->PT = pT;
    Double_t M = recPairIter->M;
    
    // Proceed with further cuts if pT is greater than -9999.
    // Used to be if pT greater than 0. -cnoga
    if (pT > -9999) {
        // Calculate pseudorapidity (eta) and azimuthal angle (phi)
        Double_t eta = recPairIter->momentum.Eta();
        Double_t phi = recPairIter->momentum.Phi();
        if (phi < 0)
            phi += 6.283185307179586232; // Adjust phi to be within 0 - 2pi	

        // Check if the pair satisfies mass, pT, eta, and phi cuts
        // Note: mass cut changed from M < 0.6 to M < 6.0 TDSS 
        // changed the cuts to be dynamically set in the runModifiedPi0Selector.C -cnoga

	if (M > mMassLower && M < mMassHigher && pT > mPTlower && pT < mPThigher && eta > mEtaLower && eta < mEtaHigher && phi >= mLowerPhi && phi < mUpperPhi) {
  
            // Retrieve the hits corresponding to the particle candidate
            EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At(recPairIter->hitIdx1);
            EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At(recPairIter->hitIdx2);

            // Check if the hits are valid and satisfy energy and eta cuts OR SKIP IT
	    Bool_t skipEnergyEtaCut = false;
	    

            if ((hit1 && hit2 && hit1->eTow > mEthres && hit1->ePre1 <= mPre1thres && hit1->eta > mDetEtaLower && hit1->eta < mDetEtaHigher && 
			        hit2->eTow > mEthres && hit2->ePre1 <= mPre1thres && hit2->eta > mDetEtaLower && hit2->eta < mDetEtaHigher) || skipEnergyEtaCut) {

                // Retrieve the SMD clusters associated with the hits
                EEmcSmdCluster_t *clus1u = (EEmcSmdCluster_t*)mClusArr->At(hit1->uClusIdx);
                EEmcSmdCluster_t *clus1v = (EEmcSmdCluster_t*)mClusArr->At(hit1->vClusIdx);
                EEmcSmdCluster_t *clus2u = (EEmcSmdCluster_t*)mClusArr->At(hit2->uClusIdx);
                EEmcSmdCluster_t *clus2v = (EEmcSmdCluster_t*)mClusArr->At(hit2->vClusIdx);

                // Check if the SMD clusters satisfy relative energy and veto sector cuts
                if ((clus1u->energy + clus1v->energy) / hit1->eTow > mSMDrelEthres && (clus2u->energy + clus2v->energy) / hit2->eTow > mSMDrelEthres && !vetoSector[clus1u->sector] && !vetoSector[clus1v->sector] && !vetoSector[clus2u->sector] && !vetoSector[clus2v->sector]) {

                    // Initialize a flag to check if the pair passes the dead tower cut
		    
                    Bool_t passesDeadTowerCut = 1;
		    
                    if (mCutBadTowers) {

                        // Load energy information if not already loaded
                        if (!loadedEnergy) {
                            assert(mEnergyBranch);
                            mEnergyBranch->GetEntry(entry);
                            loadedEnergy = 1;
                        }

                        // Retrieve the tower elements for the hits
                        EEmcElement_t &tow1 = mEnergy->eTow.getByIdx(hit1->centralTowerIdx);
                        EEmcElement_t &tow2 = mEnergy->eTow.getByIdx(hit2->centralTowerIdx);

                        // Check if the towers are not marked as failed
                        passesDeadTowerCut = !tow1.fail && !tow2.fail;
                    }

                    // Initialize a flag to check if the pair passes the seed energy cut
                    Bool_t passesSeedEnergyCut = 1;

		    if (mClusSeedEthres > 0) {		      
		      
                        assert(mNeedToLoadEnergy);

                        // Load energy information if not already loaded
                        if (!loadedEnergy) {
                            assert(mEnergyBranch);
                            mEnergyBranch->GetEntry(entry);
                            loadedEnergy = 1;
                        }

                        // Retrieve the seed strip energies for the SMD clusters
                        Double_t seedEnergy1u = mEnergy->eSmd.sec[clus1u->sector].layer[clus1u->inLayerV].strip[clus1u->seedStripIdx].energy;
                        Double_t seedEnergy1v = mEnergy->eSmd.sec[clus1v->sector].layer[clus1v->inLayerV].strip[clus1v->seedStripIdx].energy;
                        Double_t seedEnergy2u = mEnergy->eSmd.sec[clus2u->sector].layer[clus2u->inLayerV].strip[clus2u->seedStripIdx].energy;
                        Double_t seedEnergy2v = mEnergy->eSmd.sec[clus2v->sector].layer[clus2v->inLayerV].strip[clus2v->seedStripIdx].energy;

                        // Check if the seed strip energies exceed the threshold
                        passesSeedEnergyCut = (seedEnergy1u > mClusSeedEthres && seedEnergy1v > mClusSeedEthres && seedEnergy2u > mClusSeedEthres && seedEnergy2v > mClusSeedEthres);
                    }

                    // Initialize a flag to check if the pair passes the isolation cut
                    Bool_t passesIsolationCut = passesSeedEnergyCut;
		    // changed the flag here so that the mIsolationThres will always pass. it was 
		    // (passesSeedEnergyCut && mIsolationThres > 0) before. cnoga
		    
                    if (passesSeedEnergyCut && mIsolationThres > 0) {
                        // Compute the near and far strip energies for the SMD clusters
                        Double_t u1Enear = computeEsmdEnergy(clus1u->seedStripIdx, mNearNumStrips, mEnergy->eSmd.sec[clus1u->sector].layer[0].strip);
                        Double_t v1Enear = computeEsmdEnergy(clus1v->seedStripIdx, mNearNumStrips, mEnergy->eSmd.sec[clus1v->sector].layer[1].strip);
                        Double_t u2Enear = computeEsmdEnergy(clus2u->seedStripIdx, mNearNumStrips, mEnergy->eSmd.sec[clus2u->sector].layer[0].strip);
                        Double_t v2Enear = computeEsmdEnergy(clus2v->seedStripIdx, mNearNumStrips, mEnergy->eSmd.sec[clus2v->sector].layer[1].strip);

                        Double_t u1Efar = computeEsmdEnergy(clus1u->seedStripIdx, mFarNumStrips, mEnergy->eSmd.sec[clus1u->sector].layer[0].strip);
                        Double_t v1Efar = computeEsmdEnergy(clus1v->seedStripIdx, mFarNumStrips, mEnergy->eSmd.sec[clus1v->sector].layer[1].strip);
                        Double_t u2Efar = computeEsmdEnergy(clus2u->seedStripIdx, mFarNumStrips, mEnergy->eSmd.sec[clus2u->sector].layer[0].strip);
                        Double_t v2Efar = computeEsmdEnergy(clus2v->seedStripIdx, mFarNumStrips, mEnergy->eSmd.sec[clus2v->sector].layer[1].strip);

                        // Check if the near-to-far energy ratios exceed the isolation threshold
                        passesIsolationCut &= (u1Enear / u1Efar > mIsolationThres);
                        passesIsolationCut &= (v1Enear / v1Efar > mIsolationThres);
                        passesIsolationCut &= (u2Enear / u2Efar > mIsolationThres);
                        passesIsolationCut &= (v2Enear / v2Efar > mIsolationThres);
                    }
                    
                    
                    // If the pair passes the isolation cut, determine the pT bin and add to the pair vector
                    // enforce always on 
                    if (passesIsolationCut) {
                        // Determine the pT bin
                        Int_t PTbin = 0;
                        while (PTbin <= nBinsPT && mPTbins[PTbin] < pT) ++PTbin;
                        
			--PTbin; // Adjust to get the correct bin index

                        // Add the pair to the vector with its corresponding pT bin
                        mPairVec.push_back(std::make_pair(&(*recPairIter), PTbin));
                        passedCuts = 1;
                    }
                }
            } else {
	      // a method to detect if something fails a cut
	      cout << "SOMETHING FAILED HERE: " << endl;
	      cout << "---- hit1 -----" << endl;
              if (!hit1) {
                  cout << "Warning: hit1 is null at entry " << entry << endl;
              
              } else {
	          cout << "hit1->eTow: " << hit1->eTow << endl;
	          cout << "hit1->ePre1: " << hit1->ePre1 << endl;
	          cout << "hit1->eta: " << hit1->eta << endl;
              }
              if (!hit2) {
                  cout << "Warning: hit2 is null at entry " << entry << endl;
              
              } else {
	          cout << "---- hit2 -----" << endl;
	          cout << "hit2->eTow: " << hit2->eTow << endl;
	          cout << "hit2->ePre1: " << hit2->ePre1 << endl;
	          cout << "hit2->eta: " << hit2->eta << endl;
              }
	    }
        }
    }

      // return value of erase is iterator just pased the erased
      // value, so need to move to the position before the erased one,
      // since the for loop is about to increment to the next value

      if( !passedCuts ) {
	// cout << "Did not pass cut, M = " << M << " pT= " << pT << endl;
        --( recPairIter = mRecPairs.erase( recPairIter ) );
      };

   };


   if( mKeepOnlyHighestPT && mRecPairs.size() > 1 ){
     //     cout << mRecPairs.size() << endl;        // tdss commented this out

      Double_t maxPT = -1;
      recPairIter2 = mRecPairs.end();

      for( recPairIter = mRecPairs.begin(); recPairIter != mRecPairs.end(); ++recPairIter ){
         if( recPairIter->PT > maxPT ){
            maxPT = recPairIter->PT ;
            recPairIter2 = recPairIter;
         };
      };
      

      // make sure a max was found
      assert( recPairIter2 != mRecPairs.end() );

      // a copy of the list
      std::list< EEmc2ParticleCandidate_t > recPairsCopy;

      // make the copy have just the one candidate to save
      recPairsCopy.splice( recPairsCopy.end(), mRecPairs, recPairIter );

      // switch the copy and the ones to save
      mRecPairs.swap( recPairsCopy );
   };

   return 0;
};
		     
Int_t Pi0user::getNTowers( Long64_t entry ){
   assert( mEnergyBranch );

   // load entry from the branches
   mEnergyBranch -> GetEntry( entry );
   
   mNTowers = mEnergy -> nTowers;
   return 0;
};
		

Double_t Pi0user::computeEsmdEnergy( Int_t seedIdx, Int_t width, const EEmcElement_t* strips ) const {

   Int_t start = std::max( 0, seedIdx - width );
   Int_t stop  = std::min( 288, seedIdx + width + 1 );
   assert( stop > start );

   Double_t energy = 0;
   for( Int_t i=start; i<stop; ++i )
      energy += strips[i].energy;

   return energy;
};


ClassImp( Pi0user );


/*
 * $Id: Pi0user.cxx,v 1.14 2013/03/27 18:43:35 sgliske Exp $
 * $Log: Pi0user.cxx,v $
 * Revision 1.14  2013/03/27 18:43:35  sgliske
 * bug fix for BBC time bin cut
 *
 * Revision 1.13  2013/03/22 21:10:11  sgliske
 * minor updates
 *
 * Revision 1.12  2013/03/19 18:57:42  sgliske
 * fixed bug in TPC vs BBC vertex logic
 *
 * Revision 1.11  2013/03/19 18:49:43  sgliske
 * updated xF binning
 *
 * Revision 1.10  2013/01/30 22:44:41  sgliske
 * updates
 *
 * Revision 1.9  2012/12/10 20:15:30  sgliske
 * bug fix in computing phi
 *
 * Revision 1.8  2012/12/04 22:34:23  sgliske
 * updates
 *
 * Revision 1.7  2012/11/26 21:25:19  sgliske
 * Added xF bin definition
 *
 * Revision 1.6  2012/11/26 21:21:24  sgliske
 * Added cut on pT range
 *
 * Revision 1.5  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.4  2012/11/26 17:37:38  sgliske
 * general updates
 *
 * Revision 1.3  2012/11/08 22:36:18  sgliske
 * ensure phi range is positive
 *
 * Revision 1.2  2012/11/02 18:41:50  sgliske
 * update
 *
 * Revision 1.1  2012/10/12 16:41:29  sgliske
 * creation
 *
 * 
 */

