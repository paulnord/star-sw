/* 
 * \author S. Gliske, Oct 2012
 *
 * Common class for using reconstructed pi0s.  Note: mass cut is
 * currently hardcoded at M < 0.6 GeV.
 * no longer hardcoded :) -cnoga
 */

#ifndef _Pi0user_H_
#define _Pi0user_H_

#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1.h>
#include <TH2.h>
#include <TSelector.h>
#include <TVector3.h>

#include <vector>
#include <string>
#include <list>
#include <assert.h>

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h" // for linking

class StSpinInfo_t;
class EEmcEnergy_t;
class EEmcElement_t;

class Pi0user {

 public:
   Pi0user();
   ~Pi0user();
   
   
   void setPi0MassRange( Double_t low, Double_t high ){ mMassLower = low; mMassHigher = high; };
   void setPi0PhiRange( Double_t lowPhi, Double_t upPhi ){ mLowerPhi = lowPhi; mUpperPhi = upPhi; };
   void setEthres( Double_t val ){ mEthres = val; };

   
   void setMergeThres( Double_t val ){ mRthresM = val; };
   void setVertexZrange( Double_t low, Double_t high ){ mVertZlow = low; mVertZhigh = high; assert(low<high); };
   void setPTrange( Double_t low, Double_t high ){ mPTlower = low; mPThigher = high; };
   void setEtaRange( Double_t low, Double_t high ){ mEtaLower = low; mEtaHigher = high; };
   void setDetEtaRange( Double_t low, Double_t high ){ mDetEtaLower = low; mDetEtaHigher = high; };
   void setBBcTimeBinRange( Double_t lowerBBC, Double_t upperBBC ){ mBbcTBinLower = lowerBBC; mBbcTBinHigher = upperBBC; };
   void requireBxingCut( Bool_t require ){ mRequireBxingCut = require; };
   void setPre1thres( Double_t thres ){ mPre1thres = thres; };
   void setMaxClusPerLayerPerSector( Int_t thres ){ mMaxNumClus = thres; };
   void setSMDrelEthes( Double_t thres ){ mSMDrelEthres = thres; };
   void keepOnlyHighestPT( Bool_t doIt = 1 ){ mKeepOnlyHighestPT = doIt; };
   void useBbcTimeBinVertex( Bool_t doIt = 1 ){ mUseBbcVertex = doIt; };
   void cutBadTowers( Bool_t doCut ){ mCutBadTowers = doCut; }; // cut if a photon is centered on a bad tower

   // the following cuts require opening part 1, which is much slower!!!
   void setClusSeedEthres( Double_t thres ){ mClusSeedEthres = thres; };
   void setIsolationThres( Double_t thres ){ mIsolationThres = thres; };

   // option related to the isolation cut
   void setIsolationRange( Int_t near, Int_t far ){ mNearNumStrips = near; mFarNumStrips = far; };

 protected:
   enum{ nBinsPT = 9, nBinsXF = 4 };
   static const Double_t mPTbins[];
   static const Double_t mXFbins[];

   // array of photon pair (pi0 candidates) with their pT bin
   std::vector< std::pair< const EEmc2ParticleCandidate_t*, Int_t > > mPairVec;

   // for interfacing
   void initNTowers( TTree* treePart1, const TString& option );
   void initPi0s( TTree* treePart1, const TString& option );
   
   
   Int_t getNTowers( Long64_t entry );
   Int_t getPi0s( Long64_t entry );

   StSpinInfo_t *mSpinInfo;

   std::list< EEmc2ParticleCandidate_t > mRecPairs;

   Bool_t mPassedVertexCut, mNeedToLoadEnergy, mKeepOnlyHighestPT, mUseBbcVertex, mCutBadTowers, mBBread;

   Double_t mVertZlow, mVertZhigh;
   TVector3 *mVertex;

   // for reading data
   TBranch *mClusBranch, *mHitBranch, *mPi0Branch, *mPhotonBranch, *mVertexBranch, *mBbcOnlineTimeDiffBranch, *mSpinInfoBranch, *mEnergyBranch;
   TClonesArray *mClusArr, *mHitArr, *mPi0Arr, *mPhotonArr;
   EEmcEnergy_t *mEnergy;
   UInt_t mBbcOnlineTimeDiff, mNTowers;
   
   // for cuts
   Bool_t mRequireBxingCut;
   Int_t mMaxNumClus, mNearNumStrips, mFarNumStrips;
   Double_t mMassHigher, mMassLower, mRthresM, mEthres, mBbcTBinLower, mBbcTBinHigher, mPTlower, mPThigher, mEtaLower, mEtaHigher, mDetEtaLower, mDetEtaHigher, mLowerPhi, mUpperPhi, mPre1thres;
   Double_t mClusSeedEthres, mIsolationThres, mSMDrelEthres;

   Double_t computeEsmdEnergy( Int_t seedIdx, Int_t width, const EEmcElement_t* strips ) const;

   ClassDef( Pi0user, 1 );
};

#endif


/*
 * $Id: Pi0user.h,v 1.9 2013/03/22 21:10:11 sgliske Exp $
 * $Log: Pi0user.h,v $
 * Revision 1.9  2013/03/22 21:10:11  sgliske
 * minor updates
 *
 * Revision 1.8  2013/03/19 18:57:42  sgliske
 * fixed bug in TPC vs BBC vertex logic
 *
 * Revision 1.7  2013/01/30 22:44:44  sgliske
 * updates
 *
 * Revision 1.6  2012/11/26 21:25:19  sgliske
 * Added xF bin definition
 *
 * Revision 1.5  2012/11/26 21:21:24  sgliske
 * Added cut on pT range
 *
 * Revision 1.4  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.3  2012/11/26 17:37:38  sgliske
 * general updates
 *
 * Revision 1.2  2012/11/02 18:41:50  sgliske
 * update
 *
 * Revision 1.1  2012/10/12 16:41:29  sgliske
 * creation
 *
 * 
 */

