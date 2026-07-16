/* 
 * \author S. Gliske, June 2012
 *
 * Makes plot of Delta R
 *
 */

#ifndef _McPi0DeltaRSelector_H_
#define _McPi0DeltaRSelector_H_

#include <TChain.h>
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
#include <map>
#include <set>
#include <string>

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "TriggerUser.h"
#include "L2MockUp.h"

class McPi0DeltaRSelector : public TSelector, public TriggerUser, public L2MockUp {

 public :
   McPi0DeltaRSelector( TTree *tree = 0 );
   virtual ~McPi0DeltaRSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setRthresMerging( Double_t val ){ mRthresM = val; };
   void Add( const std::string& name, Int_t tried, Double_t sigma ){ mFileTriedSigmaMap[ name ] = std::make_pair( tried, sigma ); };

   void setVertexZrange( Double_t low, Double_t high ){ mVertZlow = low; mVertZhigh = high; assert(low<high); };
   void setEtaRange( Double_t low, Double_t high ){ mEtaLower = low; mEtaHigher = high; };
   void setDetEtaRange( Double_t low, Double_t high ){ mDetEtaLower = low; mDetEtaHigher = high; };
   void setBBcTimeBinRange( Double_t lowerBBC, Double_t upperBBC ){ mBbcTBinLower = lowerBBC; mBbcTBinHigher = upperBBC; };
   void setPTrange( Double_t min, Double_t max ){ mMinPT = min; mMaxPT = max; };

 protected:
   TChain *mChain;
   TBranch *mMcPBranch, *mClusBranch, *mHitBranch, *mPi0Branch, *mPhotonBranch, *mVertexBranch, *mBbcOnlineTimeDiffBranch;
   TClonesArray *mMcPArr, *mClusArr, *mHitArr, *mPi0Arr, *mPhotonArr;
   TVector3 *mVertex;
   UInt_t mBbcOnlineTimeDiff;

   Double_t mRthresM, mEthres, mVertZlow, mVertZhigh, mBbcTBinLower, mBbcTBinHigher, mEtaLower, mEtaHigher, mDetEtaLower, mDetEtaHigher, mMinPT, mMaxPT;
   Double_t mTried[4], mTriedSigma[4];
   Int_t mPartonicPTbin;

   std::string mLastFileName;

   std::list< EEmc2ParticleCandidate_t > mRecPairs;

   std::map< std::string, std::pair< Int_t, Double_t > > mFileTriedSigmaMap;

   TH1D *hDeltaR, *hDeltaRper[4];

 private:
   ClassDef(McPi0DeltaRSelector,1);
};

#endif

/*
 * $Id: McPi0DeltaRSelector.h,v 1.2 2012/11/26 20:21:36 sgliske Exp $
 * $Log: McPi0DeltaRSelector.h,v $
 * Revision 1.2  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/09/21 22:31:55  sgliske
 * creation
 *
 * 
 */
