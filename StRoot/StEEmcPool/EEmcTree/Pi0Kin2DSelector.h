/* 
 * \author S. Gliske, June 2012
 *
 * Parent class for plotting eff and bkg frac vs cut values.  Child
 * class needs to set mCutVal array and then call
 * Pi0Kin2DSelector::Init(...) in its init function and also set
 * mXtitle.
 *
 */

#ifndef _Pi0Kin2DSelector_H_
#define _Pi0Kin2DSelector_H_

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

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"
#include "TriggerUser.h"

class Pi0Kin2DSelector : public TSelector, public TriggerUser {

 public :
   Pi0Kin2DSelector( TTree *tree = 0 );
   virtual ~Pi0Kin2DSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setMergeThres( Double_t val ){ mRthresM = val; };

   void setVertexZrange( Double_t low, Double_t high ){ mVertZlow = low; mVertZhigh = high; assert(low<high); };
   void setEtaRange( Double_t low, Double_t high ){ mEtaLower = low; mEtaHigher = high; };
   void setDetEtaRange( Double_t low, Double_t high ){ mDetEtaLower = low; mDetEtaHigher = high; };
   void setBBcTimeBinRange( Double_t lowerBBC, Double_t upperBBC ){ mBbcTBinLower = lowerBBC; mBbcTBinHigher = upperBBC; };

 protected:
   TBranch *mClusBranch, *mHitBranch, *mPi0Branch, *mPhotonBranch, *mVertexBranch, *mBbcOnlineTimeDiffBranch;
   TClonesArray *mClusArr, *mHitArr, *mPi0Arr, *mPhotonArr;
   TVector3 *mVertex;
   UInt_t mBbcOnlineTimeDiff;

   Double_t mRthresM, mEthres, mVertZlow, mVertZhigh, mBbcTBinLower, mBbcTBinHigher, mEtaLower, mEtaHigher, mDetEtaLower, mDetEtaHigher;

   std::list< EEmc2ParticleCandidate_t > mRecPairs;

   TH2D *hM, *hE, *hZ, *hEta, *hVZ;
   Int_t nPi0;

   static const Int_t nBinsPT;
   static const Double_t mPTbins[];

 private:
   ClassDef(Pi0Kin2DSelector,1);
};

#endif

/*
 * $Id: Pi0Kin2DSelector.h,v 1.8 2012/11/26 20:21:36 sgliske Exp $
 * $Log: Pi0Kin2DSelector.h,v $
 * Revision 1.8  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.7  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.6  2012/09/19 19:58:54  sgliske
 * added parents: TriggerUser and L2MockUp
 *
 * Revision 1.5  2012/09/06 21:55:59  sgliske
 * added BBC time bin cut and eta hist
 *
 * Revision 1.4  2012/09/05 19:26:42  sgliske
 * added bXing cut for data and BBC time bin for MC
 *
 * Revision 1.3  2012/08/01 21:34:22  sgliske
 * update
 *
 * Revision 1.1  2012/07/24 19:18:37  sgliske
 * creation
 *
 * 
 */
