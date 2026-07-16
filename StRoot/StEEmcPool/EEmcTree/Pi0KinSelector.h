/* 
 * \author S. Gliske, July 2012
 *
 * Class for plotting kinematic distributions for pi0s.
 *
 */


#ifndef _Pi0KinSelector_H_
#define _Pi0KinSelector_H_

#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TSelector.h>
#include <TH1F.h>
#include <TVector3.h>

class Pi0KinSelector : public TSelector {

 public :
   Pi0KinSelector( TTree *tree = 0 );
   virtual ~Pi0KinSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setPTrange( Float_t low, Float_t high ){ mPTlow = low; mPThigh = high; };
   void setMassRange( Float_t low, Float_t high ){ mMlow = low; mMhigh = high; };
   void setEtaRange( Float_t low, Float_t high ){ mEtaLow = low; mEtaHigh = high; };
   void setMergeThres( Float_t thres ){ mRthres = thres; };

 protected:
   TBranch *mClusBranch, *mHitBranch, *mPi0Branch, *mPhotonBranch, *mVertexBranch;
   TClonesArray *mClusArr, *mHitArr, *mPi0Arr, *mPhotonArr;
   TVector3 *mVertex;

   Float_t mPTlow, mPThigh, mMlow, mMhigh, mEtaLow, mEtaHigh, mRthres, mEthres;
   TH1F* hPi0M, *hPi0E, *hPi0Eta, *hVertexZ;

 private:
   ClassDef(Pi0KinSelector,1);
};

#endif

/*
 * $Id: Pi0KinSelector.h,v 1.1 2012/07/24 15:26:01 sgliske Exp $
 * $Log: Pi0KinSelector.h,v $
 * Revision 1.1  2012/07/24 15:26:01  sgliske
 * creation
 *
 * 
 */

